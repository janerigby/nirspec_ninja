#!/usr/bin/env python3
"""NIRSpec overview: WISE W1 with four MSA quadrants, IFU, and fixed slits.

Requires astropy, numpy, scipy, matplotlib, pysiaf, astroquery, requests.
IRSA retrieval uses astroquery's documented SIA2 interface. Network retrieval
must be verified on a machine with internet access. No JWST pipeline run needed.
"""
import argparse
import json
import os
import re
from collections import defaultdict
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', str(Path(__file__).resolve().parent / '.mplconfig'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.visualization import ImageNormalize, AsinhStretch, PercentileInterval
from astropy.wcs import WCS
import pysiaf
from pysiaf.utils import rotations

NAMES = ([f'NRS_FULL_MSA{i}' for i in range(1, 5)] + ['NRS_FULL_IFU'] +
         [f'NRS_{s}_SLIT' for s in ['S200A1', 'S200A2', 'S400A1', 'S1600A1', 'S200B1']])


def geometry(path):
    with fits.open(path) as hdus:
        primary = hdus[0].header.copy()
        if primary.get('INSTRUME', '').upper() != 'NIRSPEC':
            raise ValueError('Input must identify INSTRUME=NIRSPEC.')
        # Prefer SCI attitude metadata, falling back to the primary header.
        header = primary.copy()
        if 'SCI' in hdus:
            header.update(hdus['SCI'].header)
    ref_keys = ['V2_REF', 'V3_REF', 'RA_REF', 'DEC_REF', 'ROLL_REF']
    if all(k in header for k in ref_keys):
        attitude = rotations.attitude(*[float(header[k]) for k in ref_keys])
        source = {k: float(header[k]) for k in ref_keys}
    elif all(k in header for k in ['RA_V1', 'DEC_V1', 'PA_V3']):
        attitude = rotations.attitude(0, 0, header['RA_V1'], header['DEC_V1'], header['PA_V3'])
        source = {k: float(header[k]) for k in ['RA_V1', 'DEC_V1', 'PA_V3']}
    else:
        raise ValueError('Missing attitude metadata: need V2_REF/V3_REF/RA_REF/DEC_REF/ROLL_REF '
                         'or RA_V1/DEC_V1/PA_V3. Supply a constituent exposure with these headers.')
    siaf = pysiaf.Siaf('NIRSpec')
    footprints = {}
    for name in NAMES:
        # Stored SIAF ideal vertices define the aperture boundaries.
        v2, v3 = siaf[name].closed_polygon_points('tel', rederive=False)
        ra, dec = rotations.pointing(attitude, v2, v3)
        footprints[name] = SkyCoord(ra, dec, unit='deg')
    all_corners = SkyCoord(np.concatenate([v.ra.deg for v in footprints.values()]),
                          np.concatenate([v.dec.deg for v in footprints.values()]), unit='deg')
    anchor = footprints['NRS_FULL_IFU'][0]
    offsets = all_corners.transform_to(anchor.skyoffset_frame())
    center = SkyCoord(lon=(offsets.lon.min() + offsets.lon.max()) / 2,
                      lat=(offsets.lat.min() + offsets.lat.max()) / 2,
                      frame=anchor.skyoffset_frame()).icrs
    size = max(np.ptp(offsets.lon.arcmin), np.ptp(offsets.lat.arcmin)) * 1.25
    target = None
    if 'TARG_RA' in header and 'TARG_DEC' in header:
        target = SkyCoord(header['TARG_RA'], header['TARG_DEC'], unit='deg')
    return footprints, center, size, target, source, header


def image_hdu(path):
    with fits.open(path) as hdus:
        for hdu in hdus:
            if hdu.data is not None and hdu.data.ndim == 2:
                wcs = WCS(hdu.header)
                if wcs.has_celestial:
                    return np.array(hdu.data, dtype=float), wcs.celestial
    raise ValueError(f'No 2D celestial-WCS image found in {path}')


def fixed_slit_row_direction(aperture, matrix, wcs, shape):
    """Chart-axes unit vector toward increasing standard fixed-slit S2D rows.

    ResampleSpec preserves the input detector's spatial direction. For the
    fixed slits this is positive SIAF ideal Y (not positive slit_frame Y).
    Transform sky endpoints through the actual displayed WCS to preserve sign
    under chart rotation. S200A1 supplies the common fixed-slit orientation.
    """
    v2, v3 = aperture.idl_to_tel(np.zeros(2), np.array([-1., 1.]))
    ra, dec = rotations.pointing(matrix, v2, v3)
    x, y = wcs.world_to_pixel(SkyCoord(ra, dec, unit='deg'))
    direction = np.array([np.diff(x)[0] / shape[1], np.diff(y)[0] / shape[0]])
    return direction / np.linalg.norm(direction)


def wise_image(center, size, cache):
    """Discover W1 intensity FITS images via IRSA SIA; crop a covering tile.

    Do not assume a collection identifier or construct undocumented cutout URLs.
    Save the discovery table for troubleshooting service-dependent responses.
    """
    from astroquery.ipac.irsa import Irsa
    import requests
    cache.mkdir(parents=True, exist_ok=True)
    key = f'w1_{center.ra.deg:.6f}_{center.dec.deg:.6f}_{size:.3f}'
    cutout_path = cache / f'{key}.fits'
    if cutout_path.exists():
        return image_hdu(cutout_path), str(cutout_path)
    print('Querying IRSA SIA for WISE W1 images...', flush=True)
    results = Irsa.query_sia(pos=(center.ra.deg, center.dec.deg, size / 120),
                             band=3.4e-6, data_type='image')
    table_path = cache / f'{key}_sia.ecsv'
    results.write(table_path, format='ascii.ecsv', overwrite=True)
    candidates = []
    for row in results:
        def value(k):
            return str(row[k]) if k in results.colnames else ''
        description = ' '.join(value(k) for k in ['obs_collection', 'instrument_name',
                                                   'obs_title', 'obs_id', 'access_url']).lower()
        url, fmt = value('access_url'), value('access_format').lower()
        if 'wise' not in description or 'fits' not in fmt or not url.startswith(('https://', 'http://')):
            continue
        if any(word in description for word in ['uncert', 'coverage', '-unc-', '-cov-', '-msk-']):
            continue
        candidates.append((0 if 'allwise' in description else 1, url))
    if not candidates:
        raise RuntimeError(f'IRSA returned no directly accessible WISE W1 FITS image. '
                           f'Inspect {table_path}, or supply --image a local W1 FITS image.')
    failures = []
    for _, url in sorted(set(candidates)):
        tile_path = cache / f'{key}_tile.fits'
        try:
            print(f'Downloading {url}', flush=True)
            with requests.get(url, stream=True, timeout=(30, 180)) as response:
                response.raise_for_status()
                with tile_path.open('wb') as output:
                    for chunk in response.iter_content(1024 * 1024):
                        output.write(chunk)
            data, wcs = image_hdu(tile_path)
            cut = Cutout2D(data, center, size * u.arcmin, wcs=wcs, mode='strict')
            fits.PrimaryHDU(cut.data, cut.wcs.to_header()).writeto(cutout_path, overwrite=True)
            tile_path.unlink()
            (cache / f'{key}.json').write_text(json.dumps({'access_url': url}, indent=2))
            return (cut.data, cut.wcs), url
        except Exception as error:
            failures.append(f'{url}: {error}')
        finally:
            tile_path.unlink(missing_ok=True)
    raise RuntimeError('No returned WISE tile covered the chart. Use --image with a mosaic.\n' +
                       '\n'.join(failures))



def orient_msa(data, wcs, center, size, footprints, height_arcmin=None):
    """Align average MSA edges with plot axes, choosing IFU-left orientation.

    SIAF quadrants have slight geometric distortion; align their mean edge angle.
    """
    from scipy.ndimage import map_coordinates
    from astropy.wcs.utils import proj_plane_pixel_scales
    vertices = footprints['NRS_FULL_IFU'][:-1].transform_to(center.skyoffset_frame())
    east, north = np.mean(vertices.lon.deg), np.mean(vertices.lat.deg)
    length = np.hypot(east, north)
    if length == 0:
        raise ValueError('Cannot set orientation: IFU coincides with chart center.')
    # Pixel +x points away from IFU; +y preserves the usual sky handedness.
    preferred_x = np.array([-east / length, -north / length])
    edge_angles = []
    for i in range(1, 5):
        corners = footprints[f'NRS_FULL_MSA{i}'].transform_to(center.skyoffset_frame())
        de, dn = np.diff(corners.lon.deg), np.diff(corners.lat.deg)
        edge_angles.extend(np.arctan2(dn, de))
    base_angle = np.angle(np.mean(np.exp(4j * np.array(edge_angles)))) / 4
    candidates = [np.array([np.cos(base_angle + i * np.pi / 2),
                            np.sin(base_angle + i * np.pi / 2)]) for i in range(4)]
    x_east, x_north = max(candidates, key=lambda vector: np.dot(vector, preferred_x))
    scale = float(np.min(np.abs(proj_plane_pixel_scales(wcs))))
    count = int(np.ceil(size / 60 / scale))
    rows = count if height_arcmin is None else int(np.ceil(height_arcmin / 60 / scale))
    output_wcs = WCS(naxis=2)
    output_wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    output_wcs.wcs.crval = [center.ra.deg, center.dec.deg]
    output_wcs.wcs.crpix = [(count + 1) / 2, (rows + 1) / 2]
    output_wcs.wcs.cd = scale * np.array([[x_east, x_north], [x_north, -x_east]])
    yy, xx = np.indices((rows, count), dtype=float)
    sky = output_wcs.pixel_to_world(xx, yy)
    sx, sy = wcs.world_to_pixel(sky)
    output = map_coordinates(data, [sy, sx], order=1, mode='constant', cval=np.nan)
    return output, output_wcs


def footprint_parts(footprints):
    """Iterate single-exposure polygons or multipart coverage unions."""
    for name, parts in footprints.items():
        for coordinates in parts if isinstance(parts, list) else [parts]:
            yield name, coordinates


def write_regions(path, footprints, frame='fk5'):
    lines = ['# Region file format: DS9 version 4.1', 'global width=2', frame]
    for name, coordinates in footprint_parts(footprints):
        color = 'cyan' if 'MSA' in name else ('magenta' if 'IFU' in name else 'yellow')
        vertices = ','.join(f'{ra:.9f},{dec:.9f}' for ra, dec in
                            zip(coordinates.ra.deg[:-1], coordinates.dec.deg[:-1]))
        lines.append(f'polygon({vertices}) # color={color} text={{{name}}}')
    path.write_text('\n'.join(lines) + '\n')


def coverage_union(exposures, center, fszoom=False, exposure_type='NRS_IFU',
                   fixed_slit_outlines='auto'):
    """Union constituent polygons in a common tangent plane, retaining concave edges.

    Return exterior boundaries, including separate components for disjoint dithers.
    IFU footprints are merged. Fixed slits remain individual for MSA
    observations and are merged otherwise. MSA quadrant outlines retain the
    reference exposure. Explicit merged/individual selection overrides mode.
    """
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    individual = (fixed_slit_outlines == 'individual' or
                  (fixed_slit_outlines == 'auto' and exposure_type == 'NRS_MSASPEC'))
    plane = WCS(naxis=2)
    plane.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    plane.wcs.crval = [center.ra.deg, center.dec.deg]
    plane.wcs.crpix = [1, 1]
    plane.wcs.cdelt = [-1 / 3600, 1 / 3600]
    result = {}
    for name, coordinates in exposures[0][1].items():
        if fszoom and name == 'NRS_S200B1_SLIT':
            continue
        if 'IFU' not in name and not name.endswith('_SLIT'):
            result[name] = coordinates
            continue
        if individual and name.endswith('_SLIT'):
            result[name] = [exposure[1][name] for exposure in exposures]
            continue
        polygons = []
        for exposure in exposures:
            x, y = plane.world_to_pixel(exposure[1][name])
            polygons.append(Polygon(np.column_stack([x, y])))
        merged = unary_union(polygons)
        parts = [merged] if merged.geom_type == 'Polygon' else list(merged.geoms)
        result[name] = [plane.pixel_to_world(*np.asarray(part.exterior.coords).T)
                        for part in parts]
    return result


def exposure_groups(directory):
    """Group RATE exposures by program/observation/visit and mode, across midnight.

    Inspect only the directory itself. Ignore images and later-stage products;
    prefer NRS1 when both detectors exist for the same exposure.
    """
    candidates = {}
    for path in sorted(directory.iterdir()):
        if not path.is_file() or not path.name.lower().endswith(('_rate.fits', '_rateints.fits')):
            continue
        with fits.open(path) as hdus:
            header = hdus[0].header.copy()
            if 'SCI' in hdus:
                header.update(hdus['SCI'].header)
        if header.get('INSTRUME', '').upper() != 'NIRSPEC':
            continue
        if header.get('EXP_TYPE', '').upper() not in ('NRS_IFU', 'NRS_FIXEDSLIT', 'NRS_MSASPEC'):
            continue
        required = ['PROGRAM', 'OBSERVTN', 'VISIT', 'GRATING', 'FILTER', 'DATE-OBS']
        missing = [key for key in required if not header.get(key)]
        if missing:
            raise ValueError(f'{path}: missing grouping metadata {", ".join(missing)}')
        # Filenames identify paired detector products; unknown naming is kept distinct.
        identity = re.sub(r'_nrs[12]_', '_nrs_', path.name.lower())
        identity = identity.replace('_rateints.fits', '_rate.fits')
        rank = (0 if header.get('DETECTOR', '').upper() == 'NRS1' or '_nrs1_' in path.name.lower() else 1,
                0 if path.name.lower().endswith('_rate.fits') else 1)
        if identity not in candidates or rank < candidates[identity][0]:
            candidates[identity] = (rank, path, header)
    groups = defaultdict(list)
    dates = defaultdict(list)
    for _, path, header in candidates.values():
        key = tuple(str(header[k]) for k in
                    ['PROGRAM', 'OBSERVTN', 'VISIT', 'GRATING', 'FILTER', 'EXP_TYPE'])
        groups[key].append(path)
        dates[key].append(str(header['DATE-OBS']))
    if not groups:
        raise ValueError(f'No NIRSpec RATE or RATEINTS science exposures found in {directory}')
    return {(min(dates[key]), *key): sorted(paths) for key, paths in sorted(groups.items())}


def target_name(header, override=None):
    """Use the exposure target name, allowing an explicit human-readable override."""
    return str(override or header.get('TARGNAME') or 'unknown-target').strip() or 'unknown-target'


def exposure_set(path):
    """JWST filename visit-group/sequence/activity identifier, when available."""
    match = re.match(r'jw\d{11}_(\d{5})_\d{5}_', path.name, re.IGNORECASE)
    return match[1] if match else None


def pointing_groups(exposures, mode='auto', max_separation=1.):
    """Complete-link groups: no pair of placements exceeds the limit (arcsec).

    Compare sky centers of the IFU and all fixed slits so roll changes also
    separate groups. Complete linkage prevents a chain of small steps from
    joining widely separated placements. Input order sets stable output order.
    """
    if mode == 'visit':
        return [exposures]
    if mode == 'exposure':
        return [[exposure] for exposure in exposures]
    if len(exposures) < 2:
        return [exposures]
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    distances = np.zeros((len(exposures), len(exposures)))
    for name in ['NRS_FULL_IFU'] + [n for n in NAMES if n.endswith('_SLIT')]:
        vectors = np.array([e[1][name][:-1].cartesian.xyz.value.mean(axis=1) for e in exposures])
        centers = SkyCoord(ra=np.arctan2(vectors[:, 1], vectors[:, 0]) * u.rad,
                           dec=np.arctan2(vectors[:, 2], np.hypot(vectors[:, 0], vectors[:, 1])) * u.rad)
        distances = np.maximum(distances, centers[:, None].separation(centers[None, :]).arcsec)
    np.fill_diagonal(distances, 0.)
    labels = fcluster(linkage(squareform(distances, checks=False), method='complete'),
                      t=max_separation, criterion='distance')
    groups = {}
    for label, exposure in zip(labels, exposures):
        groups.setdefault(int(label), []).append(exposure)
    return list(groups.values())


def group_output_name(directory, key, fszoom, target=None, pointing=None):
    date, program, observation, visit, grating, filt, mode = key
    fields = [f'jw{program.zfill(5)}', f'obs{observation.zfill(3)}',
              f'visit{visit.zfill(3)}', date, f'{grating}-{filt}', mode,
              'coverage_FSzoom' if fszoom else 'coverage_full']
    if pointing:
        fields.insert(-1, pointing)
    if target:
        fields.insert(0, target)
    return '_'.join(re.sub(r'[^A-Za-z0-9_.-]+', '-', field) for field in fields) + '.png'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='NIRSpec exposure or directory of RATE exposures')
    parser.add_argument('--output', type=Path, help='PNG path for a file; output directory for directory input (default: current working directory)')
    parser.add_argument('--image', type=Path, help='Use any user-supplied 2D celestial-WCS FITS background instead of WISE')
    parser.add_argument('--cache', type=Path, default=Path(__file__).resolve().parent / 'finder_cache')
    parser.add_argument('--size', type=float, help='Square chart width in arcminutes')
    parser.add_argument('--FSzoom', action='store_true', help='Zoom to IFU and adjacent fixed slits, about 100 x 60 arcsec; --size overrides width')
    parser.add_argument('--regions', action='store_true', help='Also write DS9 aperture polygons')
    parser.add_argument('--fixed-slit-outlines', choices=['auto', 'merged', 'individual'], default='auto',
                        help='Directory fixed-slit outlines: auto merges for IFU and keeps individual footprints for MSA')
    parser.add_argument('--pointing-grouping', choices=['auto', 'visit', 'exposure'], default='auto',
                        help='Directory charts: cluster nearby placements (default), combine visit, or one per exposure')
    parser.add_argument('--pointing-separation', type=float, default=1., metavar='ARCSEC',
                        help='Maximum separation within an automatic pointing group (default: 1 arcsec)')
    parser.add_argument('--prefix', '--target-name', dest='target_name',
                        help='Override the header target name in filename prefixes and chart titles')
    args = parser.parse_args()
    if args.size is not None and (not np.isfinite(args.size) or args.size <= 0):
        parser.error('--size must be positive and finite')
    if not np.isfinite(args.pointing_separation) or args.pointing_separation <= 0:
        parser.error('--pointing-separation must be positive and finite')
    if args.input.is_dir():
        output_dir = args.output or Path.cwd()
        if output_dir.suffix.lower() == '.png' or (output_dir.exists() and not output_dir.is_dir()):
            parser.error('For directory input, --output must be a directory')
        try:
            groups = exposure_groups(args.input)
        except ValueError as error:
            parser.error(str(error))
        for key, paths in groups.items():
            exposures = [(path, *geometry(path)) for path in paths]
            # Different named targets must never silently share a finder chart.
            targets = defaultdict(list)
            for exposure in exposures:
                targets[target_name(exposure[6])].append(exposure)
            index = 0
            for members in targets.values():
                for subset in pointing_groups(members, args.pointing_grouping, args.pointing_separation):
                    index += 1
                    sets = sorted({value for e in subset if (value := exposure_set(e[0]))})
                    pointing = f'p{index:02d}' + ('_' + '-'.join(sets) if sets else '')
                    group_args = argparse.Namespace(**vars(args))
                    group_args.input = subset[0][0]
                    group_args.pointing_label = pointing
                    dates = sorted({str(e[6]['DATE-OBS']) for e in subset})
                    subset_key = (dates[0], *key[1:])
                    group_args.output = output_dir / group_output_name(
                        args.input, subset_key, args.FSzoom, target_name(subset[0][6], args.target_name),
                        pointing)
                    render_chart(group_args, exposures=subset, group_key=subset_key)
    else:
        render_chart(args)


def render_chart(args, exposures=None, group_key=None):
    if exposures:
        _, footprints, center, automatic_size, target, attitude, header = exposures[0]
    else:
        footprints, center, automatic_size, target, attitude, header = geometry(args.input)
    if args.FSzoom:
        zoom_names = ['NRS_FULL_IFU', 'NRS_S200A1_SLIT', 'NRS_S200A2_SLIT',
                      'NRS_S400A1_SLIT', 'NRS_S1600A1_SLIT']
        corners = SkyCoord(np.concatenate([footprints[name].ra.deg[:-1] for name in zoom_names]),
                           np.concatenate([footprints[name].dec.deg[:-1] for name in zoom_names]), unit='deg')
        frame = footprints['NRS_S200A1_SLIT'][0].skyoffset_frame()
        offsets = corners.transform_to(frame)
        center = SkyCoord(lon=(offsets.lon.min() + offsets.lon.max()) / 2,
                          lat=(offsets.lat.min() + offsets.lat.max()) / 2, frame=frame).icrs
        automatic_size = 100 / 60
    size = args.size if args.size is not None else automatic_size
    height = size * .6 if args.FSzoom else size
    if not np.isfinite(size) or size <= 0:
        raise ValueError('--size must be positive and finite')
    chart_target = target_name(header, getattr(args, 'target_name', None))
    safe_target = re.sub(r'[^A-Za-z0-9_.-]+', '-', chart_target)
    output = args.output or Path.cwd() / (safe_target + '_' + args.input.stem + '_finder.png')
    output.parent.mkdir(parents=True, exist_ok=True)
    fixed_slit_outlines = getattr(args, 'fixed_slit_outlines', 'auto')
    if fixed_slit_outlines == 'auto':
        fixed_slit_outlines = 'individual' if header.get('EXP_TYPE') == 'NRS_MSASPEC' else 'merged'
    display_footprints = (coverage_union(exposures, center, args.FSzoom,
                                        exposure_type=header.get('EXP_TYPE'),
                                        fixed_slit_outlines=fixed_slit_outlines)
                          if exposures else footprints)
    # Regions can be useful even when image retrieval fails.
    if args.regions:
        write_regions(output.with_suffix('.reg'), display_footprints, frame='icrs' if exposures else 'fk5')
    if args.image:
        data, wcs = image_hdu(args.image)
        cut = Cutout2D(data, center, (height, size) * u.arcmin, wcs=wcs, mode='partial', fill_value=np.nan)
        (data, wcs), provenance = (cut.data, cut.wcs), str(args.image)
    else:
        (data, wcs), provenance = wise_image(center, size, args.cache)
    data, wcs = orient_msa(data, wcs, center, size, footprints,
                           height_arcmin=height if args.FSzoom else None)
    finite = data[np.isfinite(data)]
    if not len(finite):
        raise ValueError('Image has no finite pixels.')
    vmin, vmax = PercentileInterval(99).get_limits(finite)
    fig = plt.figure(figsize=(12, 7.2) if args.FSzoom else (9, 9))
    ax = fig.add_subplot(111, projection=wcs)
    ax.imshow(data, origin='lower', cmap='gray', norm=ImageNormalize(vmin=vmin, vmax=vmax,
                                                                  stretch=AsinhStretch()))
    # Separate the crowded central apertures into a label column. Preserve
    # their vertical order so their leader lines do not cross one another.
    central_names = ['NRS_FULL_IFU', 'NRS_S200A1_SLIT', 'NRS_S200A2_SLIT',
                     'NRS_S400A1_SLIT', 'NRS_S1600A1_SLIT']
    label_order = sorted(central_names, key=lambda name:
                         np.mean(wcs.world_to_pixel(footprints[name])[1][:-1]), reverse=True)
    label_positions = {name: (0.065, y) for name, y in
                       zip(label_order, np.linspace(0.61, 0.39, len(label_order)))}
    labeled = set()
    for name, coordinates in footprint_parts(display_footprints):
        color = 'cyan' if 'MSA' in name else ('magenta' if 'IFU' in name else 'yellow')
        x, y = wcs.world_to_pixel(coordinates)
        # Narrow fixed slits are only a few display pixels wide in FSzoom;
        # thick outlines hide the background inside their true boundaries.
        ax.plot(x, y, color=color, linewidth=0.4 if args.FSzoom else 1.3)
        if name in labeled:
            continue
        labeled.add(name)
        label = name.replace('NRS_FULL_', '').replace('NRS_', '').replace('_SLIT', '')
        if args.FSzoom:
            if name in central_names:
                ax.annotate(label, (np.mean(x[:-1]), np.max(y)), xytext=(0, 7),
                            textcoords='offset points', ha='center', color=color, fontsize=8,
                            bbox=dict(facecolor='black', edgecolor='none', alpha=.5, pad=1))
        elif name in label_positions:
            ax.annotate(label, (np.mean(x[:-1]), np.mean(y[:-1])),
                        xytext=label_positions[name], textcoords='axes fraction',
                        ha='left', va='center', color=color, fontsize=8,
                        bbox=dict(facecolor='black', edgecolor='none', alpha=0.65, pad=2),
                        arrowprops=dict(arrowstyle='-', color=color, linewidth=0.7,
                                        shrinkA=4, shrinkB=3))
        else:
            ax.annotate(label, (np.mean(x[:-1]), np.mean(y[:-1])), xytext=(4, 5),
                        textcoords='offset points', color=color, fontsize=8)
    ax.set_xlim(-0.5, data.shape[1] - 0.5)
    ax.set_ylim(-0.5, data.shape[0] - 0.5)
    ax.coords[0].set_axislabel('Right ascension (ICRS)')
    ax.coords[1].set_axislabel('Declination (ICRS)')
    ax.coords.grid(color='white', alpha=0.25)
    # Conventional two-arm N/E compass, derived from the displayed celestial WCS.
    # Axes coordinates keep the marker a fixed size regardless of image dimensions.
    cx, cy = wcs.world_to_pixel(center)
    origin = np.array([0.12, 0.88])
    ax.plot(origin[0], origin[1], 'o', color='black', markersize=3,
            transform=ax.transAxes, zorder=10)
    for label, angle in [('N', 0 * u.deg), ('E', 90 * u.deg)]:
        sky_tip = center.directional_offset_by(angle, 10 * u.arcsec)
        tx, ty = wcs.world_to_pixel(sky_tip)
        direction = np.array([(tx - cx) / data.shape[1], (ty - cy) / data.shape[0]])
        direction /= np.linalg.norm(direction)
        arm_length = 0.08 if label == 'N' else 0.05
        tip = origin + arm_length * direction
        ax.plot([origin[0], tip[0]], [origin[1], tip[1]], color='black', linewidth=2,
                transform=ax.transAxes, zorder=10,
                path_effects=[path_effects.Stroke(linewidth=4, foreground='white'),
                              path_effects.Normal()])
        text_position = origin + (arm_length + 0.018) * direction
        ax.text(*text_position, label, color='black', fontsize=11, fontweight='bold',
                ha='center', va='center', transform=ax.transAxes, zorder=10,
                bbox=dict(facecolor='white', edgecolor='none', alpha=0.8, pad=1))
    fid_aperture = pysiaf.Siaf('NIRSpec')['NRS_S200A1_SLIT']
    if 'V2_REF' in attitude:
        matrix = rotations.attitude(*[attitude[k] for k in
                                      ['V2_REF', 'V3_REF', 'RA_REF', 'DEC_REF', 'ROLL_REF']])
    else:
        matrix = rotations.attitude(0, 0, attitude['RA_V1'], attitude['DEC_V1'], attitude['PA_V3'])
    row_direction = fixed_slit_row_direction(fid_aperture, matrix, wcs, data.shape)
    row_origin = np.array([.80, .84])
    bottom = row_origin - .055 * row_direction
    top = row_origin + .055 * row_direction
    ax.annotate('', xy=top, xytext=bottom, xycoords='axes fraction',
                arrowprops=dict(arrowstyle='-|>', color='yellow', linewidth=2,
                                mutation_scale=14,
                                path_effects=[path_effects.Stroke(linewidth=4, foreground='black'),
                                              path_effects.Normal()]), zorder=10)
    ax.text(.80, .97, 'Rows increase', transform=ax.transAxes, ha='center', va='center',
            color='yellow', fontsize=8, zorder=10,
            bbox=dict(facecolor='black', edgecolor='none', alpha=.65, pad=2))
    fid_ra, fid_dec = rotations.pointing(matrix, fid_aperture.V2Ref, fid_aperture.V3Ref)
    fiducial = SkyCoord(fid_ra, fid_dec, unit='deg')
    fid_text = fiducial.to_string('hmsdms', sep=':', precision=2)
    background_label = args.image.name if args.image else 'WISE W1 (3.4 μm)'
    exposure_label = args.input.name
    if group_key:
        date, program, observation, visit, grating, filt, mode = group_key
        exposure_label = (f'{grating}/{filt} • DATE-OBS: {date} (UTC) • '
                          f'Observation {observation}, visit {visit} • {len(exposures)} exposures')
        exposure_label += f"\nPointing {getattr(args, 'pointing_label', '')}"
    ax.set_title(f'{chart_target} • NIRSpec overview • {background_label}\n{exposure_label}\n'
                 f'S200A1 center (ICRS): {fid_text}', fontsize=10, pad=12)
    fig.text(0.5, 0.025, 'MSA: cyan   IFU: magenta   Fixed slits: yellow',
             ha='center', fontsize=9)
    fig.text(0.5, 0.005, f'Field of view: {size:.2f} × {height:.2f} arcmin',
             ha='center', fontsize=9)
    fig.savefig(output, dpi=180, bbox_inches='tight')
    plt.close(fig)
    output.with_suffix('.json').write_text(json.dumps({
        'input': str(args.input.resolve()), 'image': provenance, 'attitude': attitude,
        'pysiaf_version': pysiaf.__version__, 'siaf_prd': str(pysiaf.JWST_PRD_VERSION),
        'orientation': 'Mean MSA edges aligned with plot axes; IFU left',
        'fiducial': {'aperture': 'S200A1', 'ra_deg': float(fid_ra), 'dec_deg': float(fid_dec)},
        'size_arcmin': size, 'height_arcmin': height, 'FSzoom': args.FSzoom, 'exposure_type': header.get('EXP_TYPE'),
        'note': (('Merged IFU coverage and individual fixed-slit footprints per exposure; '
                  if fixed_slit_outlines == 'individual' else
                  'Outer boundaries of constituent IFU and fixed-slit coverage unions; ') +
                 'header-derived positions without astrometric registration.' if exposures else
                 'Single header attitude; combined-product constituent pointings are not reconstructed.'),
        **({'inputs': [str(e[0].resolve()) for e in exposures],
            'target_name': chart_target,
            'pointing_group': getattr(args, 'pointing_label', None),
            'pointing_grouping': getattr(args, 'pointing_grouping', 'auto'),
            'pointing_separation_arcsec': getattr(args, 'pointing_separation', 1.),
            'exposure_sets': sorted({value for e in exposures if (value := exposure_set(e[0]))}),
            'dates_obs': sorted({str(e[6]['DATE-OBS']) for e in exposures}),
            'group': dict(zip(['date_obs', 'program', 'observation', 'visit', 'grating', 'filter', 'exposure_type'], group_key)),
            'pointings': [{'input': str(e[0].resolve()), 'attitude': e[5],
                           'dither': e[6].get('PATT_NUM')} for e in exposures],
            'coverage_vertices_icrs_deg': {
                name: [[[float(ra), float(dec)] for ra, dec in zip(part.ra.deg, part.dec.deg)]
                       for part in parts] for name, parts in display_footprints.items()
                if isinstance(parts, list)}} if exposures else {})
    }, indent=2))
    print(f'Saved {output}')


if __name__ == '__main__':
    main()
