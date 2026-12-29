"""Shared sky-placement groups and names for finder charts and FS products.

Pointings describe instrument placement, not source-extraction transverse bins
or background epochs. Detector pairs are clustered once and expanded afterward.
"""
from collections import defaultdict
from pathlib import Path
import re

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import pysiaf
from pysiaf.utils import rotations


NAMES = ([f'NRS_FULL_MSA{i}' for i in range(1, 5)] + ['NRS_FULL_IFU'] +
         [f'NRS_{s}_SLIT' for s in ['S200A1', 'S200A2', 'S400A1', 'S1600A1', 'S200B1']])


def geometry(path):
    with fits.open(path) as hdus:
        primary = hdus[0].header.copy()
        if primary.get('INSTRUME', '').upper() != 'NIRSPEC':
            raise ValueError('Input must identify INSTRUME=NIRSPEC.')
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


def exposure_identity(path):
    """Identity shared by RATE/CAL products and both detectors."""
    name = re.sub(r'_nrs[12]_', '_nrs_', Path(path).name.lower())
    return re.sub(r'_(rateints|rate|cal|s2d)\.fits$', '', name)


def exposure_set(path):
    match = re.match(r'jw\d{11}_(\d{5})_\d{5}_', Path(path).name, re.IGNORECASE)
    return match[1] if match else None


def pointing_groups(exposures, mode='auto', max_separation=1.):
    """Complete linkage using the largest IFU/fixed-slit center displacement."""
    if mode not in ('auto', 'visit', 'exposure'):
        raise ValueError(f'Unknown pointing grouping: {mode}')
    if not np.isfinite(max_separation) or max_separation <= 0:
        raise ValueError('Pointing separation must be positive and finite')
    if not exposures:
        return []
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


def safe_component(value):
    return re.sub(r'[^A-Za-z0-9_-]+', '-', str(value).strip()) or 'unknown-target'


def exposure_times(exposure):
    """MJD interval, with DATE-OBS/TIME-OBS fallback for header-only inputs."""
    h = exposure[6]
    start = (float(h['EXPSTART']) if 'EXPSTART' in h else
             float(Time(str(h['DATE-OBS']) + 'T' + str(h.get('TIME-OBS', '00:00:00')),
                        format='isot', scale='utc').mjd))
    end = float(h.get('EXPEND', start))
    if not np.isfinite(start) or not np.isfinite(end) or end < start:
        raise ValueError(f'Invalid observation times in {exposure[0]}')
    return start, end


def temporal_groups(exposures):
    """Split at gaps strictly greater than two days, retaining midnight visits."""
    groups = []
    previous_end = None
    for exposure in sorted(exposures, key=lambda e: (exposure_times(e)[0], exposure_identity(e[0]))):
        start, end = exposure_times(exposure)
        if previous_end is None or start - previous_end > 2.:
            groups.append([])
        groups[-1].append(exposure)
        previous_end = max(previous_end, end) if previous_end is not None else end
    return [sorted(group, key=lambda e: exposure_identity(e[0])) for group in groups]


def pointing_records(exposures, mode='auto', max_separation=1.):
    """Canonical groups by target/sequence/configuration, time gap and placement.

    EXP_TYPE is absent so IFU RATEs and their FS CALs name the same placement.
    Time gaps greater than two days split even in visit mode; UTC midnight
    alone never splits a group. Geometry is clustered within each time block.
    """
    bases = defaultdict(list)
    for exposure in sorted(exposures, key=lambda e: exposure_identity(e[0])):
        h = exposure[6]
        key = (str(h.get('TARGNAME') or 'unknown-target').strip(),
               str(h['PROGRAM']).zfill(5), str(h['OBSERVTN']).zfill(3),
               str(h['VISIT']).zfill(3), str(h['GRATING']).upper(), str(h['FILTER']).upper())
        bases[key].append(exposure)
    records = []
    for key, members in sorted(bases.items()):
        target, program, observation, visit, grating, filt = key
        index = 0
        for block in temporal_groups(members):
            date = min(str(e[6]['DATE-OBS']) for e in block)
            for subset in pointing_groups(block, mode, max_separation):
                index += 1
                sets = sorted({value for e in subset if (value := exposure_set(e[0]))})
                label = f'p{index:02d}' + ('_' + '-'.join(sets) if sets else '')
                identifier = '_'.join(map(safe_component, [target, f'jw{program}',
                    f'obs{observation}', f'visit{visit}', date, f'{grating}-{filt}', label]))
                records.append(dict(id=identifier, label=label, date=date, target=target,
                    program=program, observation=observation, visit=visit, grating=grating,
                    filter=filt, start_mjd=min(exposure_times(e)[0] for e in subset),
                    end_mjd=max(exposure_times(e)[1] for e in subset),
                    exposure_ids=sorted({exposure_identity(e[0]) for e in subset}),
                    exposures=subset, fs_directory=f'FS/pointings/{identifier}'))
    return records


def plan_pointings(files, mode='auto', max_separation=1., attitude_files=None):
    """Plan CAL membership, preferring matching RATE attitudes when supplied."""
    files = sorted(map(Path, files))
    attitudes = {}
    for path in sorted(map(Path, attitude_files or [])):
        attitudes.setdefault(exposure_identity(path), path)
    paired = defaultdict(list)
    for path in files:
        paired[exposure_identity(path)].append(path)
    exposures = []
    for identity, members in sorted(paired.items()):
        representative = min(members, key=lambda p: ('_nrs1_' not in p.name.lower(), p.name))
        attitude_path = attitudes.get(identity, representative)
        exposures.append((representative, *geometry(attitude_path)))
    # Keep the finder numbering even if Spec2 omitted an exposure without FS
    # coverage. Its RATE placement still participates in the common plan.
    for identity, path in sorted(attitudes.items()):
        if identity not in paired:
            exposures.append((path, *geometry(path)))
    records = pointing_records(exposures, mode, max_separation)
    for record in records:
        record['files'] = sorted(str(p.resolve()) for e in record.pop('exposures')
                                 for p in paired.get(exposure_identity(e[0]), []))
        if record['files']:
            # Placement uses one representative attitude; temporal provenance
            # must cover every CAL actually included, on both detectors.
            times = [exposure_times((p, None, None, None, None, None, fits.getheader(p)))
                     for p in record['files']]
            record['start_mjd'] = min(start for start, end in times)
            record['end_mjd'] = max(end for start, end in times)
    return [record for record in records if record['files']]


def prepare_pointing_roots(fs_root, records, mode='auto', max_separation=1., base_root=None):
    """Link original CAL/S2D inputs; reject old membership before reusing outputs."""
    import json
    fs_root = Path(fs_root)
    base_root = Path(base_root) if base_root is not None else fs_root
    manifest = fs_root / 'pointing_groups.json'
    plan = dict(grouping=mode, separation_arcsec=max_separation, time_gap_days=2., groups=records)
    def membership(value):
        return dict(value, groups=[{k: v for k, v in r.items() if k != 'exposure_ids'}
                                   for r in value['groups']])
    if manifest.exists() and membership(json.loads(manifest.read_text())) != membership(plan):
        raise ValueError(f'Pointing membership/settings changed in {manifest}; '
                         'archive the previous pointing outputs and manifest before regrouping')
    roots = []
    for record in records:
        root = base_root / 'pointings' / record['id']
        l2b = root / 'L2b'
        expected = {Path(p).name for p in record['files']}
        if l2b.exists() and {p.name for p in l2b.glob('*_cal.fits')} - expected:
            raise ValueError(f'Stale pointing CAL membership in {l2b}')
        l2b.mkdir(parents=True, exist_ok=True)
        for filename in record['files']:
            cal = Path(filename)
            products = [cal, cal.with_name(cal.name.replace('_cal.fits', '_s2d.fits'))]
            for product in products:
                if not product.is_file():
                    continue
                link = l2b / product.name
                if link.is_symlink() or link.exists():
                    if link.resolve() != product.resolve():
                        raise ValueError(f'Unexpected pointing input: {link}')
                else:
                    link.symlink_to(product.resolve())
        (root / 'pointing.json').write_text(json.dumps(record, indent=2) + '\n')
        roots.append(root)
    fs_root.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(plan, indent=2) + '\n')
    return roots
