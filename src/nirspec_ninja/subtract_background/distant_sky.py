"""Propose compact IFU background regions far from detected bright emission.

Distance is a geometric ranking, not evidence that candidate pixels contain
only sky. Review extracted line residuals before using any candidate.
"""
import argparse
import heapq
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, label, maximum_filter
from scipy.spatial import cKDTree
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from jwst import datamodels
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from .ifu_background import spatial_median, _median, extract_background, discover_cubes, _prepare_extraction
from .source_free_background import source_mask


def bright_pixels(image, threshold=4.):
    """Positive spatial contrast, using the same MAD convention as source_mask."""
    good = np.isfinite(image)
    if not good.any():
        return np.zeros(image.shape, bool)
    center = np.median(image[good])
    scatter = 1.4826 * np.median(abs(image[good] - center))
    floor = np.finfo(float).eps * max(1., float(np.max(abs(image[good]))))
    return good & ((image - center) / max(scatter, floor) > threshold)


def propose_regions(footprint, eligible, bright, coordinates, *, pixels=50,
                    per_pointing=2, min_source_pixels=3, min_distance_arcsec=0.):
    """Rank separated local distance maxima and grow connected candidate patches.

    coordinates[y,x] supplies two tangent-plane coordinates in arcsec. Remove
    bright components smaller than min_source_pixels from the distance reference
    only; eligibility independently excludes all original detections. Pointings
    are connected coverage components. No bright reference in a pointing means
    no defensible ranking there, rather than an infinite-distance candidate.
    """
    footprint, eligible, bright = [np.asarray(a, bool) for a in (footprint, eligible, bright)]
    coordinates = np.asarray(coordinates, float)
    if footprint.ndim != 2 or eligible.shape != footprint.shape or bright.shape != footprint.shape:
        raise ValueError('Masks must have matching two-dimensional shapes')
    if coordinates.shape != footprint.shape + (2,) or not np.isfinite(coordinates[footprint]).all():
        raise ValueError('Finite angular coordinates are required across the footprint')
    if any(not isinstance(n, (int, np.integer)) or n < 1 for n in (pixels, per_pointing, min_source_pixels)):
        raise ValueError('Region size, regions per pointing and source support must be positive integers')
    if not np.isfinite(min_distance_arcsec) or min_distance_arcsec < 0:
        raise ValueError('Minimum separation must be nonnegative and finite')
    structure = np.ones((3, 3), bool)
    sources, nsource = label(bright & footprint, structure=structure)
    sizes = np.bincount(sources.ravel())
    supported = (sources > 0) & (sizes[sources] >= min_source_pixels)
    components, npoint = label(footprint, structure=structure)
    # Stable left-to-right IDs for diagnostics, independent of label scan order.
    ids = sorted(range(1, npoint + 1), key=lambda i: np.argwhere(components == i)[:, 1].mean())
    distance = np.full(footprint.shape, np.nan)
    regions, notes = [], []
    for pointing, component in enumerate(ids, 1):
        field = components == component
        reference = supported & field
        allowed = eligible & field
        if not reference.any():
            notes.append(f'P{pointing}: no supported bright emission; no regions proposed')
            continue
        tree = cKDTree(coordinates[reference])
        distance[field] = tree.query(coordinates[field])[0]
        allowed &= distance >= min_distance_arcsec
        occupied = np.zeros(field.shape, bool)
        # Maxima are defined inside the usable field, not across missing coverage.
        ranking = np.where(allowed, distance, -np.inf)
        maxima = allowed & (ranking == maximum_filter(ranking, size=5, mode='constant', cval=-np.inf))
        seeds = np.argwhere(maxima)
        order = np.argsort(-ranking[maxima], kind='stable')
        for seed in seeds[order]:
            y, x = map(int, seed)
            available = allowed & ~binary_dilation(occupied, structure=structure, iterations=2)
            if not available[y, x]:
                continue
            # Best-first connected growth keeps the farthest available pixels.
            chosen = np.zeros(field.shape, bool)
            seen = {(y, x)}
            frontier = [(-distance[y, x], y, x)]
            while frontier and chosen.sum() < pixels:
                _, yy, xx = heapq.heappop(frontier)
                chosen[yy, xx] = True
                for dy in (-1, 0, 1):
                    for dx in (-1, 0, 1):
                        ny, nx = yy + dy, xx + dx
                        if (0 <= ny < field.shape[0] and 0 <= nx < field.shape[1]
                                and available[ny, nx] and (ny, nx) not in seen):
                            seen.add((ny, nx))
                            heapq.heappush(frontier, (-distance[ny, nx], ny, nx))
            if chosen.sum() != pixels:
                continue
            number = sum(r['pointing'] == pointing for r in regions) + 1
            regions.append(dict(name=f'P{pointing} candidate {number}', pointing=pointing,
                mask=chosen, seed_yx=[y, x], pixels=int(chosen.sum()),
                min_distance_arcsec=float(distance[chosen].min()),
                median_distance_arcsec=float(np.median(distance[chosen])),
                max_distance_arcsec=float(distance[chosen].max())))
            occupied |= chosen
            if number == per_pointing:
                break
        if not any(r['pointing'] == pointing for r in regions):
            notes.append(f'P{pointing}: no separated patch with {pixels} eligible pixels')
    return regions, distance, supported, notes


def angular_coordinates(cube_path, shape):
    """Use the saved celestial WCS so ranking is independent of cube rotation."""
    yy, xx = np.indices(shape)
    with datamodels.open(cube_path) as cube:
        ra, dec, _ = cube.meta.wcs(xx, yy, np.full(shape, cube.data.shape[0] // 2))
    sky = SkyCoord(ra * u.deg, dec * u.deg)
    center = SkyCoord(np.nanmedian(ra) * u.deg, np.nanmedian(dec) * u.deg)
    dx, dy = center.spherical_offsets_to(sky)
    return np.stack((dx.to_value(u.arcsec), dy.to_value(u.arcsec)), axis=-1)


def analyze_cube(cube_path, output_dir=None, *, pixels=50, per_pointing=2,
                 threshold=4., padding=2, coverage_fraction=.8, line_markers=None,
                 prism_smoothing_fraction=.02, high_smoothing_fraction=.4, medium_smoothing_fraction=.2, min_distance_arcsec=0.):
    """Write separate candidate spectra and distance diagnostics; preserve inputs."""
    if not 0 < coverage_fraction <= 1:
        raise ValueError('coverage_fraction must be in (0, 1]')
    cube_path = Path(cube_path).expanduser().resolve()
    if 'BGSUB' in cube_path.name.upper():
        raise ValueError('Use an unsubtracted cube')
    with fits.open(cube_path) as h:
        config = h[0].header['GRATING'] + '_' + h[0].header['FILTER']
        data, dq = h['SCI'].data, h['DQ'].data
        weight = h['WMAP'].data if 'WMAP' in h else None
        excluded, white, score, coverage, lines = source_mask(data, dq, weight,
            threshold=threshold, padding=padding, return_details=True)
        covered = np.isfinite(data)
        if weight is not None:
            covered &= np.isfinite(weight) & (weight > 0)
        footprint = covered.any(axis=0)
    bright = bright_pixels(white, threshold)
    for image in [lines['image']] + lines['images']:
        bright |= bright_pixels(image, threshold)
    # Per-pointing spectral-coverage requirement avoids using intermittently
    # valid corners as an apparent route to larger source separation.
    components, count = label(footprint, structure=np.ones((3, 3), bool))
    eligible = np.zeros(footprint.shape, bool)
    for i in range(1, count + 1):
        field = components == i
        eligible |= field & (coverage >= coverage_fraction * coverage[field].max()) & (coverage > 0) & ~excluded
    coordinates = angular_coordinates(cube_path, footprint.shape)
    regions, distance, supported, notes = propose_regions(
        footprint, eligible, bright, coordinates, pixels=pixels, per_pointing=per_pointing,
        min_distance_arcsec=min_distance_arcsec)
    if not regions:
        raise ValueError('No candidate regions: ' + '; '.join(notes))
    out = Path(output_dir) if output_dir else cube_path.parent / (cube_path.stem + '_distant_sky_candidates')
    out.mkdir(parents=True, exist_ok=True)
    report = dict(input_cube=str(cube_path), threshold=threshold, padding_pixels=padding,
        reference='white light and two line images; connected detections >=3 spaxels',
        eligibility='all three masks passed; two-layer perimeter cut; spectral coverage requirement',
        coverage_fraction=coverage_fraction, pixels_per_candidate=pixels,
        min_distance_arcsec=min_distance_arcsec,
        distance='Euclidean angular distance to nearest supported bright spaxel in the same pointing',
        selection='separated local maxima, followed by connected best-first growth',
        units='arcsec', notes=notes, candidates=[])
    smoothing = dict(prism_smoothing_fraction=prism_smoothing_fraction,
                     high_smoothing_fraction=high_smoothing_fraction,
                     medium_smoothing_fraction=medium_smoothing_fraction)
    results = []
    prepared = _prepare_extraction(cube_path)
    for region in regions:
        name = region['name'].replace(' ', '_')
        mask_path = out / f'{name}_inclusion_mask.npy'
        np.save(mask_path, region['mask'])
        result = extract_background(cube_path, out / name, spatial_mask=region['mask'],
                                    background_source='peripheral_IFU', _prepared=prepared, **smoothing)
        entry = {k: v for k, v in region.items() if k != 'mask'}
        entry.update(mask_path=str(mask_path), spectrum_path=result['spectrum_path'],
            min_spaxels=int(result['n_spaxels'][result['n_spaxels'] > 0].min()),
            max_spaxels=int(result['n_spaxels'].max()), empty_planes=int((result['n_spaxels'] == 0).sum()))
        report['candidates'].append(entry)
        results.append(result)
    pooled_mask = np.logical_or.reduce([region['mask'] for region in regions])
    np.save(out / 'All_candidates_inclusion_mask.npy', pooled_mask)
    pooled_result = extract_background(cube_path, out / 'All_candidates', spatial_mask=pooled_mask,
                                       background_source='peripheral_IFU', _prepared=prepared, **smoothing)
    report['combined'] = dict(pixels=int(pooled_mask.sum()),
        estimator='median of pooled valid spaxels at each wavelength',
        spectrum_path=pooled_result['spectrum_path'],
        mask_path=str(out / 'All_candidates_inclusion_mask.npy'),
        min_spaxels=int(pooled_result['n_spaxels'][pooled_result['n_spaxels'] > 0].min()),
        max_spaxels=int(pooled_result['n_spaxels'].max()),
        empty_planes=int((pooled_result['n_spaxels'] == 0).sum()))
    marker_wavelengths = ([float(value) for value in line_markers] if line_markers is not None
                          else [float(results[0]['wavelength'][i]) for i in lines['peaks']])
    report['line_marker_wavelengths_um'] = marker_wavelengths
    np.save(out / 'distance_arcsec.npy', distance)
    np.save(out / 'bright_reference_mask.npy', supported)
    np.save(out / 'eligible_mask.npy', eligible)
    (out / 'selection.json').write_text(json.dumps(report, indent=2) + '\n')
    np.savez_compressed(out / "diagnostic_images.npz", white=white,
                        line_image=lines["image"], footprint=footprint,
                        eligible=eligible, distance=distance, supported=supported)
    diagnostic = plot_candidates(out, report, regions, results, pooled_result,
                                 white, lines["image"], footprint, eligible, distance, supported)
    return report, diagnostic


def plot_candidates(out, report, regions, results, pooled_result,
                    white, line_image, footprint, eligible, distance, supported):
    """Draw the candidate page from measured spectra and saved image arrays."""
    config = Path(report["combined"]["spectrum_path"]).name.removesuffix("_smoothed_bkg.csv")
    pixels, threshold = report["pixels_per_candidate"], report["threshold"]
    padding, coverage_fraction = report["padding_pixels"], report["coverage_fraction"]
    marker_wavelengths = report["line_marker_wavelengths_um"]
    pooled_mask = np.logical_or.reduce([region["mask"] for region in regions])
    spectrum_count = len(regions) + 1
    spectrum_panel_count = spectrum_count + 1  # Final smoothed-curve comparison.
    fig = Figure(figsize=(14, 7 + 3.4 * int(np.ceil(spectrum_panel_count / 2))), layout='constrained')
    FigureCanvasAgg(fig)
    rows = 2 + int(np.ceil(spectrum_panel_count / 2))
    axes = fig.subplots(rows, 2)
    for ax, image, title in ((axes[0, 0], white, 'White light'),
                             (axes[1, 0], line_image, 'Continuum-subtracted emission lines')):
        good = image[np.isfinite(image)]
        vmax = max(float(np.percentile(abs(good), 95)), 1e-12) if good.size else 1.
        im = ax.imshow(image, origin='lower', cmap='gray_r', vmin=0, vmax=vmax)
        fig.colorbar(im, ax=ax, label='SCI units')
        ax.set_title(title)
    ax = axes[0, 1]
    im = ax.imshow(np.where(eligible, distance, np.nan), origin='lower', cmap='viridis')
    fig.colorbar(im, ax=ax, label='Distance from bright emission (arcsec)')
    ax.set_title('Distance ranking of eligible pixels')
    ax = axes[1, 1]
    ax.imshow(np.where(footprint, .85, np.nan), origin='lower', cmap='gray', vmin=0, vmax=1)
    ax.contour(supported.astype(float), levels=[.5], colors=['tomato'], linewidths=.8)
    ax.set_title('Candidate regions; red: bright-emission reference')
    colors = ['tab:purple', 'tab:green', 'tab:orange', 'tab:blue', 'tab:pink', 'tab:cyan']
    ny, nx = footprint.shape
    for ax in axes[:2].flat:
        ax.contour(np.arange(-1, nx + 1), np.arange(-1, ny + 1),
                   np.pad(footprint.astype(float), 1), levels=[.5], colors=['royalblue'], linewidths=.8)
        ax.set(xlabel='L3 x (spaxel)', ylabel='L3 y (spaxel)')
        for i, region in enumerate(regions):
            color = colors[i % len(colors)]
            ax.contour(region['mask'].astype(float), levels=[.5], colors=[color], linewidths=1.1)
            yy, xx = np.mean(np.argwhere(region['mask']), axis=0)
            ax.text(xx, yy, str(i + 1), color=color, fontsize=10, fontweight='bold',
                    bbox=dict(facecolor='white', alpha=.8, edgecolor='none', pad=1))
    spectrum_entries = list(zip(regions, results)) + [(None, pooled_result)]
    # Include the central 95% of every curve on a common scale, so isolated
    # outliers do not obscure differences between candidate backgrounds.
    bounds = []
    for _, result in spectrum_entries:
        for key in ('median', 'brightness'):
            values = np.asarray(result[key])
            finite = values[np.isfinite(values)]
            if finite.size:
                bounds.append(np.percentile(finite, [2.5, 97.5]))
    if bounds:
        lower = min(bound[0] for bound in bounds)
        upper = max(bound[1] for bound in bounds)
        y_padding = .05 * (upper - lower if upper > lower else max(abs(lower), 1.))
        spectrum_ylim = (lower - y_padding, upper + y_padding)
    else:
        spectrum_ylim = (0., 1.)
    for i, (region, result) in enumerate(spectrum_entries):
        ax = axes[2:].flat[i]
        color = colors[i % len(colors)] if region is not None else 'grey'
        ax.step(result['wavelength'], result['median'], where='mid', color=color, lw=.65, label='Unsmoothed')
        ax.step(result['wavelength'], result['brightness'], where='mid', color='black', lw=1.2, label='Smoothed')
        for wavelength in marker_wavelengths:
            if result['wavelength'][0] <= wavelength <= result['wavelength'][-1]:
                ax.axvline(wavelength, color='grey', linewidth=.7, linestyle=':', zorder=0)
        title = (f'{i + 1}: {region["name"]}; {region["pixels"]} pixels\n'
                 f'Distance from arc: {region["min_distance_arcsec"]:.2f} -- {region["max_distance_arcsec"]:.2f} arcsec'
                 if region is not None else
                 f'All {len(regions)} candidates pooled: {int(pooled_mask.sum())} spatial pixels\n'
                 'Background estimated from unmasked pixels')
        ax.set(title=title,
               xlabel='Wavelength (μm)', ylabel='MJy/sr', ylim=spectrum_ylim)
        ax.legend(fontsize=8)
    ax = axes[2:].flat[spectrum_count]
    for i, (region, result) in enumerate(spectrum_entries):
        color = colors[i % len(colors)] if region is not None else 'grey'
        curve_label = f'{i + 1}: {region["name"]}' if region is not None else 'All candidates pooled'
        ax.step(result['wavelength'], result['brightness'], where='mid',
                color=color, lw=1.2, label=curve_label)
    ax.set(title='Smoothed background comparison', xlabel='Wavelength (μm)',
           ylabel='MJy/sr', ylim=spectrum_ylim)
    ax.legend(fontsize=9)
    for i in range(spectrum_panel_count, len(axes[2:].flat)):
        axes[2:].flat[i].set_visible(False)
    fig.suptitle(f'{config}: peripheral IFU: background estimated from unmasked pixels\n'
                 f'{pixels} pixels per patch; threshold {threshold:g}; padding {padding}; '
                 f'≥{coverage_fraction:.0%} spectral coverage\nDistance ranking does not establish source-free sky', fontsize=11)
    diagnostic = out / f'{config}_distant_candidates.png'
    fig.savefig(diagnostic, dpi=150)
    return diagnostic


def replot_candidates(directory):
    """Redraw a saved candidate page; never select regions or measure spectra."""
    directory = Path(directory)
    cache = directory / 'diagnostic_images.npz'
    if not cache.is_file():
        raise FileNotFoundError(f'Missing saved diagnostic images: {cache}; run --redo-all once to save plot inputs')
    report = json.loads((directory / 'selection.json').read_text())
    from .compare_backgrounds import read_spectrum

    def spectrum(path):
        path = Path(path)
        wave, smooth, _ = read_spectrum(path)
        raw_wave, raw, _ = read_spectrum(path.with_name(path.name.replace('_smoothed_bkg.csv', '_median_bkg.csv')))
        if not np.array_equal(wave, raw_wave):
            raise ValueError(f'Raw/smoothed wavelength grids differ: {path}')
        return dict(wavelength=wave, median=raw, brightness=smooth)

    regions = [dict(entry, mask=np.load(entry['mask_path'], allow_pickle=False))
               for entry in report['candidates']]
    results = [spectrum(entry['spectrum_path']) for entry in report['candidates']]
    pooled_result = spectrum(report['combined']['spectrum_path'])
    with np.load(cache, allow_pickle=False) as images:
        return plot_candidates(directory, report, regions, results, pooled_result,
                               **{key: images[key] for key in images.files})


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', nargs='+', type=Path)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--pixels', type=int, default=50)
    parser.add_argument('--per-pointing', type=int, default=2)
    parser.add_argument('--threshold', type=float, default=4.)
    parser.add_argument('--padding', type=int, default=2)
    parser.add_argument('--coverage-fraction', type=float, default=.8)
    parser.add_argument('--min-distance', type=float, default=0., help='Minimum source separation in arcsec')
    parser.add_argument('--line-markers', type=float, nargs='+',
                        help='Observed line wavelengths in microns; default: automatically selected line centers')
    args = parser.parse_args(argv)
    for cube in discover_cubes(args.inputs):
        report, diagnostic = analyze_cube(cube, args.output_dir / cube.stem if args.output_dir else None,
            pixels=args.pixels, per_pointing=args.per_pointing, threshold=args.threshold,
            padding=args.padding, coverage_fraction=args.coverage_fraction, line_markers=args.line_markers,
            min_distance_arcsec=args.min_distance)
        print(diagnostic)
        for candidate in report['candidates']:
            print(candidate['name'], candidate['min_distance_arcsec'], candidate['max_distance_arcsec'])


if __name__ == '__main__':
    main()
