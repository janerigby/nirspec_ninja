"""Measure provisional sky spectra from source-masked science IFU cubes.

Inspect the saved mask diagnostic before using a spectrum. Extended emission
or PSF wings can occupy apparently blank pixels; automatic masking cannot
establish that a field contains uncontaminated sky.
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import binary_dilation, median_filter
from scipy.signal import find_peaks, peak_widths
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import ListedColormap

from .ifu_background import _median, spatial_median, extract_background, discover_cubes
from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments


def emission_line_image(residual):
    """Find up to two strongest positive lines and subtract local continua.

    Detect peaks in the spatial 95th-percentile residual spectrum after a 31-channel
    running median continuum. Require prominence >5 times the robust adjacent
    difference noise. Rank by prominence times FWHM, excluding overlapping
    windows. Integrate +/-1.5 FWHM about each peak (at least +/-2 channels),
    with per-spaxel median continua from adjacent sidebands of equal width.
    Return a mean excess-brightness image; no lines yields an all-NaN image.
    """
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        spectrum = np.nanpercentile(residual, 95, axis=(1, 2))
    good = np.isfinite(spectrum)
    line_image = np.full(residual.shape[1:], np.nan)
    details = dict(spectrum=spectrum, continuum=np.full(len(residual), np.nan),
                   peaks=[], windows=[], images=[], image=line_image)
    if good.sum() < 15:
        return details
    filled = np.interp(np.arange(len(spectrum)), np.flatnonzero(good), spectrum[good])
    continuum = median_filter(filled, size=31, mode='nearest')
    excess = filled - continuum
    differences = np.diff(excess)[good[:-1] & good[1:]]
    if len(differences) < 2:
        return details
    noise = 1.4826 * np.median(np.abs(differences - np.median(differences))) / np.sqrt(2)
    floor = np.finfo(float).eps * max(1., float(np.max(np.abs(filled))))
    peaks, properties = find_peaks(excess, height=5 * max(noise, floor),
                                   prominence=5 * max(noise, floor), distance=5)
    widths = peak_widths(excess, peaks, rel_height=.5)[0]
    selected, windows, images = [], [], []
    for index in np.argsort(properties['prominences'] * widths)[::-1]:
        peak = int(peaks[index])
        radius = max(2, int(np.ceil(1.5 * widths[index])))
        lo, hi = peak - radius, peak + radius + 1
        width = hi - lo
        left, right = lo - width, hi + width
        # Do not bridge spectral gaps, overlap selected lines, or use edges.
        if left < 0 or right > len(residual) or not good[left:right].all():
            continue
        if any(lo < other_hi and hi > other_lo for other_lo, other_hi in windows):
            continue
        sidebands = np.concatenate((residual[left:lo], residual[hi:right]), axis=0)
        local_continuum = _median(sidebands, 0)
        line = residual[lo:hi] - local_continuum
        n = np.isfinite(line).sum(axis=0)
        image = np.divide(np.nansum(line, axis=0), n,
                          out=np.full(line.shape[1:], np.nan), where=n > 0)
        selected.append(peak)
        windows.append((lo, hi))
        images.append(image)
        if len(selected) == 2:
            break
    if images:
        # Equal weight per line, retaining pixels with coverage in either line.
        stack = np.array(images)
        n = np.isfinite(stack).sum(axis=0)
        line_image = np.divide(np.nansum(stack, axis=0), n,
                               out=np.full(stack.shape[1:], np.nan), where=n > 0)
    details.update(continuum=continuum, peaks=selected, windows=windows,
                   images=images, image=line_image)
    return details


def source_mask(data, dq, weight=None, *, threshold=4., bands=16, padding=2, return_details=False):
    """Return a wavelength-independent exclusion mask and detection maps.

    Remove each plane's spatial median before collapsing, avoiding false
    sources from differing spectral coverage. Detect positive outliers in the
    full residual image, each of `bands` wavelength-index chunks, and the
    continuum-subtracted images of the two strongest detected lines. Each
    image is normalized by its spatial 1.4826 MAD (a contrast statistic, not
    a calibrated detection significance). Union detections and pad in all
    eight directions. No minimum island size removes compact sources.
    """
    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError('threshold must be positive and finite')
    if not isinstance(bands, (int, np.integer)) or bands < 1:
        raise ValueError('bands must be a positive integer')
    if not isinstance(padding, (int, np.integer)) or padding < 0:
        raise ValueError('padding must be a nonnegative integer')
    median, _, _, masked = spatial_median(data, dq, weight)
    residual = masked - median[:, None, None]
    white = _median(residual, 0)
    lines = emission_line_image(residual)
    score = np.full(white.shape, np.nan)
    chunks = [residual] + list(np.array_split(residual, min(bands, len(residual))))
    images = [_median(chunk, 0) for chunk in chunks]
    images += [lines['image']] + lines['images']
    for image in images:
        good = np.isfinite(image)
        if not good.any():
            continue
        center = np.median(image[good])
        scatter = 1.4826 * np.median(np.abs(image[good] - center))
        # Deterministic/noiseless images still flag nonzero positive contrast.
        floor = np.finfo(float).eps * max(1., float(np.max(np.abs(image[good]))))
        contrast = (image - center) / max(scatter, floor)
        score = np.fmax(score, contrast)
    excluded = np.isfinite(score) & (score > threshold)
    if padding:
        excluded = binary_dilation(excluded, structure=np.ones((3, 3), bool), iterations=padding)
    result = (excluded, white, score, np.isfinite(masked).sum(axis=0))
    return (*result, lines) if return_details else result


def extract_source_free_background(cube_path, output_dir=None, *, threshold=4.,
                                   bands=16, padding=2, spatial_mask=None,
                                   min_sky_fraction=.2, **smoothing):
    """Extract using a reviewed/tunable automatic mask plus optional sky inclusion.

    min_sky_fraction guards against heavily masked planes; extraction fails
    rather than silently measuring a handful of remaining spaxels.
    The boolean spatial_mask is True for allowed sky, as in dedicated IFU.
    """
    if not 0 < min_sky_fraction <= 1:
        raise ValueError('min_sky_fraction must be in (0, 1]')
    cube_path = Path(cube_path).expanduser().resolve()
    if 'BGSUB' in cube_path.name.upper():
        raise ValueError('Use an unsubtracted science cube')
    with fits.open(cube_path) as hdus:
        data = hdus['SCI'].data
        dq = hdus['DQ'].data
        weight = hdus['WMAP'].data if 'WMAP' in hdus else None
        covered = np.isfinite(data)
        if weight is not None:
            covered &= np.isfinite(weight) & (weight > 0)
        ifu_footprint = np.any(covered, axis=0)
        excluded, white, score, coverage, lines = source_mask(
            data, dq, weight, threshold=threshold, bands=bands, padding=padding, return_details=True)
        inclusion = ~excluded
        if spatial_mask is not None:
            spatial_mask = np.asarray(spatial_mask)
            if spatial_mask.dtype != bool or spatial_mask.shape != inclusion.shape:
                raise ValueError('Spatial inclusion mask must be boolean with shape (y, x)')
            inclusion &= spatial_mask
        _, _, total, _ = spatial_median(data, dq, weight)
        _, _, counts, _ = spatial_median(data, dq, weight, inclusion)
        bad = (total > 0) & (counts < np.maximum(3, min_sky_fraction * total))
        # Fail visibly instead of interpolating a spectrum whose mask lacks sky.
        if bad.any():
            raise ValueError(f'Insufficient sky in {bad.sum()} wavelength planes; '
                             'review mask settings or use another background method')
    out = Path(output_dir) if output_dir else cube_path.parent / (cube_path.stem + '_source_free_background')
    result = extract_background(cube_path, out, spatial_mask=inclusion,
                                background_source='source_free_IFU', **smoothing)
    spectrum = Path(result['spectrum_path'])
    stem = str(spectrum).removesuffix('_smoothed_bkg.csv')
    np.save(stem + '_source_mask.npy', excluded)
    np.save(stem + '_emission_line_image.npy', lines['image'])
    metadata = json.loads(spectrum.with_suffix('.json').read_text())
    metadata['source_masking'] = dict(threshold=threshold, bands=bands, padding_pixels=padding,
        min_sky_fraction=min_sky_fraction, source_mask=stem + '_source_mask.npy',
        method='positive spatial MAD contrast in white-light, band and continuum-subtracted line images',
        line_peak_wavelengths_um=[float(result['wavelength'][i]) for i in lines['peaks']],
        line_windows_indices=lines['windows'], line_detection_prominence_noise=5,
        line_continuum_window_channels=31, line_detection_spatial_percentile=95,
        review_required=True)
    spectrum.with_suffix('.json').write_text(json.dumps(metadata, indent=2) + '\n')
    fig = Figure(figsize=(13, 14), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(3, 2)
    finite = white[np.isfinite(white)]
    limit = max(float(np.percentile(np.abs(finite), 95)), 1e-12)
    im = axes[0, 0].imshow(white, origin='lower', cmap='gray_r', vmin=0, vmax=limit)
    axes[0, 0].set_title('Median residual before source masking')
    if np.any(~inclusion & (coverage > 0)):
        axes[0, 0].contour((~inclusion & (coverage > 0)).astype(float),
                          levels=[.5], colors=['darkorange'], linewidths=.6)
    fig.colorbar(im, ax=axes[0, 0], label='SCI units')
    selection = np.full(inclusion.shape, np.nan)
    selection[coverage > 0] = 1
    selection[(coverage > 0) & ~inclusion] = 0
    axes[0, 1].imshow(selection, origin='lower', vmin=0, vmax=1,
                      cmap=ListedColormap(['tomato', 'lightsteelblue']))
    footprint = coverage > 0
    n_sky = int(np.count_nonzero(footprint & inclusion))
    n_source = int(np.count_nonzero(footprint & excluded))
    n_other = int(np.count_nonzero(footprint & ~inclusion & ~excluded))
    mask_title = f'Sky: {n_sky:,} pixels; source mask: {n_source:,} pixels'
    if n_other:
        mask_title += f'; other excluded: {n_other:,}'
    axes[0, 1].set_title(mask_title + '\nExcluded: red; sky: blue; no interior coverage: white')
    retained = (counts[total > 0] / total[total > 0])
    axes[0, 1].set_xlabel(f'x (spaxel); sky retained per plane: '
                          f'{100 * retained.min():.0f}–{100 * retained.max():.0f}%')
    im = axes[1, 0].imshow(score, origin='lower', vmin=0, vmax=threshold, cmap='gray_r')
    fig.colorbar(im, ax=axes[1, 0], label='Maximum spatial MAD contrast')
    axes[1, 0].set_title(f'Source contrast > {threshold:g} × (1.4826 MAD); padding {padding} pixels\n'
                         f'White light + {len(lines["peaks"])} lines + {min(bands, len(data))} bands')
    for ax in axes.flat[:3]:
        ax.set_ylabel('y (spaxel)')
        if ax is not axes[0, 1]:
            ax.set_xlabel('x (spaxel)')
    ax = axes[1, 1]
    ax.plot(result['wavelength'], result['median'], color='grey', lw=.7, label='Unsmoothed')
    ax.plot(result['wavelength'], result['brightness'], color='black', label='Smoothed')
    ax.set(xlabel='Wavelength (μm)', ylabel='MJy/sr', title='Background estimated from unmasked pixels')
    ax.legend()
    line_ax, detection_ax = axes[2]
    line_finite = lines['image'][np.isfinite(lines['image'])]
    line_limit = max(float(np.percentile(np.abs(line_finite), 95)), 1e-12) if line_finite.size else 1.
    im = line_ax.imshow(lines['image'], origin='lower', cmap='gray_r',
                        vmin=0, vmax=line_limit)
    fig.colorbar(im, ax=line_ax, label='Mean line excess (SCI units)')
    if n_source:
        line_ax.contour((excluded & footprint).astype(float), levels=[.5],
                        colors=['darkorange'], linewidths=.6)
    wavelengths = ', '.join(f"{result['wavelength'][i]:.4f}" for i in lines['peaks'])
    line_ax.set(title='Continuum-subtracted emission-line image\n' +
                (f'{wavelengths} μm' if wavelengths else 'No significant lines detected'),
                xlabel='x (spaxel)', ylabel='y (spaxel)')
    wave = result['wavelength']
    detection_ax.plot(wave, lines['spectrum'] - lines['continuum'], color='black', lw=.7)
    for peak, (lo, hi) in zip(lines['peaks'], lines['windows']):
        detection_ax.axvspan(wave[lo], wave[hi - 1], color='darkorange', alpha=.3)
        detection_ax.axvline(wave[peak], color='darkorange', lw=.7)
    detection_ax.set(title='Automatic line selection (orange windows)',
                     xlabel='Wavelength (μm)', ylabel='Spatial 95th-percentile excess (SCI units)')
    # Trace the actual coverage boundary, including outside the eroded sky
    # selection. Padding closes contours even when coverage touches an edge.
    ny, nx = ifu_footprint.shape
    for spatial_ax in (axes[0, 0], axes[0, 1], axes[1, 0], axes[2, 0]):
        spatial_ax.contour(np.arange(-1, nx + 1), np.arange(-1, ny + 1),
                           np.pad(ifu_footprint.astype(float), 1), levels=[.5],
                           colors=['royalblue'], linewidths=.9)
    fig.suptitle(cube_path.name + '\nBlue: IFU coverage; orange: source-mask boundary', fontsize=10)
    diagnostic = stem + '_source_mask_diagnostics.png'
    fig.savefig(diagnostic, dpi=160)
    result.update(emission_lines=lines, source_mask=excluded, spatial_mask=inclusion, diagnostic_path=diagnostic)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', nargs='+', type=Path)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--threshold', type=float, default=4.)
    parser.add_argument('--bands', type=int, default=16)
    parser.add_argument('--padding', type=int, default=2)
    parser.add_argument('--min-sky-fraction', type=float, default=.2)
    parser.add_argument('--spatial-mask', type=Path, help='Boolean .npy sky inclusion mask')
    add_smoothing_arguments(parser)
    args = parser.parse_args(argv)
    mask = np.load(args.spatial_mask, allow_pickle=False) if args.spatial_mask else None
    for cube in discover_cubes(args.inputs):
        result = extract_source_free_background(cube,
            args.output_dir / cube.stem if args.output_dir else None,
            threshold=args.threshold, bands=args.bands, padding=args.padding,
            min_sky_fraction=args.min_sky_fraction, spatial_mask=mask,
            prism_smoothing_fraction=args.prism_smoothing,
            high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
        print(result['diagnostic_path'])


if __name__ == '__main__':
    main()
