"""Measure a dedicated IFU sky cube with spatial medians and FS smoothing.

Run with ``python -m nirspec_ninja.subtract_background.ifu_background POINTING_DIR``
to measure existing L3 cubes, or supply individual cube paths.
The whole valid field is used unless a boolean spatial inclusion mask is supplied.
This measures surface brightness, not an aperture-integrated flux.
"""
from pathlib import Path
import argparse
import hashlib
import json
import warnings

import numpy as np
from scipy.ndimage import binary_erosion, binary_fill_holes
from astropy import units as u
from astropy.io import fits
from jwst import datamodels
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from .fs_background import cube_wavelengths
from nirspec_ninja.diagnostics.fs_gradients import (
    add_smoothing_arguments, background_smoothing_for_grating,
    smooth_background_spline,
)


def _median(values, axis):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmedian(values, axis=axis)


def _interior_validity(data, dq, weight=None):
    """Build the inclusion-independent per-plane interior coverage mask.

    Erode each wavelength plane's coverage footprint by two 8-connected pixel
    layers, then reject nonfinite SCI, DO_NOT_USE, NON_SCIENCE and missing coverage.
    Enclosed holes do not define an outer edge; their invalid pixels remain masked.
    Other DQ bits are retained.
    """
    data = np.asarray(data, dtype=float)
    if data.ndim != 3 or np.shape(dq) != data.shape:
        raise ValueError('SCI and DQ must be matching (wavelength, y, x) arrays')
    flags = datamodels.dqflags.pixel
    valid = np.isfinite(data) & ((dq & (flags['DO_NOT_USE'] | flags['NON_SCIENCE'])) == 0)
    if weight is not None:
        if np.shape(weight) != data.shape:
            raise ValueError('WMAP must match SCI shape')
        valid &= np.isfinite(weight) & (weight > 0)
    # Follow the rotated coverage boundary, not the rectangular mosaic edges.
    # Fill enclosed defects only for defining the outside boundary; valid still
    # excludes those defects. User source masks must not redefine the IFU edge.
    for plane in valid:
        interior = binary_erosion(binary_fill_holes(plane), structure=np.ones((3, 3), bool),
                                  iterations=2, border_value=0)
        plane &= interior
    return valid


def spatial_median(data, dq, weight=None, spatial_mask=None, *, _valid=None):
    """Return median, 1.4826 MAD, counts and the interior-masked cube.

    Coverage is eroded by two 8-connected layers per wavelength plane, filling
    enclosed holes only to define the outer boundary. Invalid SCI, DO_NOT_USE,
    NON_SCIENCE and missing coverage are excluded; other DQ bits are retained.
    Spatial scatter is not a standard error on the median.

    The private _valid argument reuses coverage within one cube's extractions;
    spatial selections are applied to a new mask, never to the shared mask.
    """
    data = np.asarray(data, dtype=float)
    valid = _interior_validity(data, dq, weight) if _valid is None else _valid
    if spatial_mask is not None:
        mask = np.asarray(spatial_mask)
        if mask.dtype != bool or mask.shape != data.shape[1:]:
            raise ValueError('Spatial inclusion mask must be boolean with shape (y, x)')
        valid = valid & mask[None, :, :]
    masked = np.where(valid, data, np.nan)
    # Peripheral patches contain very few of the cube's spatial pixels. Outside
    # the inclusion mask every value is NaN, so omit those columns from the
    # reductions while retaining the full masked cube for spatial diagnostics.
    samples = masked.reshape(len(data), -1) if spatial_mask is None else masked[:, mask]
    median = _median(samples, 1)
    scatter = 1.4826 * _median(np.abs(samples - median[:, None]), 1)
    return median, scatter, valid.sum(axis=(1, 2)), masked


def _prepare_extraction(cube_path):
    """Load immutable inputs once for a single cube's candidate extractions."""
    cube_path = Path(cube_path).expanduser().resolve()
    from nirspec_ninja.pipeline.epoch_cubes import require_single_epoch
    require_single_epoch(cube_path)
    wave = cube_wavelengths(cube_path)
    with fits.open(cube_path) as hdus:
        header = hdus[0].header
        scale = u.Unit(hdus['SCI'].header['BUNIT']).to(u.MJy / u.sr)
        data = hdus['SCI'].data * scale
        valid = _interior_validity(data, hdus['DQ'].data,
                                  hdus['WMAP'].data if 'WMAP' in hdus else None)
        grating, filt = header['GRATING'].strip(), header['FILTER'].strip()
        date_obs = header.get('DATE-OBS')
    with cube_path.open('rb') as handle:
        digest = hashlib.file_digest(handle, 'sha256').hexdigest()
    return dict(cube_path=cube_path, wave=wave, data=data, valid=valid,
                grating=grating, filt=filt, date_obs=date_obs, digest=digest)


def extract_background(cube_path, output_dir=None, *, spatial_mask=None,
                       background_source='dedicated_IFU',
                       prism_smoothing_fraction=.02, high_smoothing_fraction=.4,
                       medium_smoothing_fraction=.2, _prepared=None):
    """Save raw/smoothed 1D spectra, spatial diagnostics and input provenance.

    CSV spectrum columns match the existing FS diagnostic spectra. A separate
    statistics CSV records coverage and scatter; no independent-pixel error is
    inferred from a resampled cube. Inputs are never modified.
    """
    cube_path = Path(cube_path).expanduser().resolve()
    prepared = _prepare_extraction(cube_path) if _prepared is None else _prepared
    if prepared['cube_path'] != cube_path:
        raise ValueError('Prepared extraction belongs to a different cube')
    wave = prepared['wave']
    grating, filt, date_obs = prepared['grating'], prepared['filt'], prepared['date_obs']
    digest = prepared['digest']
    median, scatter, counts, masked = spatial_median(
        prepared['data'], None, spatial_mask=spatial_mask, _valid=prepared['valid'])
    if len(wave) != len(median):
        raise ValueError('Wavelength axis does not match SCI')
    if np.isfinite(median).sum() < 2:
        raise ValueError('At least two wavelength planes with valid sky are required')
    scale_um = background_smoothing_for_grating(
        grating, wave, median, prism_smoothing_fraction=prism_smoothing_fraction,
        high_smoothing_fraction=high_smoothing_fraction,
        medium_smoothing_fraction=medium_smoothing_fraction)
    smooth, interpolated = smooth_background_spline(wave, median, scale_um)
    from .paths import dedicated_output
    out = Path(output_dir).expanduser() if output_dir else dedicated_output(cube_path)
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f'{grating}_{filt}'
    np.savetxt(str(stem) + '_median_bkg.csv', np.column_stack((wave, median)),
               delimiter=',', header='wavelength_um,median_bkg_MJy_sr', comments='')
    spectrum = Path(str(stem) + '_smoothed_bkg.csv')
    np.savetxt(spectrum, np.column_stack((wave, smooth, interpolated.astype(int))),
               delimiter=',', header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
    np.savetxt(str(stem) + '_spatial_stats.csv', np.column_stack((wave, scatter, counts)),
               delimiter=',', header='wavelength_um,spatial_scatter_MJy_sr,n_spaxels', comments='',
               fmt=['%.18e', '%.18e', '%d'])
    if spatial_mask is not None:
        np.save(str(stem) + '_spatial_mask.npy', spatial_mask)
    spectrum.with_suffix('.json').write_text(json.dumps(dict(
        source=background_source, input_cube=str(cube_path), sha256=digest,
        grating=grating, filter=filt, date_obs=date_obs, units='MJy/sr',
        wavelength_units='micron', spatial_estimator='median of valid spaxels per wavelength',
        spatial_mask='valid interior field' if spatial_mask is None else str(stem) + '_spatial_mask.npy',
        perimeter_excluded_pixels=2,
        perimeter_method='per-plane coverage footprint; holes filled for boundary only; two 8-connected erosion layers',
        smoothing='robust cubic spline', smoothing_um=scale_um,
        prism_smoothing_fraction=prism_smoothing_fraction,
        high_smoothing_fraction=high_smoothing_fraction,
        medium_smoothing_fraction=medium_smoothing_fraction,
        interpolated_bins=int(interpolated.sum()),
        uncertainty='not estimated; spatial scatter is not uncertainty on the median; cube correlations excluded',
    ), indent=2) + '\n')
    _plot(masked, wave, median, smooth, scale_um, cube_path.name,
          Path(str(stem) + '_diagnostics.png'))
    return dict(wavelength=wave, brightness=smooth, median=median,
                spatial_scatter=scatter, n_spaxels=counts, interpolated=interpolated,
                uncertainty=np.full(wave.shape, np.nan),
                used=[dict(source=background_source, path=str(cube_path), sha256=digest)],
                spectrum_path=str(spectrum))


def _plot(masked, wave, median, smooth, scale_um, title, destination):
    fig = Figure(figsize=(12, 9), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 2)
    # Subtract the common spectrum before collapsing wavelength so changing
    # spectral coverage cannot masquerade as a spatial brightness gradient.
    # Omit empty rows/columns during reductions for small peripheral patches.
    # Restore the original image/profile extent so the diagnostic is unchanged.
    occupied = np.isfinite(masked).any(axis=0)
    yy, xx = np.nonzero(occupied)
    yslice = slice(yy.min(), yy.max() + 1)
    xslice = slice(xx.min(), xx.max() + 1)
    residual = masked[:, yslice, xslice] - median[:, None, None]
    spatial = np.full(masked.shape[1:], np.nan)
    spatial[yslice, xslice] = _median(residual, 0)
    finite = spatial[np.isfinite(spatial)]
    limit = max(float(np.percentile(np.abs(finite), 98)), 1e-12)
    im = axes[0, 0].imshow(spatial, origin='lower', cmap='RdBu_r', vmin=-limit, vmax=limit)
    axes[0, 0].set(xlabel='x (spaxel)', ylabel='y (spaxel)', title='Median spatial residual')
    fig.colorbar(im, ax=axes[0, 0], label='MJy/sr')
    for ax, axis, label in [(axes[0, 1], 1, 'x'), (axes[1, 0], 2, 'y')]:
        # First median over the other spatial dimension, then wavelength.
        profile = np.full(masked.shape[3 - axis], np.nan)
        profile[xslice if axis == 1 else yslice] = _median(_median(residual, axis), 0)
        ax.plot(np.arange(len(profile)), profile, color='black')
        ax.axhline(0, color='grey', linewidth=.7)
        ax.set(xlabel=f'{label} (spaxel)', ylabel='Residual (MJy/sr)', title=f'{label} gradient')
    ax = axes[1, 1]
    ax.plot(wave, median, color='grey', linewidth=.7, label='Spatial median')
    ax.plot(wave, smooth, color='black', label=f'Smoothed ({scale_um:.3g} μm)')
    ax.set(xlabel='Wavelength (μm)', ylabel='MJy/sr', title='Background spectrum')
    ax.legend()
    fig.suptitle(title, fontsize=10)
    fig.savefig(destination, dpi=160)


def discover_cubes(inputs):
    """Find existing L3 sky cubes without rebuilding or selecting BGSUB products."""
    cubes = []
    for entry in inputs:
        path = Path(entry).expanduser().resolve()
        if path.is_dir():
            from nirspec_ninja.pipeline.epoch_cubes import measurement_cubes
            found = measurement_cubes(path / 'L3')
            if not found:
                raise FileNotFoundError(f'No unsubtracted *_s3d.fits cubes under {path / "L3"}')
        elif path.is_file() and path.name.endswith('_s3d.fits'):
            if 'BGSUB' in path.name.upper():
                raise ValueError(f'Expected an unsubtracted background cube: {path}')
            found = [path]
        else:
            raise FileNotFoundError(f'Expected a reduced pointing directory or *_s3d.fits cube: {path}')
        cubes.extend(found)
    return list(dict.fromkeys(cubes))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', nargs='+', type=Path,
                        help='Reduced pointing directories (containing L3/) or existing *_s3d.fits cubes')
    parser.add_argument('--output-dir', type=Path,
                        help='Parent directory; each cube gets a separate subdirectory')
    parser.add_argument('--spatial-mask', type=Path, help='Boolean .npy inclusion mask (y, x)')
    add_smoothing_arguments(parser)
    args = parser.parse_args(argv)
    mask = np.load(args.spatial_mask, allow_pickle=False) if args.spatial_mask else None
    for cube in discover_cubes(args.inputs):
        result = extract_background(cube, args.output_dir / cube.stem if args.output_dir else None,
            spatial_mask=mask, prism_smoothing_fraction=args.prism_smoothing,
            high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
        print(result['spectrum_path'])


if __name__ == '__main__':
    main()
