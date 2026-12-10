"""EXPERIMENTAL: Extract the strongest detected continuum trace from rectified FS S2Ds.

Boxcar sums with a local, inverse-variance weighted background. ERR propagation
assumes independent pixels; resampling covariance and slit/aperture losses are
not corrected. Selection uses the existing detector's trials-corrected sigma.

Known issue: S2Ds combined across transverse slit moves can lose real source
pixels to outlier rejection and acquire artificial spectral breaks. Extraction
cannot recover those pixels. See docs/experimental/DISCRETE_SOURCE_EXTRACTION.md.
"""
from pathlib import Path
from decimal import Decimal, ROUND_DOWN
import warnings
import json

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.io import fits

from ._extraction_helpers import get_keywords_from_jwst_header2, get_nirspec_good_fixedslit_names
from .spatial_diagnostics import diagnostic_trace
from nirspec_ninja.subtract_background.fs_background import SlitPixels, spatial_pixel_mask


def smooth_source_background(wavelength, raw_background, grating, scale_um=.5):
    """Smooth continuum, preserving measured PRISM samples at 3.15–3.45 µm.

    Exclude the feature from continuum fitting; cosine blends span 3.10–3.15
    and 3.45–3.50 µm. Missing feature measurements remain missing. Gratings
    retain the existing spline treatment with no protected interval.
    """
    from nirspec_ninja.diagnostics.fs_gradients import smooth_background_spline
    wavelength = np.asarray(wavelength, dtype=float)
    raw = np.asarray(raw_background, dtype=float)
    if str(grating).upper() != 'PRISM':
        return smooth_background_spline(wavelength, raw, scale_um)[0]
    core = (wavelength >= 3.15) & (wavelength <= 3.45)
    continuum_data = raw.copy()
    continuum_data[core] = np.nan
    continuum, _ = smooth_background_spline(wavelength, continuum_data, scale_um)
    taper = np.clip((wavelength - 3.10) / .05, 0, 1) * np.clip((3.50 - wavelength) / .05, 0, 1)
    taper = .5 - .5 * np.cos(np.pi * taper)
    blended = continuum.copy()
    edges = (taper > 0) & ~core
    blended[edges] = continuum[edges] + taper[edges] * (raw[edges] - continuum[edges])
    blended[core] = raw[core]
    return blended


def source_background_rows(rows, excluded, center, sigma_columns):
    """Keep whole background pixels outside the widest 3-sigma source envelope.

    This practical Gaussian wing guard is separate from the S/N aperture;
    empirical PSF wings and non-Gaussian galaxy outskirts remain unmodeled.
    """
    sigma = np.asarray(sigma_columns, dtype=float)
    finite = sigma[np.isfinite(sigma) & (sigma > 0)]
    if not len(finite):
        raise ValueError('No usable width for background guard')
    radius = float(3. * finite.max())
    return (np.abs(np.asarray(rows) - center) - .5 >= radius) & ~excluded, radius


def _display_limits(values, error=None):
    """Central 98% display range, with typical errors and 8% padding.

    Only changes plot limits; rare excursions remain in the plotted data.
    """
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    if not finite.any():
        return None
    lower, upper = np.percentile(values[finite], [1, 99])
    typical_error = 0.
    if error is not None:
        errors = np.broadcast_to(np.asarray(error, dtype=float), values.shape)
        valid = finite & np.isfinite(errors) & (errors >= 0)
        if valid.any():
            typical_error = float(np.median(errors[valid]))
    lower, upper = min(0., lower - typical_error), max(0., upper + typical_error)
    padding = .08 * max(upper - lower, abs(lower), abs(upper), 1.e-12)
    return float(lower - padding), float(upper + padding)


def _gentle_image_norm(values):
    """Native-SCI gentle asinh, with a robust scale instead of outlier-sensitive STD."""
    from matplotlib.colors import AsinhNorm
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    high = 1.e-12
    if values.size:
        median = np.median(values)
        sigma = 1.4826 * np.median(np.abs(values - median))
        high = 2 * max(float(np.percentile(values, 99.5)), float(sigma), high)
    return AsinhNorm(linear_width=high / 3, vmin=-high / 10, vmax=high)


def _save_extraction_plot(outfile, slit, trace, threshold, lo, hi, good,
                          excluded, background_rows, frame, output_unit, clipped):
    """Render the actual extraction masks and spectra without a GUI backend."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    figure = Figure(figsize=(14, 10), layout='constrained')
    FigureCanvasAgg(figure)
    grid = figure.add_gridspec(3, 2, height_ratios=[1., .28, 1.])
    image_ax, profile_ax = figure.add_subplot(grid[0, 0]), figure.add_subplot(grid[0, 1])
    spectrum_ax, background_ax = figure.add_subplot(grid[2, 0]), figure.add_subplot(grid[1:, 1])
    strip_ax = figure.add_subplot(grid[1, 0], sharex=spectrum_ax)
    data = slit.brightness
    rows = np.arange(data.shape[0])
    pixels, _ = spatial_pixel_mask(slit, clip_nan=0)
    # Use the extracted background in native SCI units; ERR whitening changes
    # the apparent morphology when noise varies strongly with wavelength.
    signal = data - frame.background.to_numpy()[None, :]
    valid_strip = good & np.isfinite(signal)
    norm = _gentle_image_norm(signal[valid_strip])
    shown = np.ma.masked_invalid(np.where(pixels, signal, np.nan))
    display = image_ax.imshow(shown, origin='lower', aspect='auto', cmap='gray_r',
                             norm=norm)
    # Inset colorbar keeps both left-column plot areas the same width.
    colorbar = figure.colorbar(display, cax=image_ax.inset_axes([.025, .07, .02, .28]),
                              extend='both', ticks=[norm.vmin, 0, norm.vmax])
    colorbar.set_label(f'Residual ({frame.attrs["native_unit"]})', fontsize=8)
    colorbar.ax.tick_params(labelsize=8)
    image_ax.set(xlabel='Spectral column (native S2D grid)', ylabel='Spatial row',
                 title='2D background-subtracted trace (gentle asinh)')
    artifact_mask = frame.attrs.get('nod_artifact_mask')
    if artifact_mask is not None and artifact_mask.any():
        image_ax.contour(artifact_mask.astype(float), levels=[.5], colors=['hotpink'], linewidths=1.5)

    # Common complete-aperture columns avoid mixing disparate wavelength
    # coverage between rows when assessing the spatial profile.
    complete = np.isfinite(frame.fnu.to_numpy()) & np.isfinite(frame.wave.to_numpy())
    selected = good & complete[None, :]
    n = selected.sum(axis=1)
    spatial = np.full(len(rows), np.nan)
    spatial_error = np.full(len(rows), np.nan)
    np.divide(np.sum(np.where(selected, data, 0.), axis=1), n, out=spatial, where=n > 0)
    np.divide(np.sqrt(np.sum(np.where(selected, slit.error**2, 0.), axis=1)), n,
              out=spatial_error, where=n > 0)
    profile_ax.errorbar(spatial, rows, xerr=spatial_error, fmt='.-', color='black', linewidth=1, markersize=3)
    level = np.nanmean(frame.background.to_numpy()[complete])
    profile_ax.axvline(level, color='green', linestyle=':', label='Mean extracted background')
    profile_ax.set(xlabel=f'Mean SCI ({frame.attrs["native_unit"]})', ylabel='Spatial row',
                   title='Spatial profile over valid extraction columns')

    for ax, vertical in ((image_ax, False), (profile_ax, False)):
        span = ax.axvspan if vertical else ax.axhspan
        line = ax.axvline if vertical else ax.axhline
        geometry = frame.attrs.get('aperture_geometry')
        if ax is image_ax and geometry is not None:
            column = np.arange(len(frame))
            ax.fill_between(column, np.asarray(geometry['lower_rows'], dtype=float),
                            np.asarray(geometry['upper_rows'], dtype=float), color='orange', alpha=.15)
            ax.plot(column, geometry['lower_rows'], color='orange', linewidth=1.5)
            ax.plot(column, geometry['upper_rows'], color='orange', linewidth=1.5)
        else:
            span(lo, hi, color='orange', alpha=.15)
            line(lo, color='orange', linewidth=1.5)
            line(hi, color='orange', linewidth=1.5)
        line(trace['center'], color='red', linestyle='--', linewidth=1.3)
        for row in rows[background_rows]:
            span(row - .5, row + .5, color='limegreen', alpha=.18)
        for row in rows[excluded]:
            span(row - .5, row + .5, color='gray', alpha=.22, hatch='//')
    image_ax.legend(handles=[Line2D([], [], color='red', linestyle='--', label='Fitted center'),
                             Patch(facecolor='orange', alpha=.3, label=f"{100 * frame.attrs['enclosed_flux']:g}% aperture"),
                             Patch(facecolor='limegreen', alpha=.3, label='Background rows'),
                             Patch(facecolor='gray', hatch='//', alpha=.3, label='Excluded rows')]
                    + ([Patch(facecolor='none', edgecolor='hotpink', label='Nod artifact masked')]
                       if artifact_mask is not None and artifact_mask.any() else []),
                    fontsize=8, loc='upper right')
    profile_ax.legend(fontsize=8)
    profile_ax.sharey(image_ax)
    profile_ax.set_ylim(-.5, len(rows) - .5)
    image_ax.set_ylim(-.5, len(rows) - .5)

    wave = frame.wave.to_numpy()
    flux = frame.fnu.to_numpy()
    error = frame.fnu_err.to_numpy()
    factor = 1.e6 if output_unit == 'Jy' else 1.
    label = 'µJy' if output_unit == 'Jy' else output_unit + ' (pixel sum)'
    columns = np.arange(len(wave))
    # The 1D extraction uses native S2D columns with wavelength-labelled ticks.
    # Sharing that actual axis aligns every 2D pixel with its extracted bin,
    # preserving PRISM's nonlinear dispersion without resampling the image.
    strip_ax.imshow(np.ma.masked_where(~valid_strip, signal), origin='lower',
                    aspect='auto', cmap='Greys',
                    norm=norm)
    valid_rows = np.flatnonzero(valid_strip.any(axis=1))
    if len(valid_rows):
        strip_ax.set_ylim(valid_rows[0] - .5, valid_rows[-1] + .5)
    geometry = frame.attrs.get('aperture_geometry')
    if geometry is not None:
        for key in ('lower_rows', 'upper_rows'):
            strip_ax.plot(columns, geometry[key], color='tab:orange', ls='--', lw=.8)
    else:
        for edge in (lo, hi):
            strip_ax.axhline(edge, color='tab:orange', ls='--', lw=.8)
    if artifact_mask is not None and artifact_mask.any():
        strip_ax.contour(artifact_mask.astype(float), levels=[.5], colors=['hotpink'], linewidths=1.5)
    strip_ax.set(ylabel='Row', title='Background-subtracted 2D (gentle asinh)')
    strip_ax.title.set_fontsize(10)
    strip_ax.tick_params(labelbottom=False, labelsize=8)
    strip_ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
    spectrum_ax.plot(columns, flux * factor, color='black', linewidth=.8)
    spectrum_ax.fill_between(columns, (flux - error) * factor, (flux + error) * factor,
                             color='steelblue', alpha=.3, label='±1σ (approx.; independent pixels)')
    spectrum_ax.axhline(0, color='gray', linewidth=.7)
    spectrum_ax.set(xlabel='Wavelength (µm; native column spacing)', ylabel=f'Source ({label})')
    # Place wavelength ticks at their true native column positions. PRISM's
    # nonlinear wavelength dispersion is preserved without resampling SCI.
    finite_wave = np.isfinite(wave)
    mapping_wave = wave[finite_wave]
    mapping_columns = columns[finite_wave]
    order = np.argsort(mapping_wave)
    ticks = MaxNLocator(nbins=6).tick_values(mapping_wave.min(), mapping_wave.max())
    ticks = ticks[(ticks >= mapping_wave.min()) & (ticks <= mapping_wave.max())]
    spectrum_ax.set_xticks(np.interp(ticks, mapping_wave[order], mapping_columns[order]),
                          [f'{value:g}' for value in ticks])
    for ax in (image_ax, spectrum_ax):
        ax.set_xlim(-.5, len(wave) - .5)
    spectrum_ax.legend(fontsize=8)
    background_ax.plot(wave, frame.attrs['raw_background'], color='.3', linewidth=1.1,
                       alpha=1., label='Measured')
    smoothing_label = f"Subtracted ({frame.attrs['smoothing_um']:g} µm continuum)"
    if frame.attrs['protected_prism_feature']:
        smoothing_label += '; raw 3.15–3.45 µm'
    background_ax.plot(wave, frame.background, color='green', linewidth=1.2,
                       label=smoothing_label)
    background_ax.legend(fontsize=8, loc='upper left')
    background_ax.set(xlabel='Wavelength (µm)', ylabel=f'Background ({frame.attrs["native_unit"]})',
                      title='Local background: measured and subtracted')
    for ax, values, errors in (
            (spectrum_ax, flux * factor, error * factor),
            (background_ax, np.asarray([frame.attrs['raw_background'], frame.background]), None)):
        limits = _display_limits(values, errors)
        if limits is not None:
            ax.set_ylim(*limits)
            if np.any(np.isfinite(values) & ((values < limits[0]) | (values > limits[1]))):
                ax.text(.98, .02, 'Outliers outside display range', transform=ax.transAxes,
                        ha='right', va='bottom', fontsize=8, color='.4')
    blocks = trace.get('blocks_above_3sigma')
    block_text = f'; spectral blocks >3σ: {blocks}' if blocks is not None else ''
    nonflat = frame.attrs['non_flat_percent']
    nonflat_text = f'{nonflat:.3f}%' if np.isfinite(nonflat) else 'unavailable'
    target_label = ' — Probably targeted' if frame.attrs.get('probably_targeted') else ''
    quality_label = ('\nWARNING: fallback aperture; background may be sub-optimal; '
                     'observed aperture flux only (see CSV warnings)'
                     if frame.attrs.get('extraction_warnings') else '')
    if any('NOT subtracted' in warning for warning in frame.attrs.get('extraction_warnings', [])):
        quality_label = '\nWARNING: NO BACKGROUND SUBTRACTION; flux includes sky; observed aperture flux only'
    figure.suptitle(f'{outfile.stem}{target_label}\n'
                   f"Corrected detection: {trace['significance']:.3f}σ (threshold >{threshold:g}); "
                   f"center {trace['center']:.3f}, FWHM {trace['fwhm']:.3f} pixels; "
                   f'aperture [{lo:.3f}, {hi:.3f}]\n'
                   f'Clipped: {clipped}; valid bins {complete.sum()}/{len(frame)}; '
                   f'background rows {background_rows.sum()}{block_text}; '
                   f'spatial non-flatness: {nonflat_text}{quality_label}', fontsize=10)
    figure.savefig(outfile, dpi=150)
    figure.clear()


def extract_source_s2d(infile, outdir, threshold=10., clip_nan=5, trace=None, flatness=None,
                       grating_smoothing_um=.5, prism_smoothing_um=.5, enclosed_flux=.84,
                       aperture_mode='fixed', mask_nod_artifacts=True, center_hint=None,
                       background_max_row=None, background_row_indices=None,
                       allow_partial_aperture=False, allow_suboptimal_background=False,
                       quality_warnings=()):
    """Write a source CSV, or return a compact skip/failure report.

    Missing area metadata retains a sum in native SCI units, explicitly labeled
    in the header. Invalid/partial aperture columns remain NaN, not partial flux.
    A supplied trace must be the same slit/S2D diagnostic with the same clip_nan.
    flatness optionally reuses the background extractor's spatial diagnostics.
    PRISM's 0.5 µm default is provisional pending real-background comparison.
    center_hint restricts trace centers to within two rows of a known source.
    background_max_row optionally caps the zero-based inclusive background row
    at both initial and final background fits, to exclude contaminating sources.
    Explicit background_row_indices replace the automatic wing guard, retaining
    the pixel validity/edge mask. Opt-in partial extraction sums only usable source
    pixels; its fnu is observed aperture flux, not a total/slit-loss-corrected flux.
    allow_suboptimal_background permits one-row or near-aperture sky estimates,
    or explicitly unsubtracted flux when no sky exists. It records warnings and
    disables model-extrapolated fluxes. Statistical errors exclude sky systematics.
    """
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError('threshold must be finite and non-negative')
    if background_max_row is not None and (isinstance(background_max_row,bool)
            or not isinstance(background_max_row,(int,np.integer)) or background_max_row<0):
        raise ValueError('background_max_row must be a nonnegative integer or None')
    if background_row_indices is not None:
        if len(background_row_indices)<2 or any(isinstance(v,bool) or not isinstance(v,(int,np.integer)) or v<0 for v in background_row_indices):
            raise ValueError('background_row_indices requires at least two nonnegative integer rows')
        if len(set(background_row_indices))!=len(background_row_indices):raise ValueError('Duplicate background rows')
    if not isinstance(clip_nan, (int, np.integer)) or clip_nan < 0:
        raise ValueError('clip_nan must be a non-negative integer')
    if not np.isfinite(enclosed_flux) or not 0 < enclosed_flux < 1:
        raise ValueError('enclosed_flux must lie strictly between zero and one')
    if aperture_mode not in ('fixed', 'psf'):
        raise ValueError('aperture_mode must be fixed or psf')
    infile = Path(infile)
    report = dict(input=str(infile.resolve()), output=None, status='skipped', reason=None)
    extraction_warnings = list(quality_warnings)
    report['warnings'] = extraction_warnings
    with fits.open(infile, memmap=False) as hdus:
        sciences = [h for h in hdus if h.name == 'SCI']
        if len(sciences) != 1:
            raise ValueError('Expected one SCI slit per S2D file')
        sci = sciences[0]
        version = sci.header.get('EXTVER', 1)
        name = sci.header.get('SLTNAME', '').upper()
        report['slit'] = name
        primary_slit = str(hdus[0].header.get('FXD_SLIT', '')).strip().upper()
        targeting = dict(probably_targeted=bool(primary_slit == name and name),
                         primary_fixed_slit=primary_slit or None, slit=name,
                         science_aperture=hdus[0].header.get('APERNAME'),
                         pps_aperture=hdus[0].header.get('PPS_APER'))
        report.update(probably_targeted=targeting['probably_targeted'], targeting=targeting)
        if name not in get_nirspec_good_fixedslit_names():
            report['reason'] = 'uncalibrated or unsupported slit'
            return report
        data = np.array(sci.data, dtype=float, copy=True)
        error = np.array(hdus['ERR', version].data, dtype=float, copy=True)
        wave = np.array(hdus['WAVELENGTH', version].data, dtype=float, copy=True)
        dq = np.array(hdus['DQ', version].data, copy=True) if ('DQ', version) in hdus else None
        unit = sci.header.get('BUNIT', hdus[0].header.get('BUNIT', 'unknown'))
        area = sci.header.get('PIXAR_SR', hdus[0].header.get('PIXAR_SR'))
        grating = str(hdus[0].header.get('GRATING', '')).upper()
        filt = str(hdus[0].header.get('FILTER', '')).upper()
        if ('WHT', version) in hdus:
            weight = hdus['WHT', version].data
            data[~np.isfinite(weight) | (weight <= 0)] = np.nan
            # Legacy background diagnostics do not apply WHT; fit again using
            # the same validity mask as this source extraction.
            trace = None
        if mask_nod_artifacts:
            from .nod_artifacts import mask_from_hdus
            artifact_mask, artifact_report = mask_from_hdus(hdus, version)
            report['nod_artifacts'] = artifact_report
            if artifact_mask.any():
                data[artifact_mask] = np.nan
                dq = np.zeros(data.shape, dtype=np.uint32) if dq is None else dq.astype(np.uint32)
                dq[artifact_mask] |= 1  # DO_NOT_USE, in memory only.
                trace = None
    if data.ndim != 2 or error.shape != data.shape or wave.shape != data.shape:
        raise ValueError('Incompatible SCI/ERR/WAVELENGTH shapes')
    if dq is not None and dq.shape != data.shape:
        raise ValueError('Incompatible DQ shape')
    slit = SlitPixels(name, data, wave, error, dq)
    if trace is None:
        trace = diagnostic_trace(slit, clip_nan=clip_nan, center_hint=center_hint)
    report['trace'] = trace
    significance = trace.get('significance')
    if trace['status'] != 'ok' or significance is None or not np.isfinite(significance):
        report['reason'] = 'trace unavailable: ' + trace.get('reason', '')
        return report
    if significance <= threshold:
        report['reason'] = 'significance does not exceed threshold'
        return report
    # Background-limited Gaussian boxcar S/N peaks near 84% enclosed flux.
    # This is a theoretical default, not a measured optimum for every source.
    from scipy.special import ndtri
    half_width = trace['fwhm'] / np.sqrt(8 * np.log(2)) * ndtri((1 + enclosed_flux) / 2)
    lo, hi = trace['center'] - half_width, trace['center'] + half_width
    rows = np.arange(data.shape[0])
    if background_row_indices is not None and max(background_row_indices)>=len(rows):raise ValueError('Background row outside image')
    aperture = np.maximum(0., np.minimum(rows + .5, hi) - np.maximum(rows - .5, lo))
    good, excluded = spatial_pixel_mask(slit, clip_nan)
    good &= ~excluded[:, None]
    source_rows = aperture > 0
    background_rows, initial_guard_radius = source_background_rows(
        rows, excluded, trace['center'], trace['fwhm'] / np.sqrt(8 * np.log(2)))
    if background_row_indices is not None:background_rows=np.isin(rows,background_row_indices)&~excluded
    if background_max_row is not None:background_rows &= rows<=background_max_row
    clipped = bool(lo < -.5 or hi > len(rows) - .5 or np.any(excluded & source_rows))
    report['aperture_clipped'] = clipped
    minimum_background_pixels = 2
    no_background = False
    if allow_suboptimal_background:
        minimum_background_pixels = 1
        if np.count_nonzero(background_rows) < 2:
            if not background_rows.any():
                # Prefer pixels outside the aperture, but flag that source wings
                # can contaminate them. Do not override explicit sky constraints.
                candidates = ~excluded & ~source_rows
                if background_row_indices is not None:
                    candidates &= np.isin(rows, background_row_indices)
                if background_max_row is not None:
                    candidates &= rows <= background_max_row
                indices = np.flatnonzero(candidates)
                if indices.size:
                    farthest = indices[np.argsort(np.abs(indices - trace['center']))[-2:]]
                    background_rows[farthest] = True
                    extraction_warnings.append('Background uses rows closer than the 3-sigma wing guard; source light may be oversubtracted')
            if np.count_nonzero(background_rows) == 1:
                extraction_warnings.append('Background estimated from only one spatial row; subtraction may be sub-optimal')
            if not background_rows.any():
                no_background = True
                minimum_background_pixels = 0
                extraction_warnings.append('No usable local background rows: background NOT subtracted; source flux includes sky')
        extraction_warnings.append('Observed usable-aperture flux only; no total-flux extrapolation; errors exclude background systematic uncertainty')
    if not source_rows.any() or np.count_nonzero(background_rows) < minimum_background_pixels:
        report['reason'] = 'insufficient source or background rows'
        return report
    bg_good = good & background_rows[:, None]
    bg_count = bg_good.sum(axis=0)
    ivar = np.zeros_like(error)
    np.divide(1., error**2, out=ivar, where=bg_good)
    weight_sum = ivar.sum(axis=0)
    background = np.full(data.shape[1], np.nan)
    np.divide(np.sum(np.where(bg_good, data, 0.) * ivar, axis=0), weight_sum,
              out=background, where=(bg_count >= minimum_background_pixels) & (weight_sum > 0))
    if no_background:
        background[:] = 0.
        weight_sum[:] = np.inf
    source_good = good & source_rows[:, None]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        wavelength = np.nanmedian(np.where(source_good, wave, np.nan), axis=0)
    raw_background = background.copy()
    smoothing_um = prism_smoothing_um if grating == 'PRISM' else grating_smoothing_um
    background = smooth_source_background(wavelength, raw_background, grating, smoothing_um)
    geometry = None
    aperture_center = trace['center']
    sigma_columns = np.full(data.shape[1], trace['fwhm'] / np.sqrt(8 * np.log(2)))
    if aperture_mode == 'psf':
        from .source_morphology import measure_source_extent
        from .psf import convolved_fwhm_arcsec
        extent = measure_source_extent(data, error, wavelength, good, background,
                                       trace['center'], grating, filt)
        if extent.get('status') == 'ok' and extent.get('intrinsic_fwhm_arcsec') == 1.:
            extent = measure_source_extent(data, error, wavelength, good, background,
                                           trace['center'], grating, filt,
                                           max_intrinsic_fwhm_arcsec=min(2., .05 * data.shape[0]))
        if extent['status'] != 'ok' or extent['fit_hits_boundary']:
            report['reason'] = 'PSF aperture requires a usable, non-boundary spatial-width fit'
            report['source_morphology'] = extent
            return report
        aperture_center = extent['center_row']
        sigma_columns = convolved_fwhm_arcsec(wavelength, extent['intrinsic_fwhm_arcsec'], grating, filt) / (.1 * np.sqrt(8 * np.log(2)))
        half_columns = sigma_columns * ndtri((1 + enclosed_flux) / 2)
        lower, upper = aperture_center - half_columns, aperture_center + half_columns
        coverage = np.isfinite(lower) & np.isfinite(upper)
        aperture = np.where(coverage[None, :], np.maximum(0., np.minimum(rows[:, None] + .5, upper)
                            - np.maximum(rows[:, None] - .5, lower)), 0.)
        source_rows = aperture > 0
        # An 84% extraction aperture leaves substantial source wings nearby.
        # Exclude 3 sigma at the widest wavelength and retain the initial guard
        # to avoid a shrinking feedback loop as background/width are refitted.
        background_rows, guard_radius = source_background_rows(
            rows, excluded, aperture_center, sigma_columns)
        initial_guard_rows, _ = source_background_rows(
            rows, excluded, trace['center'], trace['fwhm'] / np.sqrt(8 * np.log(2)))
        background_rows &= initial_guard_rows
        if background_row_indices is not None:background_rows=np.isin(rows,background_row_indices)&~excluded
        if background_max_row is not None:background_rows &= rows<=background_max_row
        if coverage.sum() < 20 or background_rows.sum() < 2:
            report['reason'] = 'insufficient PSF coverage or background rows'
            return report
        lo, hi = float(np.nanmin(lower)), float(np.nanmax(upper))
        clipped = bool(lo < -.5 or hi > len(rows) - .5 or np.any(excluded[:, None] & source_rows))
        report['aperture_clipped'] = clipped
        bg_good = good & background_rows[:, None]
        bg_count = bg_good.sum(axis=0)
        ivar = np.zeros_like(error)
        np.divide(1., error**2, out=ivar, where=bg_good)
        weight_sum = ivar.sum(axis=0)
        raw_background = np.full(data.shape[1], np.nan)
        np.divide(np.sum(np.where(bg_good, data, 0.) * ivar, axis=0), weight_sum,
                  out=raw_background, where=(bg_count >= 2) & (weight_sum > 0))
        source_good = good & source_rows
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            wavelength = np.nanmedian(np.where(source_good, wave, np.nan), axis=0)
        background = smooth_source_background(wavelength, raw_background, grating, smoothing_um)
        geometry = dict(mode='psf', center_row=float(aperture_center),
                        intrinsic_fwhm_arcsec=extent['intrinsic_fwhm_arcsec'], enclosed_flux=enclosed_flux,
                        lower_rows=[float(v) if np.isfinite(v) else None for v in lower],
                        upper_rows=[float(v) if np.isfinite(v) else None for v in upper],
                        background_rows=np.flatnonzero(background_rows).tolist(),
                        background_guard_sigma=3., background_guard_radius_rows=guard_radius,
                        initial_background_guard_center_row=float(trace['center']),
                        initial_background_guard_radius_rows=initial_guard_radius,
                        assumption='Gaussian intrinsic width plus supplied wavelength-dependent PSF; 0.1 arcsec/row',
                        initial_spatial_fit=extent)
        # Geometry is selected once using the original-background fit; no
        # iterative background optimization or centroid drift fit is introduced.
    else:
        aperture = np.broadcast_to(aperture[:, None], data.shape)
        source_rows = np.broadcast_to(source_rows[:, None], data.shape)
    if allow_partial_aperture:
        # Sky and source pixels must be disjoint for the propagated variance.
        source_rows=source_rows&~background_rows[:,None]
        source_good=good&source_rows
        aperture=np.where(source_rows,aperture,0.)
        clipped=bool(clipped or np.any(source_rows&~good))
        report['aperture_clipped']=clipped
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            wavelength=np.nanmedian(np.where(source_good,wave,np.nan),axis=0)
    counts = source_good.sum(axis=0)
    weights = aperture * source_good
    total_weight = weights.sum(axis=0)
    spectrum = np.sum(weights * np.where(source_good, data, 0.), axis=0) - total_weight * background
    variance = np.sum(weights**2 * np.where(source_good, error**2, 0.), axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        # Retain the unsmoothed per-column background variance conservatively.
        # This is not propagation through the robust nonlinear spline; fitted
        # background covariance/systematic uncertainty are not modeled.
        variance += total_weight**2 / weight_sum
    valid = (counts == source_rows.sum(axis=0)) & (counts > 0) & (bg_count >= minimum_background_pixels) & np.isfinite(spectrum)
    if allow_partial_aperture:valid=(counts>0)&(bg_count>=minimum_background_pixels)&np.isfinite(spectrum)
    spectrum[~valid] = np.nan
    uncertainty = np.where(valid, np.sqrt(variance), np.nan)
    if not np.any(valid & np.isfinite(wavelength)):
        report['reason'] = 'no complete aperture columns with usable background'
        return report
    scale, output_unit = 1., str(unit)
    try:
        if area is not None and np.isfinite(float(area)) and float(area) > 0:
            scale = u.Unit(unit).to(u.Jy / u.sr) * float(area)
            output_unit = 'Jy'
    except (ValueError, TypeError, u.UnitConversionError):
        pass
    frame = pd.DataFrame(dict(wave=wavelength, fnu=spectrum * scale,
                              fnu_err=uncertainty * scale, background=background,
                              source_pixels=counts, background_pixels=bg_count))
    # Fractional pixel weights approximate a continuous aperture. Compute the
    # model fraction for the actual weighted rows, including detector clipping,
    # rather than dividing blindly by the requested ideal fraction.
    from scipy.special import ndtr
    model_pixels = (ndtr((rows[:, None] + .5 - aperture_center) / sigma_columns)
                    - ndtr((rows[:, None] - .5 - aperture_center) / sigma_columns))
    model_fraction = np.sum(weights * model_pixels, axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        frame['fnu_extrapolated'] = frame.fnu.to_numpy() / model_fraction
        frame['fnu_extrapolated_err'] = frame.fnu_err.to_numpy() / model_fraction
    frame['aperture_model_fraction'] = np.where(valid, model_fraction, np.nan)
    if allow_suboptimal_background or quality_warnings:
        frame['fnu_extrapolated'] = np.nan
        frame['fnu_extrapolated_err'] = np.nan
        frame['aperture_model_fraction'] = np.nan
    frame.attrs.update(raw_background=raw_background, smoothing_um=smoothing_um,
                       protected_prism_feature=grating == 'PRISM', enclosed_flux=enclosed_flux)
    if mask_nod_artifacts:
        frame.attrs['nod_artifact_mask'] = artifact_mask
    report['background_guard'] = dict(sigma=3., initial_center_row=float(trace['center']),
                                     initial_radius_rows=initial_guard_radius,
                                     final_center_row=float(aperture_center),
                                     final_radius_rows=guard_radius if geometry is not None else initial_guard_radius,
                                     background_rows=np.flatnonzero(background_rows).tolist())
    if background_max_row is not None:
        report['background_guard']['background_max_row']=int(background_max_row)
    if background_row_indices is not None:
        report['background_guard']['requested_background_rows']=list(map(int,background_row_indices))
    if allow_partial_aperture:
        report['background_guard']['partial_aperture']=True
        report['background_guard']['flux_interpretation']='Observed usable-aperture flux; no slit-loss correction'
    if extraction_warnings:
        report['background_guard']['warnings'] = extraction_warnings
        report['background_guard']['background_subtracted'] = not no_background
    if geometry is not None:
        frame.attrs['aperture_geometry'] = geometry
    frame.attrs['probably_targeted'] = targeting['probably_targeted']
    if flatness is None:
        from .extraction import measure_extraction_diagnostics
        try:
            # Use the established background metric, not the source spectrum
            # or our display profile, which has a different wavelength mask.
            _, flatness = measure_extraction_diagnostics(
                str(infile), name, 'S2D', None, None, ('SCI', version),
                clip_nan=clip_nan, detect_traces=True)
        except Exception as error:
            flatness = dict(status='unavailable', reason=f'{type(error).__name__}: {error}')
    report['spatial_flatness'] = flatness
    fraction = flatness.get('fractional_departure')
    nonflat = 100 * fraction if fraction is not None else np.nan
    frame.attrs['non_flat_percent'] = nonflat
    metadata = get_keywords_from_jwst_header2(str(infile))
    metadata.update(SLTNAME=name, trace_sig2=significance, source_threshold=threshold,
                    trace_center=trace['center'], trace_fwhm=trace['fwhm'],
                    aperture_lo=lo, aperture_hi=hi, aperture_clipped=int(clipped),
                    enclosed_flux=enclosed_flux, clip_nan=clip_nan, BUNIT=output_unit,
                    background_unit=str(unit), flux_kind='integrated' if output_unit == 'Jy' else 'native_pixel_sum',
                    PIXAR_SR=area if area is not None else np.nan)
    metadata.update(extrapolation_model='Gaussian; no slit-loss correction', plotted_flux='fnu')
    if extraction_warnings:
        metadata.update(extraction_warning='; '.join(extraction_warnings),
                        flux_interpretation='observed usable-aperture flux',
                        extrapolation_model='unavailable for warned fallback',
                        background_subtracted=int(not no_background))
    metadata['non-flat'] = nonflat
    metadata.update(background_smoothing='robust cubic spline', background_smoothing_um=smoothing_um)
    if grating == 'PRISM':
        metadata.update(background_unsmoothed_lo_um=3.15, background_unsmoothed_hi_um=3.45,
                        background_blend_width_um=.05)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outfile = outdir / (infile.stem + '_source_extract.csv')
    if mask_nod_artifacts:
        artifact_file = outfile.with_name(outfile.stem + '_nod_artifacts.json')
        artifact_file.write_text(json.dumps(dict(input=str(infile.resolve()),
                                                 **artifact_report), indent=2) + '\n')
        report['nod_artifacts_output'] = str(artifact_file.resolve())
    background_file = outfile.with_name(outfile.stem + '_background.json')
    background_file.write_text(json.dumps(dict(input=str(infile.resolve()),
                                               smoothing_um=smoothing_um,
                                               **report['background_guard']), indent=2) + '\n')
    report['background_output'] = str(background_file.resolve())
    if geometry is not None:
        geometry_file = outfile.with_name(outfile.stem + '_aperture.json')
        geometry_file.write_text(json.dumps(dict(input=str(infile.resolve()), targeting=targeting, **geometry), indent=2, allow_nan=False) + '\n')
        report['aperture_output'] = str(geometry_file.resolve())
    from .source_morphology import measure_source_extent
    try:
        morphology = measure_source_extent(data, error, wavelength, good, background,
                                           trace['center'], grating, filt,
                                           max_intrinsic_fwhm_arcsec=max(1., 1.25 * geometry['intrinsic_fwhm_arcsec']) if geometry else 1.)
    except Exception as exc:
        morphology = dict(status='failed', classification='inconclusive',
                          reason=f'{type(exc).__name__}: {exc}')
    report['source_morphology'] = morphology
    morphology_file = outfile.with_name(outfile.stem + '_morphology.json')
    morphology_file.write_text(json.dumps(dict(input=str(infile.resolve()),
                                              targeting=targeting, **morphology), indent=2, allow_nan=False) + '\n')
    report['morphology_output'] = str(morphology_file.resolve())
    # Preserve the background CSV's exact metadata markers and separators.
    with outfile.open('w') as handle:
        handle.write('# Custom source from NIRSpec fixed slit, from S2D aperture extraction\n')
        handle.write('# filename ' + infile.name + '\n')
        for key, value in metadata.items():
            # Truncate only our measured geometry/significance, for display.
            # FITS provenance and the user-selected threshold retain precision.
            if key in {'trace_sig2', 'trace_center', 'trace_fwhm', 'aperture_lo', 'aperture_hi', 'non-flat'} and np.isfinite(value):
                value = float(Decimal(str(value)).quantize(Decimal('0.001'), rounding=ROUND_DOWN))
            handle.write('##' + key + '  ' + str(value) + '\n')
        frame.to_csv(handle, index=False)
    report.update(status='ok', output=str(outfile.resolve()))
    plotfile = outfile.with_suffix('.png')
    frame.attrs['native_unit'] = str(unit)
    frame.attrs['extraction_warnings'] = extraction_warnings
    try:
        _save_extraction_plot(plotfile, slit, trace, threshold, lo, hi, good,
                              excluded, background_rows, frame, output_unit, clipped)
        report.update(plot_status='ok', plot=str(plotfile.resolve()))
    except Exception as error:
        report.update(plot_status='failed', plot=None, plot_reason=f'{type(error).__name__}: {error}')
        print(f"SOURCE PLOT FAILED | {infile} | {report['plot_reason']} | CSV retained", flush=True)
    return report


def wrap_extract_sources(indir, outdir, threshold=10., clip_nan=5, background_reports=(),
                         grating_smoothing_um=.5, prism_smoothing_um=.5, enclosed_flux=.84,
                         aperture_mode='fixed', cal_based=True, cal_artifact_detection=True):
    """Extract discrete sources from original CALs by default, isolating sky strips.

    Existing source CSV names/formats are retained. cal_based=False explicitly
    selects the legacy combined-S2D path. One failure does not abort the visit.
    """
    traces = {str(Path(r['input']).resolve()): r.get('trace') for r in background_reports}
    flatness = {str(Path(r['input']).resolve()): r.get('spatial_flatness') for r in background_reports}
    reports = []
    for infile in sorted(Path(indir).glob('*s2d*.fits')):
        try:
            prepared = None
            source_file = infile
            if cal_based:
                from .source_preparation import prepare_source_s2d
                prepared = prepare_source_s2d(infile, outdir, threshold=threshold,
                    clip_nan=clip_nan, cal_artifact_detection=cal_artifact_detection)
                if prepared['status'] != 'ok':
                    reports.append(dict(input=str(infile.resolve()), output=None,
                        status='skipped', reason=prepared['reason'],
                        cal_preparation=prepared))
                    continue
                source_file = Path(prepared['s2d'])
                if prepared['cal_artifacts']['status'] == 'skipped':
                    print(f"CAL DETECTOR SKIPPED | {infile} | "
                          f"{prepared['cal_artifacts'].get('reason')}", flush=True)
            report = extract_source_s2d(source_file, outdir, threshold, clip_nan,
                                        trace=None if cal_based else traces.get(str(infile.resolve())),
                                        flatness=None if cal_based else flatness.get(str(infile.resolve())),
                                        grating_smoothing_um=grating_smoothing_um,
                                        prism_smoothing_um=prism_smoothing_um, enclosed_flux=enclosed_flux,
                                        aperture_mode=aperture_mode,
                                        mask_nod_artifacts=not cal_based,
                                        center_hint=prepared['center_hint'] if prepared else None)
            if prepared is not None:
                report.update(input=str(infile.resolve()), cal_preparation=prepared)
        except Exception as error:
            report = dict(input=str(infile.resolve()), output=None, status='failed',
                          reason=f'{type(error).__name__}: {error}')
            print(f"SOURCE EXTRACTION FAILED | {infile} | {report['reason']}", flush=True)
        reports.append(report)
    return reports
