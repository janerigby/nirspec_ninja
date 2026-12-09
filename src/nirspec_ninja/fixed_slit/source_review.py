"""EXPERIMENTAL: Human review sheets for fixed-slit spectra; no automatic source labels.

Grizli galaxy models and individual local atmosphere/empirical spectra
are suggestions. Coverage, residuals, and spatial evidence remain visible.
"""
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
import hashlib
import json
import re
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.special import ndtr

from .redshift import PRISM_R, read_metadata, screen_spectrum, spectral_response, load_grizli_templates
from .fit_masks import FIT_EXCLUSIONS_UM, fit_wavelength_mask, load_source_fit_masks

# Vacuum rest wavelengths in microns (nominal center for the PAH band);
# guides at the galaxy-fit redshift, not detected-feature claims.
GALAXY_LINE_GUIDES = (
    ('Lyα', .121567), ('[O II]', .37285), ('Hβ', .486268), ('[O III]', .500824),
    ('Hα+[N II]', .656461), ('[S II]', .67262), ('[S III]', .90711),
    ('[S III]', .95332), ('He I', 1.08333), ('Paγ', 1.09412),
    ('Paβ', 1.28216), ('Paα', 1.87561), ('Brγ', 2.16612),
    ('PAH 3.3', 3.29), ('Brα', 4.05226))


@lru_cache(maxsize=24)
def _continuum_asset(filename):
    """Read an actual FSPS component and its supplied extinction metadata."""
    path = Path(filename)
    wave, flux = np.loadtxt(path, unpack=True)
    av = None
    with path.open() as handle:
        for line in handle:
            if not line.startswith('#'):
                break
            if line.startswith('# Av ='):
                av = float(line.split('=', 1)[1])
    return wave, flux, av


def galaxy_legend_details(best, wave):
    """Identify the leading continuum by integrated contribution, not raw weights.

    A_V belongs to that component; it is not an inferred mixture extinction.
    """
    contributions = []
    rest = np.asarray(wave) * 1.e4 / (1 + best['z'])
    used = np.asarray(best['used']) & np.isfinite(rest) & (rest > 1216.)
    for name, coeff in zip(best['templates'], best['coefficients']):
        if coeff <= 0 or not Path(name).is_file():
            continue
        tw, tf, av = _continuum_asset(name)
        # Relative F_nu contribution; common conversion/redshift factors cancel.
        contribution = coeff * np.interp(rest, tw, tf, left=0., right=0.) * rest**2
        value = float(np.trapezoid(np.where(used, contribution, 0.), np.asarray(wave)))
        contributions.append((value, av))
    if not contributions:
        return 'FSPS mixture'
    _, av = max(contributions, key=lambda item: item[0])
    return f'FSPS mix; leading continuum Aᵥ={av:.1f}' if av is not None else 'FSPS mixture'


def galaxy_line_guides(redshift, lower, upper):
    return [(name, rest * (1 + redshift)) for name, rest in GALAXY_LINE_GUIDES
            if lower <= rest * (1 + redshift) <= upper]


def readable_score_ticks(axis):
    """Five labeled ticks evenly spaced in the displayed axis transform."""
    from matplotlib.ticker import FixedLocator, FormatStrFormatter
    transform = axis.yaxis.get_transform()
    ends = transform.transform(np.array(axis.get_ylim()))
    ticks = transform.inverted().transform(np.linspace(ends[0], ends[1], 5))
    axis.yaxis.set_major_locator(FixedLocator(ticks))
    axis.yaxis.set_major_formatter(FormatStrFormatter('%.3g'))
    axis.minorticks_off()
    axis.grid(axis='y', alpha=.18)


@contextmanager
def grizli_compat(utils):
    """Adapt removed NumPy aliases only in grizli's module, serial use only."""
    original = utils.np
    class Cast:
        def __getitem__(self, dtype):
            return lambda value: np.asarray(value, dtype=dtype)
    class Proxy:
        cast = Cast()
        trapz = staticmethod(np.trapezoid)
        def __getattr__(self, name):
            return getattr(original, name)
    utils.np = Proxy()
    try:
        yield
    finally:
        utils.np = original


def load_review_templates(bobcat_archive=None, bobcat_cache=None):
    """Load only local assets, without downloading or changing installed files."""
    from astropy.io import fits
    import grizli
    from grizli import utils
    from .bobcat import DEFAULT_ARCHIVE, DEFAULT_CACHE, load_bobcat_templates
    base = Path(utils.__file__).parent / 'data/templates'
    with grizli_compat(utils):
        galaxies, provenance = load_grizli_templates()
    stars, dwarfs = {}, {}
    atmosphere = base / 'stars/bt-settl_t400-3500_z0.0.fits'
    with fits.open(atmosphere) as hdus:
        tab, header = hdus[1].data, hdus[1].header
        for i in range(tab['flux'].shape[1]):
            temperature, gravity = header[f'TEFF{i:03d}'], header[f'LOGG{i:03d}']
            name = f'BT-Settl {temperature:g}K logg={gravity:g} [{i:03d}]'
            # A review grouping, not an inference of substellar mass.
            target = dwarfs if temperature <= 2500 else stars
            target[name] = SimpleNamespace(wave=tab['wave'].copy(), flux=tab['flux'][:, i].copy())
    empirical = sorted((base / 'stars').glob('[MLT]*.txt'))
    for path in empirical:
        wave, flux = np.loadtxt(path, unpack=True)
        # Bundled spectra have a dummy zero-flux point at 0.1 Angstrom.
        # Do not treat the artificial interpolation bridge as measured coverage.
        if wave[0] < 1. and flux[0] == 0.:
            wave, flux = wave[1:], flux[1:]
        dwarfs[f'empirical {path.stem}'] = SimpleNamespace(wave=wave, flux=flux)
    carbon = base / 'stars/carbon_star.txt'
    if carbon.exists():
        wave, flux = np.loadtxt(carbon, unpack=True)
        stars['carbon star'] = SimpleNamespace(wave=wave, flux=flux)
    bobcat, bobcat_provenance = load_bobcat_templates(
        DEFAULT_ARCHIVE if bobcat_archive is None else bobcat_archive,
        DEFAULT_CACHE if bobcat_cache is None else bobcat_cache)
    dwarfs.update(bobcat)
    provenance['bobcat'] = bobcat_provenance
    provenance.update(grizli_version=grizli.__version__, numpy_version=np.__version__,
                      local_files={str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                                   for p in [atmosphere, *empirical, carbon] if p.exists()},
                      dwarf_grouping='Bobcat plus BT-Settl <=2500 K and empirical M/L/T; not a mass classification',
                      empirical_coverage='dummy blue endpoint removed; measured/extended provenance otherwise unverified',
                      grizli_utils_sha256=hashlib.sha256(Path(utils.__file__).read_bytes()).hexdigest())
    return {'Galaxy': galaxies, 'Star': stars, 'Cool dwarf': dwarfs}, provenance


def prepare_spectrum(frame, fit_exclusions=FIT_EXCLUSIONS_UM):
    """Retain native bin edges and holes before filtering flux samples."""
    native = frame.wave.to_numpy(float)
    index = np.flatnonzero(np.isfinite(native))
    x = native[index]
    if len(x) < 2 or np.any(np.diff(x) <= 0):
        raise ValueError('Wavelengths must increase strictly')
    positions = np.arange(len(native))
    mapped = np.interp(positions, index, x)
    left = (x[1] - x[0]) / (index[1] - index[0])
    right = (x[-1] - x[-2]) / (index[-1] - index[-2])
    mapped[:index[0]] = x[0] + (positions[:index[0]] - index[0]) * left
    mapped[index[-1] + 1:] = x[-1] + (positions[index[-1] + 1:] - index[-1]) * right
    edges = np.r_[mapped[0] - left / 2, (mapped[:-1] + mapped[1:]) / 2, mapped[-1] + right / 2]
    f, e = frame.fnu.to_numpy(float)[index], frame.fnu_err.to_numpy(float)[index]
    bin_edges = np.column_stack((edges[index], edges[index + 1]))
    usable = (np.isfinite(f) & np.isfinite(e) & (e > 0) & (x >= .6) & (x <= 5.3)
              & fit_wavelength_mask(x, bin_edges, exclusions=fit_exclusions))
    if usable.sum() < 20:
        raise ValueError('Fewer than 20 usable PRISM bins')
    return x, f, e, bin_edges, usable


def scan_family(wave, flux, error, edges, usable, response_pair, templates,
                zgrid, igm, individual=False, minimum_bins=20, minimum_coverage=.5):
    """Suggest minima of chi2/N on covered bins; never a class probability.

    Template coverage can change with z, hence these scores cannot be
    interpreted as a likelihood curve. Exclude bins whose six-sigma LSF support crosses
    continuum endpoints. Individual Galactic spectra get one amplitude each.
    """
    grid, response = response_pair
    minimum_bins = max(minimum_bins, int(np.ceil(minimum_coverage * usable.sum())))
    names = list(templates)
    continua = [t for k, t in templates.items() if not k.startswith('line ') and k != 'FeII-VC2004']
    low = max(t.wave.min() for t in continua) if not individual else None
    high = min(t.wave.max() for t in continua) if not individual else None
    # Actual response support, rather than centers only, sets coverage.
    support_lo = np.array([grid[response.indices[response.indptr[i]]] for i in range(len(wave))]) * 1.e4
    support_hi = np.array([grid[response.indices[response.indptr[i + 1] - 1]] for i in range(len(wave))]) * 1.e4
    scores, counts, chi2s = [], [], []
    best = None
    for z in zgrid:
        if not individual:
            covered = usable & (support_lo >= low * (1 + z)) & (support_hi <= high * (1 + z))
            if covered.sum() < minimum_bins:
                scores.append(np.nan)
                counts.append(0)
                chi2s.append(np.nan)
                continue
        rest = grid * 1.e4 / (1 + z)
        attenuation = np.ones_like(grid) if individual else igm.full_IGM(float(z), grid * 1.e4)
        matrix = np.column_stack([response @ (np.interp(rest, t.wave, t.flux, left=0., right=0.)
                                  * attenuation / (1 + z)) for t in templates.values()])
        matrix *= (wave[:, None] * 1.e4) ** 2 / 2.99792458e18 * 1.e23
        candidates = range(len(names)) if individual else [None]
        zbest = None
        for k in candidates:
            lo, hi = (templates[names[k]].wave[[0, -1]] if individual else (low, high))
            mask = usable & (support_lo >= lo * (1 + z)) & (support_hi <= hi * (1 + z))
            n = int(mask.sum())
            if n < minimum_bins:
                continue
            design = matrix[:, [k]] if individual else matrix
            weighted = design[mask] / error[mask, None]
            norms = np.linalg.norm(weighted, axis=0)
            active = np.isfinite(norms) & (norms > 0)
            if not active.any():
                continue
            target = flux[mask] / error[mask]
            if individual:
                normalized = weighted[:, active] / norms[active]
                coeff = np.maximum(0., normalized.T @ target)
            else:
                coeff, _ = nnls(weighted[:, active] / norms[active], target, maxiter=100 * active.sum())
            model = design[:, active] @ (coeff / norms[active])
            chi2 = float(np.sum(((flux[mask] - model[mask]) / error[mask]) ** 2))
            result = dict(z=float(z), chi2=chi2, score=chi2 / n, bins=n, used=mask,
                          model=np.where(mask, model, np.nan),
                          templates=[names[k]] if individual else np.array(names)[active].tolist(),
                          coefficients=(coeff / norms[active]).tolist())
            if zbest is None or result['score'] < zbest['score']:
                zbest = result
        scores.append(zbest['score'] if zbest else np.nan)
        counts.append(zbest['bins'] if zbest else 0)
        chi2s.append(zbest['chi2'] if zbest else np.nan)
        if zbest and (best is None or zbest['score'] < best['score']):
            best = zbest
    return dict(z=np.asarray(zgrid), score=np.asarray(scores), bins=np.asarray(counts),
                chi2=np.asarray(chi2s), best=best)


def read_spatial(s2d, frame, metadata, max_intrinsic_fwhm_arcsec=1., saved_extent=None,
                 mask_nod_artifacts=True):
    """Use the saved extraction background, never fit a new background."""
    from astropy.io import fits
    from nirspec_ninja.subtract_background.fs_background import SlitPixels, spatial_pixel_mask
    from .source_morphology import measure_source_extent
    with fits.open(s2d) as hdus:
        science = [h for h in hdus if h.name == 'SCI']
        if len(science) != 1:
            raise ValueError('Expected one S2D slit')
        sci = science[0]
        version = sci.header.get('EXTVER', 1)
        exposure_time = sci.header.get('XPOSURE', hdus[0].header.get('XPOSURE'))
        primary_slit = str(hdus[0].header.get('FXD_SLIT', '')).strip().upper()
        targeting = dict(probably_targeted=bool(primary_slit == str(sci.header.get('SLTNAME', '')).upper() and primary_slit),
                         primary_fixed_slit=primary_slit or None,
                         slit=sci.header.get('SLTNAME'), science_aperture=hdus[0].header.get('APERNAME'),
                         pps_aperture=hdus[0].header.get('PPS_APER'))
        data = np.array(sci.data, dtype=float)
        error = np.array(hdus['ERR', version].data, dtype=float)
        wave = np.array(hdus['WAVELENGTH', version].data, dtype=float)
        dq = np.array(hdus['DQ', version].data) if ('DQ', version) in hdus else None
        if ('WHT', version) in hdus:
            weight = hdus['WHT', version].data
            data[~np.isfinite(weight) | (weight <= 0)] = np.nan
        from .nod_artifacts import mask_from_hdus
        if mask_nod_artifacts:
            artifact_mask, artifact_report = mask_from_hdus(hdus, version)
        else:
            artifact_mask = np.zeros(data.shape, dtype=bool)
            artifact_report = dict(status='disabled', masked_pixels=0)
        data[artifact_mask] = np.nan
        if artifact_mask.any():
            dq = np.zeros(data.shape, dtype=np.uint32) if dq is None else dq.astype(np.uint32)
            dq[artifact_mask] |= 1
        if sci.header.get('SLTNAME', '').upper() != metadata['SLTNAME'].upper():
            raise ValueError('S2D slit differs from extraction')
    if data.shape[1] != len(frame):
        raise ValueError('S2D columns differ from extraction')
    # Check wavelength registration before pairing saved background columns.
    center_row = int(round(float(metadata['trace_center'])))
    registered = np.isfinite(wave[center_row]) & np.isfinite(frame.wave.to_numpy(float))
    if registered.sum() < 20 or not np.allclose(wave[center_row][registered], frame.wave.to_numpy(float)[registered], rtol=.005, atol=.002):
        raise ValueError('S2D wavelengths do not match extracted spectrum')
    slit = SlitPixels(metadata['SLTNAME'], data, wave, error, dq)
    good, excluded = spatial_pixel_mask(slit, int(metadata.get('clip_nan', 5)))
    good &= ~excluded[:, None]
    bg = frame.background.to_numpy(float)
    extent = saved_extent if saved_extent is not None else measure_source_extent(data, error, frame.wave.to_numpy(float), good, bg,
                                   float(metadata['trace_center']), metadata['GRATING'], metadata.get('FILTER'),
                                   max_intrinsic_fwhm_arcsec=max_intrinsic_fwhm_arcsec)
    return dict(data=data, error=error, good=good, background=bg, extent=extent,
                targeting=targeting, xposure=exposure_time, nod_artifacts=artifact_report,
                nod_artifact_mask=artifact_mask)


def spatial_model_display(signal, ivar, sigma, center, oversample=20):
    """Evaluate the pixel-integrated model on a fine spatial display grid.

    Fit amplitudes on actual detector rows only. At fractional display rows,
    integrate the analytic Gaussian over a sliding one-row window and linearly
    interpolate the display weights. This preserves predictions at native rows;
    it does not interpolate the coarse model values or resample the data.
    """
    rows = np.arange(signal.shape[0])
    native = np.nan_to_num(ndtr((rows[:, None] + .5 - center) / sigma)
                           - ndtr((rows[:, None] - .5 - center) / sigma))
    amplitude = np.maximum(0., np.sum(native * signal * ivar, axis=0)
                           / np.maximum(np.sum(native ** 2 * ivar, axis=0), 1.e-100))
    fine_rows = np.linspace(0., len(rows) - 1., (len(rows) - 1) * oversample + 1)
    fine = np.nan_to_num(ndtr((fine_rows[:, None] + .5 - center) / sigma)
                         - ndtr((fine_rows[:, None] - .5 - center) / sigma))
    weights = np.column_stack([np.interp(fine_rows, rows, w) for w in ivar.T])
    denom = weights.sum(axis=1)
    prediction = np.divide(np.sum(fine * amplitude * weights, axis=1), denom,
                           out=np.full(len(fine_rows), np.nan), where=denom > 0)
    return fine_rows, prediction


def initial_assessment(flux, error, usable, fits, extent):
    """Provisional spatial label and best available model on identical bins.

    These are review suggestions, not class probabilities. No source/background
    feature-origin test is performed. Galaxy fits are mixtures, not one template.
    """
    common = usable.copy()
    available = {name: result['best'] for name, result in fits.items() if result['best'] is not None}
    for best in available.values():
        common &= best['used']
    scores = {name: float(np.mean(((flux[common] - best['model'][common]) / error[common]) ** 2))
              for name, best in available.items()} if common.sum() >= 20 else {}
    winner = min(scores, key=scores.get) if scores else None
    best = available[winner] if winner else None
    from .source_morphology import extent_classification
    morphology = {'extended_candidate': 'Extended', 'point_source_compatible': 'Unresolved',
                  'inconclusive': 'Uncertain'}[extent_classification(extent)]
    template = ('Galaxy mixture' if winner == 'Galaxy' else best['templates'][0]) if winner else 'No comparable fit'
    return dict(morphology=morphology, best_family=winner, best_template=template,
                redshift=best['z'] if best and winner == 'Galaxy' else None,
                shared_bins=int(common.sum()), shared_scores=scores,
                provisional=True, feature_origin_checked=False)


def spectrum_display_limits(flux, error, usable):
    """Scale to retained measurements and their errors, ignoring excluded spikes."""
    good = np.asarray(usable, bool) & np.isfinite(flux) & np.isfinite(error)
    if not good.any():
        return None
    lower = min(0., float(np.min((flux - error)[good])))
    upper = float(np.max((flux + error)[good]))
    padding = .08 * max(upper - lower, abs(upper), 1.e-12)
    return (lower - padding, upper + padding)


def plot_review(path, wave, flux, error, usable, fits, metadata, spatial, spatial_reason,
                minimum_coverage=.5, saved_morphology=None, aligned_2d=False,
                fit_exclusions=FIT_EXCLUSIONS_UM):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import AsinhNorm
    from .psf import psf_fwhm_arcsec
    fig = Figure(figsize=(16, 16 if aligned_2d else 14), layout='constrained')
    FigureCanvasAgg(fig)
    gs = fig.add_gridspec(6 if aligned_2d else 5, 2,
                         height_ratios=[1.3, .85, 1.8, .32, 1., 1.3] if aligned_2d else [1.3, 1.8, .32, 1., 1.3])
    image, profile = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    offset = int(aligned_2d)
    spectrum, residual = fig.add_subplot(gs[1 + offset, :]), fig.add_subplot(gs[3 + offset, :])
    legend_panel = fig.add_subplot(gs[2 + offset, :])
    legend_panel.set_axis_off()
    curve, notes = fig.add_subplot(gs[4 + offset, 0]), fig.add_subplot(gs[4 + offset, 1])
    strip = fig.add_subplot(gs[1, :], sharex=spectrum) if aligned_2d else None
    colors = {'Galaxy': 'tab:blue', 'Star': 'tab:green', 'Cool dwarf': 'tab:purple'}
    if spatial:
        signal = spatial['data'] - spatial['background'][None, :]
        good = spatial['good'] & np.isfinite(signal) & np.isfinite(spatial['error']) & (spatial['error'] > 0)
        significance = np.where(good, signal / spatial['error'], np.nan)
        image.imshow(significance, origin='lower', aspect='auto', cmap='Greys',
                     norm=AsinhNorm(linear_width=1., vmin=-8, vmax=8))
        artifact_mask = spatial.get('nod_artifact_mask')
        if artifact_mask is not None and artifact_mask.any():
            image.contour(artifact_mask.astype(float), levels=[.5], colors=['hotpink'], linewidths=1.5)
        image.set(xlabel='S2D column', ylabel='Spatial row', title='Background-subtracted S2D / ERR (masked pixels blank)')
        if strip is not None:
            native = np.asarray(spatial['native_wave'], dtype=float)
            finite = np.flatnonzero(np.isfinite(native))
            # Use native wavelength-bin boundaries, not a linear image extent:
            # PRISM sampling is strongly nonlinear. Missing columns stay blank.
            centers = np.interp(np.arange(len(native)), finite, native[finite])
            edges = np.r_[centers[0] - (centers[1] - centers[0]) / 2,
                          (centers[:-1] + centers[1:]) / 2,
                          centers[-1] + (centers[-1] - centers[-2]) / 2]
            shown_good = good & np.isfinite(native)[None, :]
            values = signal[shown_good]
            high = 2 * max(float(np.percentile(values, 99.8)), float(np.std(values)), 1.e-12)
            strip.pcolormesh(edges, np.arange(signal.shape[0] + 1) - .5,
                             np.ma.masked_where(~shown_good, signal), cmap='Greys',
                             norm=AsinhNorm(linear_width=high / 3, vmin=-high / 10, vmax=high),
                             shading='flat', rasterized=True)
            if artifact_mask is not None and artifact_mask.any():
                strip.contour(centers, np.arange(signal.shape[0]), artifact_mask.astype(float),
                              levels=[.5], colors=['hotpink'], linewidths=1.5)
            valid_rows = np.flatnonzero(shown_good.any(axis=1))
            if len(valid_rows):
                strip.set_ylim(valid_rows[0] - .5, valid_rows[-1] + .5)
            if spatial.get('aperture'):
                for key in ('lower_rows', 'upper_rows'):
                    strip.plot(native, spatial['aperture'][key], color='tab:orange', ls='--', lw=1.)
            else:
                for key in ('aperture_lo', 'aperture_hi'):
                    strip.axhline(float(metadata[key]), color='tab:orange', ls='--', lw=1.)
            strip.set(ylabel='Spatial row', title=f'Background-subtracted 2D · gentle asinh · SCI units [{-high / 10:.3g}, {high:.3g}]')
            strip.tick_params(labelbottom=False)
        if spatial.get('aperture'):
            for key in ('lower_rows', 'upper_rows'):
                image.plot(np.arange(signal.shape[1]), spatial['aperture'][key], color='tab:orange', ls='--', lw=1.)
        else:
            for key in ('aperture_lo', 'aperture_hi'):
                image.axhline(float(metadata[key]), color='black', ls='--', lw=.8)
        # Aggregate precisely the same per-column fitted profiles and mask as
        # this display's measured inverse-variance mean; no median PSF shortcut.
        good &= fit_wavelength_mask(spatial['native_wave'])[None, :]
        ivar = np.where(good, 1. / spatial['error'] ** 2, 0.)
        denom = ivar.sum(axis=1)
        measured = np.divide(np.sum(np.where(good, signal, 0.) * ivar, axis=1), denom,
                             out=np.full(len(denom), np.nan), where=denom > 0)
        rows = np.arange(len(denom))
        profile.errorbar(rows, measured, yerr=np.divide(1., np.sqrt(denom),
                         out=np.full(len(denom), np.nan), where=denom > 0), fmt='k.', ms=3)
        extent = spatial['extent']
        if extent['status'] == 'ok':
            for width, label, color in [(0., 'PSF only', 'tab:red'),
                                       (extent['intrinsic_fwhm_arcsec'], 'Broadened PSF', 'tab:blue')]:
                # Read full native wavelengths from spatial pairing.
                sigma = np.hypot(psf_fwhm_arcsec(spatial['native_wave'], metadata['GRATING'], metadata.get('FILTER')), width) / (.1 * 2.354820045)
                c = extent['center_row']
                fine_rows, prediction = spatial_model_display(np.where(good, signal, 0.), ivar, sigma, c)
                profile.plot(fine_rows, prediction, label=label, color=color)
            profile.legend(fontsize=11)
            from .source_morphology import extent_hits_width_limit
            width_label = (f"Intrinsic FWHM ≥{extent['intrinsic_fwhm_arcsec']:.2f}″ (grid limit)"
                           if extent_hits_width_limit(extent) else
                           f"Intrinsic FWHM={extent['intrinsic_fwhm_arcsec']:.2f}″")
            profile.text(.98, .70, f"Point source metric: Δχ²={extent['delta_chi2_point']:.3g}\n"
                         + width_label,
                         transform=profile.transAxes, ha='right', va='top', fontsize=8,
                         bbox=dict(facecolor='white', edgecolor='none', alpha=.85))
        profile.set(xlabel='Spatial row', ylabel='Surface brightness', title='Spatial profile')
    else:
        for ax in (image, profile):
            ax.text(.5, .5, 'Spatial information unavailable\n' + spatial_reason, ha='center', va='center', transform=ax.transAxes, wrap=True)
            ax.set_axis_off()
        if saved_morphology and saved_morphology.get('status') == 'ok':
            widths = np.asarray(saved_morphology['intrinsic_width_grid_arcsec'])
            chi2 = np.asarray(saved_morphology['chi2_profile'])
            profile.set_axis_on()
            for label in list(profile.texts):
                label.remove()
            profile.plot(widths, chi2 - chi2.min(), color='black')
            profile.axvline(saved_morphology['intrinsic_fwhm_arcsec'], color='tab:blue', ls=':')
            profile.set(xlabel='Intrinsic FWHM (arcsec)', ylabel='Δχ²',
                        title='Saved spatial-width diagnostic (not refitted here)')
    display = np.isfinite(flux) & np.isfinite(error) & (error > 0) & (wave >= .6) & (wave <= 5.3)
    shown = np.where(display, flux, np.nan) * 1.e6
    err = np.where(display, error, np.nan) * 1.e6
    for lo, hi, _ in fit_exclusions:
        spectrum.axvspan(lo, hi, color='.8', alpha=.4, zorder=0)
        residual.axvspan(lo, hi, color='.8', alpha=.4, zorder=0)
    spectrum.plot(wave, shown, 'k-', lw=1.65, zorder=4, label='Measured')
    spectrum.fill_between(wave, shown - err, shown + err, color='.85', zorder=1)
    lines = []
    common = usable.copy()
    successful = [name for name, result in fits.items() if result['best'] is not None]
    for name in successful:
        common &= fits[name]['best']['used']
    for name, result in fits.items():
        best = result['best']
        if best is None:
            lines.append(f'{name}: no fit with enough covered bins')
            continue
        color = colors[name]
        label = (f"Galaxy: z={best['z']:.3f}\n{galaxy_legend_details(best, wave)}" if name == 'Galaxy'
                 else f"{name}: {re.sub(r'\s*\[\d+\]$', '', best['templates'][0])}")
        spectrum.plot(wave, best['model'] * 1.e6, color=color, lw=1., alpha=.9, zorder=3, label=label)
        residual.plot(wave, (flux - best['model']) / error, color=color, lw=.7)
        # Coverage stripes identify unsupported wavelengths for each suggestion.
        i = list(colors).index(name)
        spectrum.plot(wave, np.where(usable & ~best['used'], .025 + i * .025, np.nan),
                      color=color, lw=3, transform=spectrum.get_xaxis_transform())
        shared = float(np.mean(((flux[common] - best['model'][common]) / error[common]) ** 2)) if common.any() else None
        lines.append(f"{name}: {shared:.2f}" if shared is not None else f"{name}: no shared coverage")
        if name == 'Galaxy':
            curve.plot(result['z'], result['score'], color=color, label=name)
            curve.axvline(best['z'], color=color, ls=':', lw=.8)
    limits = spectrum_display_limits(shown, err, usable)
    if limits is not None:
        spectrum.set_ylim(*limits)
    galaxy_best = fits.get('Galaxy', {}).get('best')
    extent = spatial['extent'] if spatial else saved_morphology
    assessment = initial_assessment(flux, error, usable, fits, extent)
    if galaxy_best is not None:
        guides = galaxy_line_guides(galaxy_best['z'], float(wave[usable].min()), float(wave[usable].max()))
        # Group close guides into one label so unresolved complexes do not
        # obscure one another. The dashed lines retain the individual positions.
        groups = []
        separation = .045 * (wave[usable].max() - wave[usable].min())
        for name, position in guides:
            spectrum.axvline(position, color='#174a7e', ls='--', lw=1.5, alpha=.9, zorder=2)
            if strip is not None:
                import matplotlib.patheffects as pe
                guide = strip.axvline(position, color='#174a7e', ls='--', lw=1.5, alpha=.95)
                guide.set_path_effects([pe.Stroke(linewidth=3., foreground='white'), pe.Normal()])
            if groups and position - groups[-1][-1][1] < separation:
                groups[-1].append((name, position))
            else:
                groups.append([(name, position)])
        for index, group in enumerate(groups):
            name = ' / '.join(dict.fromkeys(item[0] for item in group))
            position = np.mean([item[1] for item in group])
            spectrum.text(position, 1.025 + .055 * (index % 2), name, transform=spectrum.get_xaxis_transform(),
                          fontsize=13, fontfamily='serif', ha='center', va='bottom', color='black')
    if galaxy_best is not None and assessment['best_family'] == 'Galaxy':
        # The 912 Å edge and the Lyα/IGM break are distinct landmarks.
        for name, rest_um in [('Balmer break', .3646),
                              ('Lyman limit (912 Å)', .0912),
                              ('Lyα break (1216 Å)', .1216)]:
            position = rest_um * (1 + galaxy_best['z'])
            if wave.min() <= position <= wave.max():
                spectrum.axvline(position, color='tab:orange', ls='--', lw=1., alpha=.8)
                if strip is not None:
                    strip.axvline(position, color='tab:orange', ls='--', lw=1., alpha=.8)
                spectrum.text(position, .60, name, rotation=90,
                              transform=spectrum.get_xaxis_transform(), fontsize=13, fontfamily='serif',
                              ha='right', va='top', color='black',
                              bbox=dict(facecolor='white', edgecolor='none', alpha=.75))
    spectrum.set(xlabel='Wavelength (µm)', ylabel='fν (µJy)',
                 title='Expected galaxy features at best-fit z', xlim=(float(wave.min()), float(wave.max())))
    spectrum.set_title('Expected galaxy features at best-fit z', y=1.18)
    handles, labels = spectrum.get_legend_handles_labels()
    legend_panel.legend(handles, labels, fontsize=10, loc='center', ncol=4,
                        frameon=False, columnspacing=1.8)
    residual.axhline(0, color='.4', lw=.7)
    residual.axhline(3, color='.7', ls=':', lw=.6)
    residual.axhline(-3, color='.7', ls=':', lw=.6)
    residual.set(xlabel='Wavelength (µm)', ylabel='Residual / ERR')
    zlimit = max(12., float(np.ceil(galaxy_best['z'] + .5))) if galaxy_best is not None else 12.
    curve.set(xlabel='Redshift', ylabel='χ² / fitted bin',
              title='Spectral fit scores (coverage varies with z)', xlim=(0., zlimit))
    curve.set_yscale('symlog', linthresh=2.)
    score_arrays = [result['score'][np.isfinite(result['score']) & (result['z'] <= zlimit)]
                    for name, result in fits.items() if name == 'Galaxy']
    shown_scores = np.concatenate(score_arrays) if score_arrays else np.array([])
    if shown_scores.size:
        curve.set_ylim(max(0., float(shown_scores.min()) * .8),
                       max(1., float(shown_scores.max()) * 1.1))
    readable_score_ticks(curve)
    if successful:
        curve.legend(fontsize=8)
    notes.set_axis_off()
    extent = spatial['extent'] if spatial else saved_morphology
    assessment = initial_assessment(flux, error, usable, fits, extent)
    model_label = assessment['best_template']
    if assessment['redshift'] is not None:
        model_label += f", z={assessment['redshift']:.3f}"
    notes.set_title('Best guess (provisional)', fontsize=10, loc='left')
    lines = [f"Morphology: {assessment['morphology']}", f'Best fit: {model_label}', '',
             f'χ²/bin on {int(common.sum())} shared bins', *lines]
    if extent and extent.get('status') == 'ok':
        from .source_morphology import extent_hits_width_limit
        if extent_hits_width_limit(extent):
            lines.append('Size exceeds fitted range')
        if extent.get('centroid_hits_boundary', False):
            lines.append('Spatial centroid search limit reached')
    galaxy = fits.get('Galaxy', {}).get('best')
    if galaxy is not None:
        residual_values = np.where(galaxy['used'], np.abs((flux - galaxy['model']) / error), np.nan)
        if np.any(np.isfinite(residual_values)):
            peak = int(np.nanargmax(residual_values))
            lines.append(f"Largest galaxy residual: {wave[peak]:.2f} µm ({residual_values[peak]:.1f} ERR)")
    notes.text(0., 1., '\n'.join(lines), va='top', fontsize=9, linespacing=1.5)
    targeting = spatial.get('targeting', {}) if spatial else (saved_morphology or {}).get('targeting', {})
    target_label = ' — Probably targeted' if targeting.get('probably_targeted') else ''
    exposure = spatial.get('xposure') if spatial else metadata.get('XPOSURE')
    exposure_text = f'{float(exposure):,.1f} s' if exposure is not None else 'unavailable'
    fig.suptitle(f"{path.stem}{target_label}\nXPOSURE={exposure_text}; trace_sig2={metadata['trace_sig2']}; non-flat={metadata.get('non-flat', 'unavailable')}%", fontsize=11)
    fig.savefig(path, dpi=150)
    fig.clear()


def make_source_review(infile, outdir, families, provenance=None, s2d=None,
                       zmin=0., zmax=12., dlog1pz=.002, resolution_cases=('point',),
                       max_nonflat=None, min_significance=10., minimum_coverage=.5,
                       aligned_2d=False, mask_nod_artifacts=True):
    """Write PNG plus reproducible fit diagnostics, preserving input products."""
    from eazy.igm import Inoue14
    infile = Path(infile)
    metadata = read_metadata(infile)
    reason = screen_spectrum(metadata, max_nonflat, min_significance)
    if reason or metadata.get('GRATING', '').upper() != 'PRISM':
        return dict(input=str(infile), status='skipped', reason=reason or 'PRISM LSF only')
    if metadata.get('BUNIT') != 'Jy':
        raise ValueError('Require measured calibrated fnu in Jy')
    if not np.isfinite(zmin + zmax + dlog1pz) or not 0 <= zmin < zmax or dlog1pz <= 0:
        raise ValueError('Require finite 0 <= zmin < zmax and positive step')
    if not resolution_cases or any(c not in PRISM_R for c in resolution_cases):
        raise ValueError('Invalid spectral LSF cases')
    if not 0 < minimum_coverage <= 1:
        raise ValueError('Minimum coverage must be in (0, 1]')
    from nirspec_ninja.fixed_slit.experimental.catalog_paths import fit_mask_path
    mask_file = fit_mask_path(outdir,infile.stem)
    fit_exclusions = FIT_EXCLUSIONS_UM + load_source_fit_masks(mask_file)
    frame = pd.read_csv(infile, comment='#')
    wave, flux, error, edges, usable = prepare_spectrum(frame, fit_exclusions)
    zgrid = np.expm1(np.r_[np.arange(np.log1p(zmin), np.log1p(zmax), dlog1pz), np.log1p(zmax)])
    fits = {}
    for case in resolution_cases:
        r = np.polynomial.polynomial.polyval(wave, PRISM_R[case][metadata['SLTNAME'].upper()])
        response = spectral_response(wave, edges, r)
        for name, templates in families.items():
            individual = name in ('Star', 'Cool dwarf')
            result = scan_family(wave, flux, error, edges, usable, response, templates,
                                 [0.] if individual else zgrid, Inoue14(), individual,
                                 minimum_coverage=minimum_coverage)
            if result['best'] is not None:
                result['best']['resolution'] = case
            if name not in fits:
                fits[name] = result
                fits[name]['cases'] = {case: result['score'].copy()}
            else:
                old = fits[name]
                old['cases'][case] = result['score'].copy()
                improve = np.isfinite(result['score']) & (~np.isfinite(old['score']) | (result['score'] < old['score']))
                for key in ('score', 'bins', 'chi2'):
                    old[key] = np.where(improve, result[key], old[key])
                if result['best'] and (old['best'] is None or result['best']['score'] < old['best']['score']):
                    old['best'] = result['best']
    spatial, spatial_reason = None, 'Supply matching S2D with --s2d-root'
    if s2d:
        try:
            aperture_file = infile.with_name(infile.stem + '_aperture.json')
            aperture_geometry = json.loads(aperture_file.read_text()) if aperture_file.exists() else None
            max_width = max(1., 1.25 * aperture_geometry['intrinsic_fwhm_arcsec']) if aperture_geometry else 1.
            spatial = read_spatial(s2d, frame, metadata, max_width,
                                   mask_nod_artifacts=mask_nod_artifacts)
            spatial['native_wave'] = frame.wave.to_numpy(float)
            if aperture_geometry:
                spatial['aperture'] = aperture_geometry
        except PermissionError:
            spatial_reason = 'Matching S2D is not accessible in this session'
        except FileNotFoundError:
            spatial_reason = 'Matching S2D file is missing'
        except Exception as exc:
            spatial_reason = f'{type(exc).__name__}: {exc}'
    saved_morphology = None
    if spatial is None:
        sidecar = infile.with_name(infile.stem + '_morphology.json')
        if sidecar.exists():
            candidate = json.loads(sidecar.read_text())
            if (candidate.get('status') == 'ok'
                    and 'intrinsic_width_grid_arcsec' in candidate and 'chi2_profile' in candidate):
                saved_morphology = candidate
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    png = outdir / (infile.stem + '_review.png')
    plot_review(png, wave, flux, error, usable, fits, metadata, spatial, spatial_reason,
                minimum_coverage, saved_morphology, aligned_2d=aligned_2d,
                fit_exclusions=fit_exclusions)
    models = pd.DataFrame(dict(wave=wave, fnu=flux, fnu_err=error, usable=usable))
    serial = {}
    for name, result in fits.items():
        best = result['best']
        if best:
            models[name + '_model'] = best['model']
            models[name + '_used'] = best['used']
        serial[name] = dict(z=result['z'].tolist(), bins=result['bins'].tolist(),
                            score=[float(v) if np.isfinite(v) else None for v in result['score']],
                            score_by_lsf={case: [float(v) if np.isfinite(v) else None for v in values]
                                          for case, values in result['cases'].items()},
                            best={k: v for k, v in best.items() if k not in ('model', 'used')} if best else None)
    models.to_csv(png.with_suffix('.csv'), index=False)
    diagnostic = dict(input=str(infile.resolve()), input_sha256=hashlib.sha256(infile.read_bytes()).hexdigest(),
                      s2d=str(Path(s2d).resolve()) if s2d else None, metadata=metadata,
                      s2d_sha256=hashlib.sha256(Path(s2d).read_bytes()).hexdigest() if spatial else None,
                      templates=provenance, settings=dict(zmin=zmin, zmax=zmax, dlog1pz=dlog1pz,
                      resolution_cases=resolution_cases, max_nonflat=max_nonflat,
                      min_significance=min_significance, minimum_coverage=minimum_coverage),
                      fit_exclusions_um=fit_exclusions,
                      source_fit_masks=str(mask_file.resolve()) if mask_file.exists() else None,
                      nod_artifacts=spatial.get('nod_artifacts') if spatial else None,
                      fits=serial, morphology=spatial['extent'] if spatial else saved_morphology,
                      morphology_source='S2D refit' if spatial else 'saved extraction sidecar' if saved_morphology else None,
                      spatial_reason=None if spatial else spatial_reason,
                      targeting=spatial.get('targeting') if spatial else (saved_morphology or {}).get('targeting'),
                      xposure=spatial.get('xposure') if spatial else metadata.get('XPOSURE'),
                      assessment=initial_assessment(flux, error, usable, fits,
                                                    spatial['extent'] if spatial else saved_morphology),
                      interpretation='Human review only; minima of chi2/N with varying coverage, not probabilities')
    png.with_suffix('.json').write_text(json.dumps(diagnostic, indent=2, allow_nan=False) + '\n')
    return dict(input=str(infile.resolve()), status='ok', png=str(png.resolve()), spatial_available=spatial is not None)
