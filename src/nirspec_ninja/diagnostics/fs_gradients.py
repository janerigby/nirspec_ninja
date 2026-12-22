"""Reusable L2/L3 fixed-slit gradient diagnostics; no source detection."""
from pathlib import Path
import json
import csv
import re
import warnings
import numpy as np
from scipy.interpolate import PchipInterpolator, make_smoothing_spline
from astropy.io import fits
from astropy.time import Time
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from nirspec_ninja.subtract_background import fs_background as bg
from nirspec_ninja.fixed_slit.spatial_diagnostics import (
    profile, spatial_flatness, diagnostic_trace, trace_row_mask,
)

# Diagnostic selection is independent of the slits allowed for sky subtraction.
# Left to right in the FOV, matching the finder charts.
GRADIENT_SLITS = ('S200A2', 'S400A1', 'S1600A1', 'S200A1')
SLIT_COLORS = dict(zip(GRADIENT_SLITS, ('tab:blue', 'tab:orange', 'tab:green', 'tab:red')))


DEFAULT_PRISM_SMOOTHING_FRACTION = .02
DEFAULT_H_SMOOTHING_FRACTION = .4
DEFAULT_M_SMOOTHING_FRACTION = .2


def add_smoothing_arguments(parser):
    """Shared LEGGOS options: all scales are fractions of measured span."""
    import argparse
    def fraction(value):
        number = float(value)
        if not np.isfinite(number) or not 0 < number <= 1:
            raise argparse.ArgumentTypeError('smoothing must be a fraction in (0, 1]')
        return number
    for option, default, label in [('--prism-smoothing', DEFAULT_PRISM_SMOOTHING_FRACTION, 'PRISM'),
                                    ('--Hsmoothing', DEFAULT_H_SMOOTHING_FRACTION, 'H-grating'),
                                    ('--Msmoothing', DEFAULT_M_SMOOTHING_FRACTION, 'M-grating')]:
        parser.add_argument(option, type=fraction, default=default, metavar='FRACTION',
                            help=label + ' smoothing fraction of measured wavelength span (default: %(default)s)')


def good_slit_mark(mark):
    return mark is True or mark == -1


def create_bkg_override(path, object_name, gratings):
    """Create an all-use starter once; never overwrite previous user choices."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        with path.open('x') as handle:
            handle.write('# Starter evaluations: review the slit diagnostics before using as sky.\n'
                         '# 1 = use with trace masking; 0 = DO NOT USE; -1 = use whole valid slit.\n')
            handle.write('target grating ' + ' '.join(GRADIENT_SLITS) + '\n')
            for grating in sorted(set(gratings)):
                handle.write(f'{object_name} {grating} 1 1 1 1\n')
    except FileExistsError:
        return False
    return True


def resolve_bkg_override(fs_root, output_dir, object_name, gratings):
    """Prefer local choices, then the object's shared override; never overwrite."""
    root = Path(fs_root)
    local = Path(output_dir) / 'FS_bkg_override.txt'
    if local.is_file():
        return local
    # Pointing folders share the existing reviewed object table unless a local
    # table explicitly overrides it. Read it directly so later edits propagate.
    if root.parent.name == 'pointings':
        shared = root.parent.parent / 'diagnostics' / 'FS_bkg_override.txt'
        if shared.is_file():
            return shared
    create_bkg_override(local, object_name, gratings)
    return local


def read_bkg_override(path, target, grating=None, fallback_target=None):
    """Read target/grating/slit 0/1 evaluations (also accepts legacy target-only tables).

    Target matching ignores case and periods (Cosmic.eye == COSMIC.EYE).
    Missing targets/slit columns remain unmarked; malformed tables fail loudly.
    """
    if path is None:
        return {}, ''
    normalize = lambda value: value.casefold().replace('.', '')
    exact_target = normalize(target)
    base_target = normalize(re.sub(r'[-_.]?IFU[-_.]?POS\d+$', '', target, flags=re.IGNORECASE))
    header = None
    selected = None
    fallback = None
    seen = set()
    with Path(path).expanduser().open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split('#', 1)[0].split()
            if not fields:
                continue
            if header is None:
                header = fields
                if header[0].casefold() != 'target':
                    raise ValueError(f'{path}:{number}: expected target table header')
                by_grating = len(header) > 1 and header[1].casefold() == 'grating'
                offset = 2 if by_grating else 1
                if by_grating and grating is None:
                    raise ValueError(f'{path}: grating is required for this table')
                columns = header[offset:-1] if header[-1].casefold() == 'notes' else header[offset:]
                if not columns or len(set(columns)) != len(columns) or any(
                        name not in GRADIENT_SLITS for name in columns):
                    raise ValueError(f'{path}:{number}: invalid slit columns')
                continue
            count = len(columns)
            if len(fields) < count + offset or any(value not in ('-1', '0', '1') for value in fields[offset:count + offset]):
                raise ValueError(f'{path}:{number}: each slit must be marked -1, 0 or 1')
            key = (normalize(fields[0]), fields[1].casefold() if by_grating else None)
            if key in seen:
                raise ValueError(f'{path}:{number}: duplicate target/grating {key}')
            seen.add(key)
            if not by_grating or key[1] == str(grating).casefold():
                evaluation = (dict(zip(columns, (-1 if value == '-1' else value == '1'
                                                for value in fields[offset:count + offset]))),
                              ' '.join(fields[count + offset:]))
                if key[0] == exact_target:
                    selected = evaluation
                elif key[0] == base_target:
                    fallback = evaluation
    if header is None:
        raise ValueError(f'{path}: empty background override table')
    if selected is not None:
        return selected
    if fallback is not None:
        return fallback
    if fallback_target is not None and normalize(fallback_target) != exact_target:
        return read_bkg_override(path, fallback_target, grating=grating)
    return {}, ''



def median_good_profiles(profiles, marks):
    """Median across good slits, then across normalized rows: a constant sky level."""
    good = [(name, x, values) for name, x, values in profiles if good_slit_mark(marks.get(name))]
    grid = np.linspace(0, 1, 101)
    if not good:
        return grid, None, []
    sampled = []
    for name, x, values in good:
        finite = np.isfinite(x) & np.isfinite(values)
        if finite.sum() >= 2:
            sampled.append((name, interpolate_valid_runs(x, values, grid)))
    if not sampled:
        return grid, None, []
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        row_median = np.nanmedian([values for _, values in sampled], axis=0)
        median = np.full(grid.shape, np.nanmedian(row_median))
        median[~np.isfinite(row_median)] = np.nan
    return grid, median, [name for name, _ in sampled]




def interpolate_valid_runs(wave, values, grid):
    """Interpolate contiguous valid runs without bridging masked spectral gaps."""
    result = np.full(grid.shape, np.nan)
    indices = np.flatnonzero(np.isfinite(wave) & np.isfinite(values))
    for run in np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1):
        if not len(run):
            continue
        order = np.argsort(wave[run])
        x, index = np.unique(wave[run][order], return_index=True)
        y = values[run][order][index]
        if len(x) < 2:
            selected = np.isclose(grid, x[0], rtol=0, atol=1e-12)
            result[selected] = y[0]
        else:
            selected = (grid >= x[0]) & (grid <= x[-1])
            result[selected] = np.interp(grid[selected], x, y)
    return result


def spatial_median_spectrum(slit, extra_excluded_rows=None):
    """Align usable S2D rows in wavelength, then take their spatial median."""
    good, excluded = bg.spatial_pixel_mask(slit)
    if extra_excluded_rows is not None:
        excluded |= np.asarray(extra_excluded_rows, dtype=bool)
    rows = np.flatnonzero(~excluded)
    if not len(rows):
        raise ValueError('No usable spatial rows for spectrum')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        grid = np.nanmedian(slit.wavelength[rows], axis=0)
        grid = np.unique(grid[np.isfinite(grid)])
        aligned = [interpolate_valid_runs(slit.wavelength[row],
                   np.where(good[row], slit.brightness[row], np.nan), grid) for row in rows]
        values = np.nanmedian(aligned, axis=0)
    if not np.any(np.isfinite(values)):
        raise ValueError('No usable spectrum')
    return grid, values


def spatial_pixel_counts(slit, grid, extra_excluded_rows=None):
    """Count valid spatial rows contributing at each output wavelength."""
    good, excluded = bg.spatial_pixel_mask(slit)
    if extra_excluded_rows is not None:
        excluded |= np.asarray(extra_excluded_rows, dtype=bool)
    counts = np.zeros(len(grid), dtype=int)
    for row in np.flatnonzero(~excluded):
        values = np.where(good[row], slit.brightness[row], np.nan)
        counts += np.isfinite(interpolate_valid_runs(slit.wavelength[row], values, grid))
    return counts


def combined_median_spectrum(spectra):
    """Equal weights among available slits over their union of coverage.

    Keep the coarsest input grid internally and retain other inputs' samples
    beyond its endpoints. Missing data never supply interpolation constraints.
    """
    if not spectra:
        return np.array([]), np.array([])
    reference = max(spectra, key=lambda item: np.median(np.diff(item[1])))
    lo = min(wave[np.isfinite(values)].min() for _, wave, values in spectra)
    hi = max(wave[np.isfinite(values)].max() for _, wave, values in spectra)
    reference_grid = reference[1][np.isfinite(reference[1])]
    extensions = [wave[np.isfinite(wave) & ((wave < reference_grid.min()) |
                                          (wave > reference_grid.max()))]
                  for _, wave, _ in spectra]
    grid = np.unique(np.concatenate([reference_grid, *extensions]))
    grid = grid[(grid >= lo) & (grid <= hi)]
    aligned = np.array([interpolate_valid_runs(wave, values, grid) for _, wave, values in spectra])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        median = np.nanmedian(aligned, axis=0)
    return grid, median


def interpolate_background_gaps(wave, values):
    """Fill interior display gaps with shape-preserving cubic interpolation."""
    finite = np.isfinite(wave) & np.isfinite(values)
    filled = values.copy()
    interpolated = np.zeros(values.shape, dtype=bool)
    if finite.sum() < 2:
        return filled, interpolated
    x, y = wave[finite], values[finite]
    interpolated = np.isfinite(wave) & ~np.isfinite(values) & (wave > x.min()) & (wave < x.max())
    filled[interpolated] = PchipInterpolator(x, y, extrapolate=False)(wave[interpolated])
    return filled, interpolated


def background_smoothing_scale(wave, values, fraction=.2):
    """Resolve a smoothing scale from the measured spectrum's wavelength span."""
    if not np.isfinite(fraction) or not 0 < fraction <= 1:
        raise ValueError('Smoothing fraction must be finite and in (0, 1]')
    finite = np.isfinite(wave) & np.isfinite(values)
    if finite.sum() < 2:
        return None
    span = float(np.ptp(wave[finite]))
    return fraction * span if span > 0 else None


def background_smoothing_for_grating(grating, wave, values, *,
        prism_smoothing_fraction=DEFAULT_PRISM_SMOOTHING_FRACTION,
        high_smoothing_fraction=DEFAULT_H_SMOOTHING_FRACTION,
        medium_smoothing_fraction=DEFAULT_M_SMOOTHING_FRACTION,
        grating_smoothing_um=None, grating_smoothing_fraction=None):
    """Resolve PRISM/H/M fractions of measured span; retain legacy grating overrides."""
    for name, value in [('grating', grating_smoothing_um)]:
        if value is not None and (not np.isfinite(value) or value <= 0):
            raise ValueError(f'{name} smoothing must be positive and finite')
    for name, value in [('H', high_smoothing_fraction), ('M', medium_smoothing_fraction)]:
        if not np.isfinite(value) or not 0 < value <= 1:
            raise ValueError(f'{name} smoothing fraction must be in (0, 1]')
    grating = str(grating).upper()
    if grating == 'PRISM':
        return None if prism_smoothing_fraction is None else background_smoothing_scale(wave, values, prism_smoothing_fraction)
    if grating.endswith('H'):
        fraction = high_smoothing_fraction
    elif grating.endswith('M'):
        fraction = medium_smoothing_fraction
    else:
        raise ValueError(f'Unknown NIRSpec spectral configuration: {grating}')
    fraction = grating_smoothing_fraction if grating_smoothing_fraction is not None else fraction
    return grating_smoothing_um if grating_smoothing_um is not None else background_smoothing_scale(wave, values, fraction)


def smooth_background_spline(wave, values, scale_um=.5, *, return_model=False):
    """Robust, wavelength-based continuum fit across measured chips and gaps.

    Median bins of approximately scale/5 suppress spikes. Equal-width bins
    partition the measured span, including its final pixel, so a short leftover
    edge bin cannot become an independent spline anchor.
    A curvature-penalized cubic spline
    uses a ~scale half-response period; Huber reweighting reduces anchor outliers.
    Missing pixels supply no fit constraints. Never extrapolate beyond coverage.
    return_model also returns the interpolator for endpoint derivatives.
    """
    if not np.isfinite(scale_um) or scale_um <= 0:
        raise ValueError('Grating smoothing scale must be positive and finite')
    finite = np.isfinite(wave) & np.isfinite(values)
    fitted = np.full(values.shape, np.nan)
    gaps = np.zeros(values.shape, dtype=bool)
    if finite.sum() < 2:
        return (fitted, gaps, None) if return_model else (fitted, gaps)
    x, y = wave[finite], values[finite]
    # Balance bin widths over the entire span rather than leaving a partial
    # final bin. In particular, an exact multiple of scale/5 used to put the
    # final pixel alone in a new bin with the weight of a full median bin.
    span = np.ptp(x)
    n_bins = max(1, int(np.ceil(np.nextafter(span / (scale_um / 5), -np.inf))))
    edges = np.linspace(x.min(), x.max(), n_bins + 1)
    bins = np.clip(np.searchsorted(edges, x, side='right') - 1, 0, n_bins - 1)
    ids = np.unique(bins)
    anchors_x = np.array([np.median(x[bins == index]) for index in ids])
    anchors_y = np.array([np.median(y[bins == index]) for index in ids])
    covered = np.isfinite(wave) & (wave >= x.min()) & (wave <= x.max())
    if len(anchors_x) < 5:
        spline = PchipInterpolator(x, y, extrapolate=False)
        fitted[covered] = spline(wave[covered])
    else:
        spacing = np.median(np.diff(anchors_x))
        penalty = (scale_um / (2 * np.pi))**4 / spacing
        weights = np.ones(len(anchors_x))
        for _ in range(4):
            spline = make_smoothing_spline(anchors_x, anchors_y, w=weights, lam=penalty)
            residual = anchors_y - spline(anchors_x)
            scatter = max(1.4826 * np.median(np.abs(residual - np.median(residual))),
                          1e-8 * max(np.median(np.abs(anchors_y)), 1e-6))
            weights = np.minimum(1., 1.5 * scatter / np.maximum(np.abs(residual), scatter * 1e-8))
        fitted[covered] = spline(wave[covered])
    gaps = covered & ~finite
    return (fitted, gaps, spline) if return_model else (fitted, gaps)


# Microns; CRDS jwst_nirspec_wavelengthrange_0008.asdf. These reference
# limits are a display assumption, not measured coverage of an IFU cube.
CRDS_BACKGROUND_DISPLAY_RANGES = {
    ('PRISM', 'CLEAR'): (.6, 5.3),
    ('G140H', 'F070LP'): (.7, 1.27),
    ('G140M', 'F070LP'): (.7, 1.27),
    ('G140H', 'F100LP'): (.97, 1.89),
    ('G140M', 'F100LP'): (.97, 1.89),
    ('G235H', 'F170LP'): (1.66, 3.17),
    ('G235M', 'F170LP'): (1.66, 3.17),
    ('G395H', 'F290LP'): (2.87, 5.27),
    ('G395M', 'F290LP'): (2.87, 5.27),
}


def plot_background_extrapolation(axis, grating, filt, wave, values, model):
    """Draw endpoint tangents to assumed CRDS limits; do not change saved sky.

    Return the plotted brightness values for the caller's y-axis scaling.
    With smoothing disabled there is no fitted continuum to extend.
    """
    limits = CRDS_BACKGROUND_DISPLAY_RANGES.get((str(grating).upper(), str(filt).upper()))
    finite = np.isfinite(wave) & np.isfinite(values)
    if limits is None or model is None or finite.sum() < 2:
        return np.array([])
    x = wave[finite]
    spacing = np.median(np.diff(x))
    derivative = model.derivative()
    extensions = []
    for endpoint, limit, needed in ((x.min(), limits[0], limits[0] < x.min()),
                                    (x.max(), limits[1], limits[1] > x.max())):
        if not needed:
            continue
        grid = np.linspace(endpoint, limit, max(2, int(np.ceil(abs(limit - endpoint) / spacing)) + 1))
        brightness = model(endpoint) + derivative(endpoint) * (grid - endpoint)
        axis.plot(grid, brightness, color='black', ls='--', lw=2, zorder=5,
                  label='Extrapolated background' if not extensions else None)
        extensions.append(brightness)
    return np.concatenate(extensions) if extensions else np.array([])


def predicted_jbt_background(header, cache_dir, models):
    """JBT total at the target and UTC observation midpoint, Jan 1 = day 0."""
    ra, dec = float(header['TARG_RA']), float(header['TARG_DEC'])
    if 'EXPMID' in header:
        midpoint = Time(float(header['EXPMID']), format='mjd', scale='utc')
    elif 'EXPSTART' in header and 'EXPEND' in header:
        midpoint = Time((float(header['EXPSTART']) + float(header['EXPEND'])) / 2,
                        format='mjd', scale='utc')
    else:
        midpoint = Time(header['DATE-OBS'] + 'T' + header.get('TIME-OBS', '00:00:00'), scale='utc')
    day = midpoint.to_datetime().timetuple().tm_yday - 1
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache = cache_dir / f'jbt_{ra:.8f}_{dec:.8f}_day{day:03d}.npz'
    if cache.exists():
        with np.load(cache, allow_pickle=False) as saved:
            wave, total = saved['wave'].copy(), saved['total'].copy()
            version = str(saved['version'].item())
    else:
        from jwst_backgrounds import jbt
        key = (ra, dec)
        if key not in models:
            models[key] = jbt.background(ra, dec, 2.0)
        model = models[key]
        matching = np.flatnonzero(np.asarray(model.bkg_data['calendar']) == day)
        if not matching.size:
            raise ValueError(f'Observation day {day} (Jan 1=0) unavailable in JBT')
        wave = np.asarray(model.bkg_data['wave_array'], dtype=float)
        total = np.asarray(model.bkg_data['total_bg'][matching[0]], dtype=float)
        version = str(model.cache_version)
        np.savez(cache, wave=wave, total=total, version=version)
    return wave, total, dict(ra_deg=ra, dec_deg=dec, observation_midpoint_utc=midpoint.isot,
                             day_zero_based=day, cache_version=version, cache_file=str(cache),
                             units='MJy/sr', status='ok')






def make_fs_gradient_report(fs_root, output_dir, target, jbt_background=True,
                            include_l2=False, detect_traces=True,
                            grating_smoothing_um=None, prism_smoothing_fraction=DEFAULT_PRISM_SMOOTHING_FRACTION,
                            grating_smoothing_fraction=None, full_yrange=False,
                            high_smoothing_fraction=DEFAULT_H_SMOOTHING_FRACTION,
                            medium_smoothing_fraction=DEFAULT_M_SMOOTHING_FRACTION):
    """Plot calibrated slits and save the smoothed candidate sky.

    H gratings default to 40% and M gratings to 20% of the measured span.
    The legacy grating_smoothing_fraction and grating_smoothing_um Python
    arguments override these choices. PRISM defaults to 2% of its span. Pass
    prism_smoothing_fraction=None to disable PRISM smoothing. The fitted median
    is also saved for subtraction; individual spectra remain unsmoothed.
    full_yrange includes rejected L3 profiles in the shared slit-panel y-range
    without changing which slits contribute to the background.
    """
    group_reference = Path(fs_root) / 'background_group.json'
    if group_reference.exists():
        from nirspec_ninja.pipeline.fs_background_groups import fit_background_group
        root = Path(fs_root).parent.parent
        identifier = json.loads(group_reference.read_text())['background_group_id']
        from nirspec_ninja.subtract_background.paths import fs_background_root
        group = json.loads((fs_background_root(root, existing=True) / identifier / 'members.json').read_text())
        return fit_background_group(root, group, jbt_background=jbt_background,
            include_l2=include_l2, detect_traces=detect_traces, full_yrange=full_yrange,
            grating_smoothing_um=grating_smoothing_um,
            high_smoothing_fraction=high_smoothing_fraction, medium_smoothing_fraction=medium_smoothing_fraction,
            grating_smoothing_fraction=grating_smoothing_fraction,
            prism_smoothing_fraction=prism_smoothing_fraction)
    if grating_smoothing_fraction is not None and (not np.isfinite(grating_smoothing_fraction) or not 0 < grating_smoothing_fraction <= 1):
        raise ValueError('Grating smoothing fraction must be finite and in (0, 1]')
    if prism_smoothing_fraction is not None and (
            not np.isfinite(prism_smoothing_fraction) or not 0 < prism_smoothing_fraction <= 1):
        raise ValueError('PRISM smoothing fraction must be in (0, 1]')
    selections = {}
    def reduction_name():
        root = Path(fs_root)
        return root.parent.parent.parent.name if root.parent.name == 'pointings' else root.parent.name
    def selection(grating):
        key = str(grating).upper()
        if key not in selections:
            selections[key] = read_bkg_override(override_path, reduction_name(), grating=key,
                                                  fallback_target=target)
            marks, _ = selections[key]
            if override_path is not None:
                good_names = [name for name in GRADIENT_SLITS if good_slit_mark(marks.get(name))]
                bad_names = [name for name in GRADIENT_SLITS if marks.get(name) is False]
                print(f'Background override selection {reduction_name()}/{key}: good={good_names}, DO NOT USE={bad_names}', flush=True)
        return selections[key]
    ROOT, OUT = Path(fs_root), Path(output_dir)
    OUT.mkdir(parents=True, exist_ok=True)
    l2 = {}
    for filename in sorted(ROOT.glob('L2b/*_s2d.fits')) if include_l2 else []:
        header = fits.getheader(filename)
        for slit in bg.read_slit_pixels(filename):
            if slit.name in GRADIENT_SLITS:
                if not slit.calibrated:
                    raise ValueError(f'Expected MJy/sr brightness in {filename}, {slit.name}')
                key = (header['GRATING'], header['FILTER'], slit.name)
                try:
                    measured = profile(slit)
                except ValueError as error:
                    print(f'Gradient diagnostic skipped {filename.name}/{slit.name}: {error}')
                    continue
                l2.setdefault(key, []).append((filename, measured))
    all_candidates = sorted(p for p in ROOT.glob(f'L3/Level3_{target.replace(".", "")}_FS_*_s2d.fits')
                            if any('_' + n.lower() + '_' in p.name for n in GRADIENT_SLITS))
    records = []
    candidates = all_candidates
    if not all_candidates:
        (OUT / 'gradient_summary.json').write_text(json.dumps(records, indent=2) + '\n')
        print(f'No eligible L3 S2Ds for {target}: no gradient plot produced')
        return None
    override_path = resolve_bkg_override(ROOT, OUT, reduction_name(),
                                         [fits.getheader(p)['GRATING'] for p in all_candidates])
    print(f'Using background override table: {override_path.resolve()}', flush=True)
    print('Review FS_bkg_override.txt; edit 1/0/-1 choices and rerun with '
          'python -m nirspec_ninja.diagnostics.rerun_leggos_gradients.', flush=True)
    # Read bad L3 profiles too, solely for the de-emphasized comparison overlay.
    comparisons = {}
    background_comparisons = {}
    spectra_by_configuration = {}
    traces = {}
    for filename in all_candidates:
        header = fits.getheader(filename)
        marks, human_notes = selection(header['GRATING'])
        slit = next(bg.read_slit_pixels(filename))
        if not slit.calibrated:
            continue
        try:
            x, _, values, _ = profile(slit)
        except ValueError:
            continue
        comparisons.setdefault((header['GRATING'], header['FILTER']), []).append((slit.name, x, values))
        trace = diagnostic_trace(slit) if detect_traces else dict(status='disabled', detected=False)
        override = marks.get(slit.name) == -1
        trace['whole_slit_override'] = override
        mask = np.zeros(slit.brightness.shape[0], dtype=bool) if override else trace_row_mask(trace, slit.brightness.shape[0])
        trace['masked_source_rows'] = np.flatnonzero(mask).tolist()
        traces[filename] = trace
        _, excluded = bg.spatial_pixel_mask(slit)
        usable = np.flatnonzero(~excluded)
        masked_values = values.copy()
        masked_values[mask[usable[0]:usable[-1] + 1]] = np.nan
        background_comparisons.setdefault((header['GRATING'], header['FILTER']), []).append(
            (slit.name, x, masked_values))
        if good_slit_mark(marks.get(slit.name)):
            try:
                wave, spectrum = spatial_median_spectrum(slit, extra_excluded_rows=mask)
            except ValueError as error:
                print(f'Spectrum diagnostic skipped {filename.name}: {error}')
            else:
                spectra_by_configuration.setdefault((header['GRATING'], header['FILTER']), []).append(
                    (slit.name, wave, spectrum))
    n_panels = len(candidates) + len(comparisons)
    if not n_panels:
        (OUT / 'gradient_summary.json').write_text(json.dumps(records, indent=2) + '\n')
        return None
    files_by_configuration = {}
    for filename in candidates:
        header = fits.getheader(filename)
        marks, human_notes = selection(header['GRATING'])
        configuration = (header['GRATING'], header['FILTER'])
        files_by_configuration.setdefault(configuration, []).append(filename)
    configurations = sorted(set(comparisons) | set(files_by_configuration))
    nrows = len(configurations)
    ncols = max((len(files) for files in files_by_configuration.values()), default=0) + 2
    figure = Figure(figsize=(4.7 * ncols, 4 * nrows))
    FigureCanvasAgg(figure)
    axes = figure.subplots(nrows, ncols, squeeze=False)
    slit_axes = {}
    comparison_axes = {}
    for row, configuration in enumerate(configurations):
        files = files_by_configuration.get(configuration, [])
        files = sorted(files, key=lambda filename: next(
            index for index, name in enumerate(GRADIENT_SLITS)
            if '_' + name.lower() + '_' in filename.name))
        for column, filename in enumerate(files):
            slit_axes[filename] = axes[row, column]
        for column in range(len(files), ncols - 2):
            axes[row, column].set_visible(False)
        comparison_axes[configuration] = axes[row, -2]
        if configuration not in comparisons:
            axes[row, -2].set_visible(False)
    axes_by_configuration = {}
    orange_by_configuration = {}
    for filename in candidates:
        axis = slit_axes[filename]
        header = fits.getheader(filename)
        marks, human_notes = selection(header['GRATING'])
        slit = next(bg.read_slit_pixels(filename))
        if not slit.calibrated:
            raise ValueError(f'Expected MJy/sr brightness in {filename}, {slit.name}')
        key = (header['GRATING'], header['FILTER'], slit.name)
        try:
            fraction, full, matched, interval = profile(slit)
        except ValueError as error:
            axis.set(title='/'.join(key))
            axis.text(.5, .5, str(error), ha='center', transform=axis.transAxes)
            records.append(dict(file=str(filename), status='skipped', reason=str(error)))
            continue
        upstream = []
        for index, (source, (x, _, values, wave_range)) in enumerate(l2.get(key, [])):
            axis.plot(x, values, color='gray', alpha=.35, lw=.8,
                      label='L2 exposures: common wavelength range' if index == 0 else None)
            upstream.append(dict(file=str(source), range_um=wave_range,
                                 end_difference=float(np.nanmedian(values[x >= .75]) - np.nanmedian(values[x <= .25]))))
        bad = marks.get(slit.name) is False
        axis.plot(fraction, matched, color=SLIT_COLORS[slit.name],
                  ls='--' if bad else '-',
                  label='L3: common wavelength range')
        override = marks.get(slit.name) == -1
        human_mark = 'bad' if bad else ('whole_slit' if override else ('good' if good_slit_mark(marks.get(slit.name)) else 'unmarked'))
        title = '/'.join(key) + (' — DO NOT USE' if bad else '')
        if bad:
            axis.set_facecolor('#fff0f0')
            axis.title.set_color('crimson')
            for spine in axis.spines.values():
                spine.set_edgecolor('crimson')
        trace = traces.get(filename, dict(status='unavailable', detected=False))
        metric_values = next(values for name, _, values in background_comparisons[key[:2]]
                             if name == slit.name)
        flatness = spatial_flatness(fraction, metric_values)
        flatness['trace_masked'] = bool(trace.get('detected')) and not override
        score = flatness.get('fractional_departure')
        text = f'Spatial non-flatness: {100 * score:.1f}%' if score is not None else 'Spatial non-flatness: undefined'
        # Keep the score outside the data/legend area; put it on its own
        # line below the spatial-coordinate label.
        if trace['detected']:
            # Both axes use a linear transform of original S2D row numbers,
            # including missing rows; trace coordinates are never compressed.
            _, excluded = bg.spatial_pixel_mask(slit)
            rows = np.flatnonzero(~excluded)
            origin, span = rows[0], rows[-1] - rows[0]
            center = (trace['center'] - origin) / span
            lower, upper = [(bound - origin) / span for bound in trace.get('bounds_mask_rows', trace['bounds_flux_rows'])]
            axis.axvline(center, color='tab:green', ls=':', lw=1.8,
                         label=f"Trace center ({trace['significance']:.1f}σ)")
            if not override:
                axis.axvspan(lower, upper, color='tab:green', alpha=.18,
                             label='Mask: ±3 Gaussian σ + 2 rows/side')
            else:
                title += ' — whole slit override'
        elif detect_traces and trace['status'] != 'ok':
            title += '\nTrace fit failed'
        axis.set(title=title, xlabel='Linear spatial row fraction\n' + text,
                 ylabel='Median surface brightness [MJy/sr]')
        axis.xaxis.label.set_fontsize(12)
        axis.xaxis.label.set_fontweight('normal')
        axis.set_xlim(0, 1)
        axis.legend(fontsize=7)
        # By default, rejected profiles do not determine the shared stretch.
        axes_by_configuration.setdefault(key[:2], []).append(axis)
        if full_yrange or not bad:
            orange_by_configuration.setdefault(key[:2], []).append(matched[np.isfinite(matched)])
        records.append(dict(file=str(filename), range_um=interval,
                            grating=key[0], filter=key[1], slit=key[2],
                            human_mark=human_mark, human_notes=human_notes,
                            excluded_from_background=bad, spatial_flatness=flatness,
                            trace=trace,
                            l3_end_difference=float(np.nanmedian(matched[fraction >= .75]) - np.nanmedian(matched[fraction <= .25])),
                            l2=upstream))
    comparison_records = []
    for configuration, profiles in sorted(comparisons.items()):
        marks, human_notes = selection(configuration[0])
        axis = comparison_axes[configuration]
        profiles = sorted(background_comparisons[configuration], key=lambda item: GRADIENT_SLITS.index(item[0]))
        grid, median, good_names = median_good_profiles(background_comparisons[configuration], marks)
        for name, x, values in profiles:
            if good_slit_mark(marks.get(name)):
                axis.plot(x, values, color=SLIT_COLORS[name], lw=1.2, label=name)
            elif marks.get(name) is False:
                axis.plot(x, values, color=SLIT_COLORS[name], alpha=.25, lw=.8, ls='--',
                          label=f'{name}: DO NOT USE', zorder=1)
        if median is not None:
            label = 'Median bkg (traces masked)' if detect_traces else 'Median bkg'
            axis.plot(grid, median, color='black', lw=2.5, label=label, zorder=5)
            # Only explicitly good slits determine the comparison stretch.
            good_values = np.concatenate([values[np.isfinite(values)] for name, _, values in profiles
                                          if name in good_names])
            lower, upper = float(good_values.min()), float(good_values.max())
            padding = .05 * (upper - lower) if upper > lower else max(abs(lower) * .05, 1e-6)
            axis.set_ylim(lower - padding, upper + padding)
        else:
            marked_good = [name for name in GRADIENT_SLITS if good_slit_mark(marks.get(name))]
            message = ('No matching good slit evaluations\nCheck target/grating in FS_bkg_override.txt'
                       if not marked_good else 'Good slits have insufficient usable rows\nafter pixel/trace masking')
            axis.text(.5, .5, message, ha='center', transform=axis.transAxes)
        axis.set(title='/'.join(configuration) + ': median bkg',
                 xlabel='Linear spatial row fraction',
                 ylabel='Median surface brightness [MJy/sr]')
        handles, _ = axis.get_legend_handles_labels()
        if handles:
            axis.legend(fontsize=7)
        comparison_records.append(dict(configuration=list(configuration), good_slits=good_names,
                                       marked_good_slits=[name for name in GRADIENT_SLITS if good_slit_mark(marks.get(name))],
                                       remaining_spatial_rows={name: int(np.isfinite(values).sum())
                                                               for name, _, values in profiles},
                                       sky_level=None if median is None else float(np.nanmedian(median)),
                                       fraction=grid.tolist(),
                                       median_good=None if median is None else
                                       [float(v) if np.isfinite(v) else None for v in median],
                                       note='Median across good slits, then across normalized spatial rows. '
                                            'Regions within ±3 fitted Gaussian sigma plus two whole rows per side are excluded. '
                                            'Equal slit weights; interpolated normalized rows, not sky registration. '
                                            'Each slit uses its own common wavelength interval.'))
    jbt_models = {}
    jbt_records = []
    for row, configuration in enumerate(configurations):
        axis = axes[row, -1]
        plotted_jbt = np.array([])
        spectra = sorted(spectra_by_configuration.get(configuration, []),
                         key=lambda item: GRADIENT_SLITS.index(item[0]))
        is_grating = configuration[0].upper() != 'PRISM'
        for name, wave, values in spectra:
            axis.plot(wave, values, color=SLIT_COLORS[name], lw=.5, alpha=.4, label=name, zorder=2)
        wave, median = combined_median_spectrum(spectra)
        smoothing_um = background_smoothing_for_grating(configuration[0], wave, median,
            prism_smoothing_fraction=prism_smoothing_fraction, high_smoothing_fraction=high_smoothing_fraction,
            medium_smoothing_fraction=medium_smoothing_fraction, grating_smoothing_um=grating_smoothing_um,
            grating_smoothing_fraction=grating_smoothing_fraction)
        if len(wave) and np.any(np.isfinite(median)):
            background_model = None
            if smoothing_um is not None:
                filled, interpolated, background_model = smooth_background_spline(
                    wave, median, smoothing_um, return_model=True)
                displayed = np.where(np.isfinite(median), filled, np.nan)
            else:
                displayed = median
                filled, interpolated = interpolate_background_gaps(wave, displayed)
            label = 'Median bkg (traces masked)' if detect_traces else 'Median bkg'
            np.savetxt(OUT / ('_'.join(configuration) + '_median_bkg.csv'),
                       np.column_stack((wave, median)), delimiter=',',
                       header='wavelength_um,median_bkg_MJy_sr', comments='')
            spectrum_path = OUT / ('_'.join(configuration) + '_smoothed_bkg.csv')
            np.savetxt(spectrum_path, np.column_stack((wave, filled, interpolated.astype(int))),
                       delimiter=',', header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
            spectrum_path.with_suffix('.json').write_text(json.dumps(dict(
                object_directory=reduction_name(), product_target=target,
                grating=configuration[0], filter=configuration[1], units='MJy/sr',
                wavelength_units='micron', contributing_slits=[name for name, _, _ in spectra],
                smoothing='robust cubic spline' if smoothing_um is not None else 'PRISM unchanged; PCHIP gap interpolation',
                grating_smoothing_um=smoothing_um if is_grating else None,
                high_smoothing_fraction=high_smoothing_fraction, medium_smoothing_fraction=medium_smoothing_fraction,
                grating_smoothing_fraction=(grating_smoothing_fraction if grating_smoothing_fraction is not None else
                    high_smoothing_fraction if configuration[0].upper().endswith('H') else medium_smoothing_fraction)
                    if is_grating and grating_smoothing_um is None else None,
                prism_smoothing_fraction=prism_smoothing_fraction if not is_grating else None,
                smoothing_um=smoothing_um,
                background_override_table=None if override_path is None else str(Path(override_path).expanduser().resolve()),
                interpolated_bins=int(interpolated.sum()), uncertainty='not estimated for fitted continuum'),
                indent=2) + '\n')
        else:
            # A rerun with no usable sky must not leave an old spectrum available
            # for subtraction under the current selection.
            stale = OUT / ('_'.join(configuration) + '_smoothed_bkg.csv')
            if stale.exists():
                stale.replace(stale.with_suffix('.csv.unavailable'))
            stale.with_suffix('.json').write_text(json.dumps(dict(status='unavailable',
                grating=configuration[0], filter=configuration[1], reason='No common good-slit spectrum'), indent=2) + '\n')
            axis.text(.5, .5, 'No usable good-slit spectrum', ha='center', transform=axis.transAxes)
        if jbt_background:
            try:
                # All slit products in a configuration share the L3 observation metadata.
                source = next(filename for filename in all_candidates
                              if (fits.getheader(filename)['GRATING'], fits.getheader(filename)['FILTER']) == configuration)
                predicted_wave, predicted_total, provenance = predicted_jbt_background(
                    fits.getheader(source), ROOT / 'diagnostics' / 'jbt_cache', jbt_models)
                # Crop the model to plotted FS coverage so JBT's mid-IR tail
                # cannot expand the axes and hide the NIRSpec spectra.
                if spectra:
                    lo = min(x.min() for _, x, _ in spectra)
                    hi = max(x.max() for _, x, _ in spectra)
                    keep = (predicted_wave >= lo) & (predicted_wave <= hi)
                    plotted_jbt = predicted_total[keep]
                    axis.plot(predicted_wave[keep], predicted_total[keep], color='purple',
                              ls='--', lw=.5, label='JBT predicted total', zorder=2)
                provenance.update(configuration=list(configuration), input=str(source))
                jbt_records.append(provenance)
            except Exception as error:
                print(f'JBT prediction unavailable for {configuration}: {error}')
                axis.text(.02, .02, 'JBT unavailable (see jbt_predictions.json)', fontsize=7,
                          transform=axis.transAxes)
                jbt_records.append(dict(configuration=list(configuration), status='unavailable', reason=str(error)))
        # Draw the fitted background last, above both slit and JBT spectra.
        if len(wave) and np.any(np.isfinite(median)):
            axis.plot(wave, displayed, color='black', lw=1.2, label=label, zorder=5)
            extrapolated = plot_background_extrapolation(
                axis, *configuration, wave, filled, background_model)
            # Include the adjoining valid endpoints in each dashed segment.
            gap_indices = np.flatnonzero(interpolated)
            for index, run in enumerate(np.split(gap_indices, np.flatnonzero(np.diff(gap_indices) > 1) + 1)):
                if not run.size:
                    continue
                segment = slice(max(0, run[0] - 1), min(len(wave), run[-1] + 2))
                axis.plot(wave[segment], filled[segment], color='black', lw=1.2, ls='--',
                          label='Interpolated gap' if index == 0 else None, zorder=5)
            # Scale to the black curve, including gap estimates, rather than
            # outliers in individual slits or the predicted JBT background.
            finite_background = np.concatenate((filled[np.isfinite(filled)], extrapolated))
            if finite_background.size:
                lower, upper = float(finite_background.min()), float(finite_background.max())
                padding = .05 * (upper - lower) if upper > lower else max(abs(lower) * .05, 1e-6)
                axis.set_ylim(0, max(upper + padding, 1e-6))
        # Keep a zero baseline even when no combined background is available.
        axis.set_ylim(bottom=0)
        if configuration[0].upper() == 'G140H':
            # Show the full median and JBT prediction with 10% headroom.
            scale_values = [median, plotted_jbt]
            if len(wave) and np.any(np.isfinite(median)):
                scale_values.extend((filled, extrapolated))
            values = np.concatenate(scale_values)
            finite_values = values[np.isfinite(values)]
            if finite_values.size:
                axis.set_ylim(0, max(1.1 * float(finite_values.max()), 1e-6))
        if len(wave) and np.any(np.isfinite(median)) and extrapolated.size:
            axis.set_ylim(bottom=min(0., float(extrapolated.min()) - .05 * np.ptp(extrapolated)))
        suffix = f'\nSmooth continuum: {smoothing_um:.2g} μm scale' if smoothing_um is not None else ''
        axis.set(title='/'.join(configuration) + ': median bkg spectrum' + suffix,
                 xlabel='Wavelength [μm]', ylabel='Median surface brightness [MJy/sr]')
        if spectra:
            axis.legend(fontsize=7)
    for configuration, group in axes_by_configuration.items():
        reference_values = orange_by_configuration.get(configuration, [])
        if not reference_values:
            continue
        values = np.concatenate(reference_values)
        if not values.size:
            continue
        lower, upper = float(values.min()), float(values.max())
        padding = .05 * (upper - lower) if upper > lower else max(abs(lower) * .05, 1e-6)
        for axis in group[1:]:
            axis.sharey(group[0])
        group[0].set_ylim(lower - padding, upper + padding)
    figure.suptitle(f'{reduction_name()} — fixed-slit gradient diagnostics',
                    fontsize=18, fontweight='bold')
    figure.tight_layout(rect=(0, 0, 1, .95))
    gratings = '_'.join(sorted({configuration[0].upper() for configuration in configurations}))
    plot_path = OUT / f'L2_L3_spatial_gradients_{gratings}.png'
    figure.savefig(plot_path, dpi=150)
    (OUT / 'gradient_summary.json').write_text(json.dumps(records, indent=2) + '\n')
    columns = ['target', 'object_directory', 'grating', 'filter', 'slit', 'human_mark', 'human_value',
               'excluded_from_background', 'non_flatness_percent', 'trace_masked', 'baseline_MJy_sr',
               'peak_departure_MJy_sr', 'peak_fraction', 'window_rows', 'status', 'reason',
               'trace_status', 'trace_detected', 'trace_sigma', 'trace_center_row', 'trace_fwhm_rows', 'file']
    with (OUT / 'spatial_flatness.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for record in records:
            metric = record.get('spatial_flatness', {})
            fraction = metric.get('fractional_departure')
            row = {key: record.get(key, '') for key in columns}
            row.update({key: metric.get(key, '') for key in
                        ['trace_masked', 'baseline_MJy_sr', 'peak_departure_MJy_sr', 'peak_fraction', 'window_rows']})
            row.update(target=target, object_directory=reduction_name(),
                       human_value={'good': 1, 'bad': 0, 'whole_slit': -1}.get(record.get('human_mark'), ''),
                       non_flatness_percent='' if fraction is None else 100 * fraction,
                       status=metric.get('status', record.get('status', 'unavailable')),
                       reason=metric.get('reason', record.get('reason', '')))
            trace = record.get('trace', {})
            row.update(trace_status=trace.get('status', ''), trace_detected=trace.get('detected', ''),
                       trace_sigma=trace.get('significance', ''), trace_center_row=trace.get('center', ''),
                       trace_fwhm_rows=trace.get('fwhm', ''))
            writer.writerow(row)
    (OUT / 'background_candidate_profiles.json').write_text(json.dumps(comparison_records, indent=2) + '\n')
    (OUT / 'jbt_predictions.json').write_text(json.dumps(jbt_records, indent=2) + '\n')
    (OUT / 'diagnostic_settings.json').write_text(json.dumps(dict(
        background_override_table=None if override_path is None else str(Path(override_path).expanduser().resolve()),
        override_table=str(override_path.resolve()), grating_smoothing='robust cubic smoothing spline',
        grating_smoothing_um=grating_smoothing_um,
        high_smoothing_fraction=high_smoothing_fraction, medium_smoothing_fraction=medium_smoothing_fraction,
        grating_smoothing_fraction=grating_smoothing_fraction if grating_smoothing_um is None else None,
        prism_smoothing='robust cubic smoothing spline' if prism_smoothing_fraction is not None else 'none',
        prism_smoothing_fraction=prism_smoothing_fraction,
        source_mask_gaussian_sigma=3., source_mask_padding_rows=2,
        smoothed_curve_used_when_FS_selected=True), indent=2) + '\n')
    figure.clear()
    print(f'Fixed-slit gradient diagnostics: {plot_path}')
    return str(plot_path)
