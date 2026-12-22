"""Compare FS, peripheral IFU and dedicated IFU pointing spectra in MJy/sr.

Supply a reduced target directory, or --fs-dir and --ifu-dir. No spectra are
resampled or combined: each group and cube scale is plotted independently.
"""
import argparse
import json
import csv
from collections import defaultdict
from pathlib import Path
import re

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from nirspec_ninja.pipeline.dataset_settings import canonical_target, BACKGROUND_SUFFIX


PATTERN = re.compile(r'^(PRISM|G\d{3}[MH])_([A-Z0-9]+)_(median|smoothed)_bkg\.csv$', re.I)
SKY_SUFFIX = BACKGROUND_SUFFIX
from .paths import fs_background_root, dedicated_spectra_root


def method_colors(method, count):
    """Keep methods distinct; use modest shade differences for multiple groups."""
    base = np.array({'FS': (.5, .5, .5), 'FS_no1600': (0., .447, .698),
                     'FS_200': (0., 0., 0.),
                     'peripheral IFU': (0., .5, 0.),
                     'dedicated IFU pointing': (.85, 0., 0.)}[method])
    blend = np.linspace(0., .3, count)[:, None]
    return base[None, :] * (1 - blend) + blend


def _target_name(name):
    name = SKY_SUFFIX.sub('', name)
    target = canonical_target(name)
    return target if target != name else re.sub(
        r'[-_.](?:IFU[-_.])?(?:POS\d+|P\d+|[A-Z])$', '', name, flags=re.I)


def locate_directories(target, fs_dir=None, ifu_dir=None):
    """Resolve target-local FS fits and an unambiguous dedicated sky pointing."""
    target = Path(target).expanduser().resolve() if target else None
    if fs_dir is None:
        if target is None:
            raise ValueError('Supply a target directory or --fs-dir and --ifu-dir')
        fs_dir = target / 'FS'
    fs_dir = Path(fs_dir).expanduser().resolve()
    # Prefer authoritative shared fits to retained legacy curves.
    if fs_background_root(fs_dir).is_dir():
        fs_dir = fs_background_root(fs_dir)
    elif (fs_dir / 'backgrounds').is_dir():
        fs_dir = fs_dir / 'backgrounds'
    elif (fs_dir / 'diagnostics').is_dir():
        fs_dir = fs_dir / 'diagnostics'
    if ifu_dir is None:
        if target is None:
            raise ValueError('--ifu-dir is required without a target directory')
        if SKY_SUFFIX.search(target.name):
            background = target
        else:
            candidates = sorted(path for path in target.parent.iterdir()
                if path.is_dir() and SKY_SUFFIX.search(path.name)
                and _target_name(path.name).upper() == _target_name(target.name).upper())
            if len(candidates) != 1:
                raise ValueError(f'Expected one dedicated background pointing for {target.name}; '
                                 f'found {len(candidates)}. Supply --ifu-dir explicitly.')
            background = candidates[0]
        ifu_dir = background / 'L3'
    ifu_dir = Path(ifu_dir).expanduser().resolve()
    ifu_dir = dedicated_spectra_root(ifu_dir)
    for directory in (fs_dir, ifu_dir):
        if not directory.is_dir():
            raise FileNotFoundError(f'CSV directory does not exist: {directory}')
    return fs_dir, ifu_dir


def find_spectra(directory, *, pooled_peripheral=False, allow_empty=False):
    """Group raw/smoothed CSV pairs by configuration and containing directory."""
    result = defaultdict(dict)
    for path in sorted(Path(directory).rglob('*_bkg.csv')):
        from nirspec_ninja.pipeline.epoch_cubes import current_spectrum
        if not current_spectrum(path, dedicated=not pooled_peripheral):
            continue
        if pooled_peripheral and ('All_candidates' in path.parent.parts
                or any(part.startswith('P') and '_candidate_' in part for part in path.parent.parts)):
            continue
        match = PATTERN.fullmatch(path.name)
        if match:
            grating, filt, kind = match.groups()
            result[(grating.upper(), filt.upper(), path.parent)][kind.lower()] = path
    if not result and not allow_empty:
        raise FileNotFoundError(f'No background spectrum CSVs in {directory}')
    for key, pair in result.items():
        if set(pair) != {'median', 'smoothed'}:
            raise ValueError(f'Missing raw/smoothed CSV partner in {key[2]} for {key[0]}_{key[1]}')
    return result


def read_spectrum(path):
    """Read the existing FS/IFU schema, allowing extra statistics columns."""
    table = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
    if not {'wavelength_um', 'median_bkg_MJy_sr'} <= set(table.dtype.names or ()):
        raise ValueError(f'Expected wavelength_um and median_bkg_MJy_sr columns: {path}')
    wave, value = table['wavelength_um'], table['median_bkg_MJy_sr']
    if not len(wave) or not np.isfinite(wave).all() or np.any(np.diff(wave) <= 0):
        raise ValueError(f'Wavelengths must be finite and strictly increasing: {path}')
    if not np.isfinite(value).any():
        raise ValueError(f'No finite brightness values: {path}')
    gaps = np.zeros(len(wave), bool)
    if 'interpolated' in table.dtype.names:
        flags = table['interpolated']
        if not np.isin(flags, [0, 1]).all():
            raise ValueError(f'Invalid interpolated flags: {path}')
        gaps = flags.astype(bool)
    return wave, value, gaps


def residual_spectrum(raw, smoothed):
    """Subtract the saved fit on its original grid, excluding unmeasured bins."""
    wave, value, raw_gaps = raw
    smooth_wave, smooth_value, smooth_gaps = smoothed
    if not np.array_equal(wave, smooth_wave):
        raise ValueError('Raw and smoothed spectra must use the same wavelength grid')
    valid = np.isfinite(value) & np.isfinite(smooth_value) & ~raw_gaps & ~smooth_gaps
    return wave, value - smooth_value, valid


def measured_intervals(wave, valid):
    """Measured bin support, with outer boundaries limited to center coverage."""
    if len(wave) < 2:
        return []
    edges = np.r_[wave[0], (wave[:-1] + wave[1:]) / 2, wave[-1]]
    starts = np.flatnonzero(valid & ~np.r_[False, valid[:-1]])
    ends = np.flatnonzero(valid & ~np.r_[valid[1:], False])
    return [(edges[start], edges[end + 1]) for start, end in zip(starts, ends)]


def _robust_scatter(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values)))) if len(values) >= 2 else np.nan


def comparison_ylim(spectra, *, residual=False):
    """Display the central 98% of each measured spectrum, with 10% padding.

    Take bounds per spectrum so a shorter curve keeps its own display weight.
    This affects only the view, never the spectra or reported statistics.
    """
    bounds = []
    for values in spectra:
        finite = np.asarray(values)[np.isfinite(values)]
        if finite.size:
            bounds.append(np.percentile(finite, [1, 99]))
    if not bounds:
        return None
    lo, hi = np.min(bounds), np.max(bounds)
    if residual:
        extent = max(abs(lo), abs(hi), 1e-6) * 1.1
        return -extent, extent
    padding = max(hi - lo, abs(hi) * .01, 1e-6) * .1
    return lo - padding, hi + padding


def noise_metrics(spectrum, intervals):
    """Equal weight per native bin; adjacent differences never cross gaps."""
    wave, residual, valid = spectrum
    region = np.full(len(wave), -1, dtype=int)
    for index, (lo, hi) in enumerate(intervals):
        region[(wave >= lo) & (wave <= hi) & valid] = index
    selected = region >= 0
    values = residual[selected]
    adjacent = selected[:-1] & selected[1:] & (region[:-1] == region[1:])
    differences = np.diff(residual)[adjacent]
    return dict(n_bins=int(selected.sum()), n_adjacent_pairs=int(adjacent.sum()),
                robust_scatter_MJy_sr=_robust_scatter(values),
                rms_MJy_sr=float(np.sqrt(np.mean(values**2))) if len(values) else np.nan,
                adjacent_noise_MJy_sr=_robust_scatter(differences) / np.sqrt(2))


def compare_noise(fs_spectrum, ifu_spectrum):
    """Compare residual noise over the intersection of measured bin coverage."""
    intervals = [(max(a, c), min(b, d))
                 for a, b in measured_intervals(fs_spectrum[0], fs_spectrum[2])
                 for c, d in measured_intervals(ifu_spectrum[0], ifu_spectrum[2])
                 if max(a, c) < min(b, d)]
    fs = noise_metrics(fs_spectrum, intervals)
    ifu = noise_metrics(ifu_spectrum, intervals)
    row = dict(common_min_um=min((a for a, _ in intervals), default=np.nan),
               common_max_um=max((b for _, b in intervals), default=np.nan),
               common_width_um=sum(b - a for a, b in intervals),
               n_common_intervals=len(intervals))
    row.update({'fs_' + key: value for key, value in fs.items()})
    row.update({'ifu_' + key: value for key, value in ifu.items()})
    for name in ('robust_scatter', 'rms', 'adjacent_noise'):
        numerator, denominator = fs[name + '_MJy_sr'], ifu[name + '_MJy_sr']
        row[name + '_fs_over_ifu'] = (numerator / denominator
            if np.isfinite(numerator) and np.isfinite(denominator) and denominator > 0 else np.nan)
    return row


def compare_backgrounds(fs_dir, ifu_dir, output_dir):
    """Write spectra, residuals and a noise table for each shared configuration."""
    fs_dir, ifu_dir = Path(fs_dir), Path(ifu_dir)
    fs, ifu = find_spectra(fs_dir), find_spectra(ifu_dir)
    fs_configs, ifu_configs = ({key[:2] for key in spectra} for spectra in (fs, ifu))
    shared = sorted(fs_configs & ifu_configs)
    if not shared:
        raise ValueError('FS and IFU CSVs have no grating/filter configurations in common')
    for config in sorted(fs_configs ^ ifu_configs):
        print(f'Skipping {"_".join(config)}: missing from {"IFU" if config in fs_configs else "FS"}')
    # Read and validate all inputs before creating any plots.
    loaded = {path: read_spectrum(path) for spectra in (fs, ifu)
              for key, pair in spectra.items() if key[:2] in shared for path in pair.values()}
    residuals = {pair['median']: residual_spectrum(loaded[pair['median']], loaded[pair['smoothed']])
                 for spectra in (fs, ifu) for key, pair in spectra.items() if key[:2] in shared}
    out = Path(output_dir).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    outputs = []
    for config in shared:
        rows = []
        for fs_key, fs_pair in fs.items():
            for ifu_key, ifu_pair in ifu.items():
                if fs_key[:2] != config or ifu_key[:2] != config:
                    continue
                row = dict(grating=config[0], filter=config[1],
                    fs_median_csv=str(fs_pair['median'].resolve()),
                    fs_smoothed_csv=str(fs_pair['smoothed'].resolve()),
                    ifu_median_csv=str(ifu_pair['median'].resolve()),
                    ifu_smoothed_csv=str(ifu_pair['smoothed'].resolve()))
                row.update(compare_noise(residuals[fs_pair['median']], residuals[ifu_pair['median']]))
                rows.append(row)
        metrics_path = out / ('_'.join(config) + '_FS_IFU_noise_metrics.csv')
        with metrics_path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(metrics_path)
        table_height = 1.3 + .45 * len(rows)
        fig = Figure(figsize=(14, 12 + table_height), layout='constrained')
        FigureCanvasAgg(fig)
        grid = fig.add_gridspec(4, 1, height_ratios=[4, 4, 4, table_height])
        axes = [fig.add_subplot(grid[index]) for index in range(3)]
        for ax in axes[1:]:
            ax.sharex(axes[0])
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)
        identifiers = {}
        for label, spectra, root, method in [('FS', fs, fs_dir, 'FS'),
                                            ('IFU', ifu, ifu_dir, 'dedicated IFU pointing')]:
            pairs = [(key, pair) for key, pair in spectra.items() if key[:2] == config]
            colors = method_colors(method, len(pairs))
            for number, ((key, pair), color) in enumerate(zip(pairs, colors), 1):
                relative = key[2].relative_to(root)
                identifier = f'{label}{number}'
                identifiers[str(pair['median'].resolve())] = identifier
                name = identifier if str(relative) == '.' else f'{identifier}: {relative}'
                for ax, kind in zip(axes, ('median', 'smoothed')):
                    wave, value, gaps = loaded[pair[kind]]
                    ax.plot(wave, np.where(gaps, np.nan, value), color=color,
                            linewidth=.8 if kind == 'median' else 1.5, label=name)
                    if gaps.any():
                        # A dashed full curve under the measured segments makes
                        # gap estimates visible without treating them as data.
                        ax.plot(wave, value, color=color, linestyle='--', linewidth=.8, zorder=1)
                wave, residual, valid = residuals[pair['median']]
                axes[2].plot(wave, np.where(valid, residual, np.nan), color=color,
                             linewidth=.8, label=name)
        axes[2].axhline(0, color='0.4', linewidth=.7, zorder=0)
        for ax, title in zip(axes, ('Before smoothing', 'After smoothing (dashed: gap estimates)',
                                    'Unsmoothed − smoothed background (gaps excluded)')):
            ax.set(ylabel='Background (MJy/sr)', title=title)
            ax.legend(fontsize=8)
            ax.grid(alpha=.2)
        axes[2].set_ylabel('Residual (MJy/sr)')
        axes[-1].set_xlabel('Wavelength (μm)')
        metric_ax = fig.add_subplot(grid[3])
        metric_ax.axis('off')
        metric_ax.set_title('Noise of unsmoothed − smoothed spectra over common measured coverage\n'
                            'Scatter and RMS in MJy/sr; FS/IFU ratios > 1 mean greater FS scatter', fontsize=10)
        def number(value):
            return f'{value:#.3g}' if np.isfinite(value) else '—'
        cells = []
        for row in rows:
            cells.append([
                identifiers[row['fs_median_csv']] + ' / ' + identifiers[row['ifu_median_csv']],
                number(row['common_min_um']) + '–' + number(row['common_max_um']),
                f'{row["fs_n_bins"]} / {row["ifu_n_bins"]}',
                *[' / '.join(number(row[key]) for key in (
                    'fs_' + metric + '_MJy_sr', 'ifu_' + metric + '_MJy_sr', metric + '_fs_over_ifu'))
                  for metric in ('robust_scatter', 'rms', 'adjacent_noise')],
            ])
        table = metric_ax.table(cellText=cells, colLabels=[
            'Pair', 'Coverage (μm)\n(gaps excluded)', 'Bins\nFS / IFU',
            'Robust scatter\nFS / IFU / ratio', 'RMS\nFS / IFU / ratio',
            'Adjacent-bin noise\nFS / IFU / ratio'],
            colWidths=[.1, .14, .12, .215, .21, .215], cellLoc='center', bbox=[0, 0, 1, .85])
        table.auto_set_font_size(False)
        table.set_fontsize(9)
        for (r, _), cell in table.get_celld().items():
            cell.set_edgecolor('0.8')
            cell.set_facecolor('0.9' if r == 0 else ('0.97' if r % 2 else 'white'))
        metric_ax.text(0, -.05, 'Robust scatter = 1.4826 × median absolute deviation (MAD).\n'
                       'Adjacent-bin noise = robust scatter of consecutive residual differences / √2; gaps excluded.\n'
                       '—: undefined or insufficient samples. '
                       'Native spectral sampling and correlations affect noise comparisons.',
                       transform=metric_ax.transAxes, fontsize=8, va='top')
        fig.suptitle(' / '.join(config))
        # Include full input roots so plots retain their comparison identity.
        fig.supxlabel(f'FS: {fs_dir}\nIFU: {ifu_dir}', fontsize=8)
        destination = out / ('_'.join(config) + '_FS_IFU_background_comparison.png')
        fig.savefig(destination, dpi=160)
        outputs.append(destination)
    return outputs


METHODS = ('FS', 'peripheral IFU', 'dedicated IFU pointing', 'FS_no1600', 'FS_200')
TABLE_METHODS = ('FS', 'FS_no1600', 'FS_200', 'dedicated IFU pointing', 'peripheral IFU')
PLOT_METHODS = ('peripheral IFU', 'dedicated IFU pointing', 'FS_no1600', 'FS_200', 'FS')


def optional_dedicated_directory(target=None, directory=None):
    """Return an unambiguous dedicated pointing tree, allowing its absence."""
    if directory is not None:
        root = Path(directory).expanduser().resolve()
        if not root.is_dir():
            raise FileNotFoundError(f'Dedicated IFU pointing directory does not exist: {root}')
        return root / 'L3' if (root / 'L3').is_dir() else root
    if target is None:
        return None
    target = Path(target).expanduser().resolve()
    if SKY_SUFFIX.search(target.name):
        return target / 'L3'
    from .dedicated_background import find_background_directory, _family
    try:
        return find_background_directory(target)
    except FileNotFoundError:
        return None
    except ValueError:
        candidates = [p for p in target.parent.iterdir() if p.is_dir()
                      and SKY_SUFFIX.search(p.name) and _family(p.name) == _family(target.name)]
        if not candidates:
            return None
        raise


def locate_method_directories(target=None, *, fs_dir=None, peripheral_dir=None, ifu_dir=None, saved_only=False):
    """Discover available methods; a dedicated pointing is optional, never guessed."""
    target = Path(target).expanduser().resolve() if target else None
    roots = {}
    fs = Path(fs_dir).expanduser().resolve() if fs_dir else (target / 'FS' if target else None)
    if fs is not None:
        if fs_background_root(fs).is_dir():
            fs = fs_background_root(fs)
        elif (fs / 'backgrounds').is_dir():
            fs = fs / 'backgrounds'
        elif (fs / 'diagnostics').is_dir():
            fs = fs / 'diagnostics'
        if fs.is_dir() and any(fs.rglob('*_smoothed_bkg.csv')):
            roots['FS'] = fs
        elif fs_dir:
            raise FileNotFoundError(f'No FS spectra in {fs}')
    if target is not None and fs_dir is None:
        # Combined cubes retain the actual contributing reduction directories.
        # Reuse that provenance in standalone comparisons, just as the cube
        # builder passes fs_dirs during its initial diagnostic refresh.
        fs_roots = [roots['FS']] if 'FS' in roots else []
        for manifest in sorted((target / 'L3' / 'combined').glob('*/inputs.json')):
            for name in json.loads(manifest.read_text())['sources']:
                source = Path(name)
                if source.name != name or name in ('.', '..'):
                    raise ValueError(f'Invalid source directory in {manifest}: {name}')
                source_fs = target.parent / name / 'FS'
                directory = fs_background_root(source_fs, existing=True)
                if not directory.is_dir():
                    directory = source_fs / 'diagnostics'
                if directory.is_dir() and any(directory.rglob('*_smoothed_bkg.csv')):
                    fs_roots.append(directory)
        if fs_roots:
            unique = list(dict.fromkeys(fs_roots))
            roots['FS'] = unique[0] if len(unique) == 1 else unique
    peripheral = (Path(peripheral_dir).expanduser().resolve() if peripheral_dir
                  else target / 'backgrounds' / 'peripheral_IFU' if target else None)
    if peripheral is not None:
        if peripheral.is_dir() and any(peripheral.rglob('*_smoothed_bkg.csv')):
            roots['peripheral IFU'] = peripheral
        elif peripheral_dir:
            raise FileNotFoundError(f'No peripheral IFU spectra in {peripheral}')
    dedicated = optional_dedicated_directory(target, ifu_dir)
    if dedicated is not None:
        dedicated = dedicated_spectra_root(dedicated)
    if dedicated is not None and not any(dedicated.rglob('*_smoothed_bkg.csv')):
        dedicated = None
    if dedicated is not None:
        roots['dedicated IFU pointing'] = dedicated
    from .pool_backgrounds import load_pooled_roots
    if target is not None and (target / 'backgrounds/pooling.json').is_file():
        pooled = load_pooled_roots(target, validate_inputs=not saved_only)
        if fs_dir is None:
            roots.pop('FS', None)
            if 'FS' in pooled:
                roots['FS'] = pooled['FS']
        if peripheral_dir is None:
            roots.pop('peripheral IFU', None)
            if 'peripheral IFU' in pooled:
                roots['peripheral IFU'] = pooled['peripheral IFU']
    from .fs_variants import load_variant_roots
    if target is not None and fs_dir is None:
        variants = load_variant_roots(target, validate_inputs=not saved_only)
        if variants:
            roots.pop('FS', None)
            if variants.get('comparison_FS'):
                roots['FS'] = variants['comparison_FS']
            if variants.get('comparison_FS_no1600'):
                roots['FS_no1600'] = variants['comparison_FS_no1600']
            if variants.get('comparison_FS_200'):
                roots['FS_200'] = variants['comparison_FS_200']
        elif 'FS' in roots:
            # Never silently use a production Sky-inclusive pool in comparisons.
            for directory in roots['FS'] if isinstance(roots['FS'], list) else [roots['FS']]:
                for metadata in Path(directory).glob('*_smoothed_bkg.json'):
                    saved = json.loads(metadata.read_text())
                    if any(SKY_SUFFIX.search(m.get('source_directory', '')) for m in saved.get('members', [])):
                        raise ValueError('Comparison FS includes dedicated sky; regenerate FS method variants first')
    return roots


def method_spectra(method, root):
    """Select authoritative pooled peripheral CSVs, excluding candidate spectra."""
    return find_spectra(root, pooled_peripheral=method == 'peripheral IFU', allow_empty=True)


def shared_noise_intervals(spectra):
    """Intersect measured support across all spectra displayed in the table."""
    intervals = None
    for wave, _, valid in spectra:
        support = measured_intervals(wave, valid)
        intervals = support if intervals is None else [
            (max(a, c), min(b, d)) for a, b in intervals for c, d in support
            if max(a, c) < min(b, d)]
    return intervals or []


def spatial_pixel_summary(method, pair, spectrum, intervals):
    """Median spatial contributors over common measured coverage, rounded to an integer."""
    wave, _, valid = spectrum
    selected = valid & np.array([any(lo <= w <= hi for lo, hi in intervals) for w in wave])
    if not selected.any():
        return '—'
    stem = str(pair['median']).removesuffix('_median_bkg.csv')
    counts = None
    for suffix, column in [('_spatial_pixel_counts.csv', 'n_spatial_pixels'),
                           ('_spatial_stats.csv', 'n_spaxels')]:
        path = Path(stem + suffix)
        if path.is_file():
            table = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
            if not np.array_equal(table['wavelength_um'], wave):
                raise ValueError(f'Spatial counts wavelength grid differs from {pair["median"]}')
            counts = table[column]
            break
    members = pair['median'].parent / 'members.json'
    if counts is None and method in ('FS', 'FS_no1600', 'FS_200') and members.is_file():
        from .pool_backgrounds import fs_measurements
        from .paths import fs_root_for_group
        from nirspec_ninja.diagnostics.fs_gradients import spatial_pixel_counts
        pixel_sources = {}
        fs_measurements(fs_root_for_group(members.parent), json.loads(members.read_text()),
                        pixel_sources=pixel_sources)
        if pixel_sources:
            counts = sum((spatial_pixel_counts(slit, wave, mask) for slit, mask in pixel_sources.values()),
                         np.zeros(len(wave), dtype=int))
    if counts is None:
        return 'not recorded'
    values = np.asarray(counts)[selected]
    values = values[np.isfinite(values)]
    if not len(values):
        return '—'
    return f'{int(np.floor(np.median(values) + .5)):,}'


def method_table(available, residuals, *, smoothing_scales=None, methods=TABLE_METHODS):
    """One method per column; all values use the same common support."""
    intervals = shared_noise_intervals(residuals[pair['median']]
                                      for pairs in available.values() for _, pair in pairs)
    from .sky_exposure import sky_exposure_summary
    labels = ['Accepted sky area (arcsec²)', 'Sky area × integration time (arcsec² s)',
              'Robust residual scatter', 'Robust residual scatter ratio',
              'Smoothing scale (μm)']
    scatters = {pair['median']: noise_metrics(residuals[pair['median']], intervals)['robust_scatter_MJy_sr']
                for pairs in available.values() for _, pair in pairs}
    finite = [value for value in scatters.values() if np.isfinite(value)]
    reference = min(finite) if finite else np.nan
    cells = [[label] for label in labels]
    for method in methods:
        entries = [[] for _ in labels]
        pairs = available.get(method, [])
        for i, (_, pair) in enumerate(pairs, 1):
            spectrum = residuals[pair['median']]
            scatter = scatters[pair['median']]
            ratio = scatter / reference if np.isfinite(reference) and reference > 0 else np.nan
            values = [*sky_exposure_summary(method, pair, spectrum, intervals),
                      f'{scatter:#.3g}' if np.isfinite(scatter) else '—',
                      f'{ratio:.3g}' if np.isfinite(ratio) else '—']
            metadata_path = pair['median'].with_name(pair['median'].name.replace('_median_bkg.csv', '_smoothed_bkg.json'))
            metadata = json.loads(metadata_path.read_text()) if metadata_path.is_file() else {}
            scale = (smoothing_scales[pair['median']] if smoothing_scales is not None
                     else metadata.get('smoothing_um'))
            values.append(f'{scale:#.3g}' if scale is not None else (
                'disabled' if 'smoothing_um' in metadata else 'not recorded'))
            for entry, value in zip(entries, values):
                entry.append(f'{i}: {value}' if len(pairs) > 1 else value)
        for row, entry in zip(cells, entries):
            row.append('\n'.join(entry) if entry else '—')
    return cells, intervals


def matched_comparison_fits(available, loaded, grating, **fractions):
    """Refit native raw spectra with one scale from common measured outer span.

    Gaps do not shorten the outer span, matching the existing span convention.
    Fits use each full raw spectrum, with raw gap flags excluded as constraints.
    """
    from nirspec_ninja.diagnostics import fs_gradients as diag
    raw = {pair['median']: loaded[pair['median']]
           for pairs in available.values() for _, pair in pairs}
    support = [(w, v, np.isfinite(v) & ~gaps) for w, v, gaps in raw.values()]
    intervals = shared_noise_intervals(support)
    if not intervals:
        return None
    span = np.array([min(lo for lo, _ in intervals), max(hi for _, hi in intervals)])
    scale = diag.background_smoothing_for_grating(grating, span, np.ones(2), **fractions)
    if scale is None:
        return None
    fits, residuals = {}, {}
    for path, (wave, value, gaps) in raw.items():
        masked = np.where(gaps, np.nan, value)
        smooth, interpolated = diag.smooth_background_spline(wave, masked, scale)
        fits[path] = wave, smooth, interpolated
        residuals[path] = residual_spectrum(raw[path], fits[path])
    return scale, intervals, fits, residuals



def spectrum_epoch(pair):
    """Return a single observing-episode interval, never split a mixed cube.

    Prefer recorded member times or the input cube's exposure bounds. The
    dated FS group directory is a fallback for older saved products.
    """
    from astropy.io import fits
    from astropy.time import Time
    path = pair['median']
    meta_path = path.with_name(path.name.replace('_median_bkg.csv', '_smoothed_bkg.json'))
    metadata = json.loads(meta_path.read_text()) if meta_path.is_file() else {}
    members = metadata.get('members', [])
    intervals = [(float(m['start_mjd']), float(m['end_mjd'])) for m in members
                 if isinstance(m, dict) and 'start_mjd' in m and 'end_mjd' in m]
    if intervals and len(intervals) != len(members):
        return None
    if not intervals and metadata.get('input_cube'):
        cube = Path(metadata['input_cube'])
        if cube.is_file():
            if metadata.get('sha256'):
                from nirspec_ninja.pipeline.background_selection import _cube_digest
                stat = cube.stat()
                if _cube_digest(str(cube.resolve()), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns) != metadata['sha256']:
                    raise ValueError(f'Saved IFU background no longer matches its cube: {path}; '
                                     'run background_diagnostics --redo-all')
            header = fits.getheader(cube)
            if 'EXPSTART' in header and 'EXPEND' in header:
                from nirspec_ninja.pipeline.background_selection import cube_intervals
                try:
                    intervals = cube_intervals(cube)
                except ValueError:
                    return None
    if not intervals and metadata.get('pooled'):
        # A pool lacking member times cannot be assigned from one input alone.
        return None
    if not intervals:
        match = re.search(r'(?:^|/)bg_(\d{4}-\d{2}-\d{2})_', str(path))
        if match:
            start = float(Time(match[1]).mjd)
            intervals = [(start, start + 1.)]
    if not intervals or any(not np.isfinite([a, b]).all() or b < a for a, b in intervals):
        return None
    intervals.sort()
    start, end = intervals[0]
    # Broad cube bounds cannot prove which epoch supplied each pixel.
    if any(b - a > 2. for a, b in intervals):
        return None
    for lo, hi in intervals[1:]:
        if lo - end > 2.:
            return None
        end = max(end, hi)
    return start, end


def epoch_comparisons(available):
    """Partition spectra into episodes separated by >2 days; omit unknowns."""
    from astropy.time import Time
    dated = []
    for method, pairs in available.items():
        for key, pair in pairs:
            interval = spectrum_epoch(pair)
            if interval is None:
                print(f"Omitting comparison input with unknown or mixed epoch: {pair['median']}", flush=True)
                continue
            dated.append((*interval, method, key, pair))
    groups = []
    end = None
    for start, stop, method, key, pair in sorted(dated, key=lambda item: item[:2]):
        if end is None or start - end > 2.:
            groups.append((Time(start, format='mjd').isot[:10], defaultdict(list)))
        groups[-1][1][method].append((key, pair))
        end = max(end, stop) if end is not None else stop
    return groups


def compare_methods(directories, output_dir, *, target_name=None, include_other_fs=False,
                    prism_smoothing_fraction=.02, high_smoothing_fraction=.4,
                    medium_smoothing_fraction=.2, plots_only=False):
    """Compare shapes and residual structure across available methods.

    New multi-method filenames/schema leave legacy two-method files intact.
    CSV pairwise metrics retain their schema. The chart table uses the
    measured wavelength support common to every displayed spectrum. Comparison
    fits share one scale per configuration and epoch; subtraction fits remain unchanged.
    PNGs show only FS_200 among FS methods unless include_other_fs is True.
    Only spectra with a verified single epoch enter comparisons. Unknown or
    mixed-epoch spectra are omitted. Outputs live in observing-date subdirectories.
    """
    from itertools import combinations
    directories = {method: ([Path(root) for root in directories[method]]
                    if isinstance(directories[method], (list, tuple)) else [Path(directories[method])])
                   for method in METHODS if method in directories}
    spectra = {}
    for method, roots in directories.items():
        spectra[method] = {}
        for root in roots:
            spectra[method].update(method_spectra(method, root))
    configs = sorted({key[:2] for group in spectra.values() for key in group})
    # Preflight every saved pair before writing any products.
    loaded = {path: read_spectrum(path) for group in spectra.values()
              for pair in group.values() for path in pair.values()}
    outputs = []
    out = Path(output_dir)
    jobs = []
    for config in configs:
        available = {method: [(key, pair) for key, pair in group.items() if key[:2] == config]
                     for method, group in spectra.items()}
        available = {method: pairs for method, pairs in available.items() if pairs}
        jobs.extend((config, date, group) for date, group in epoch_comparisons(available))
    # Retain older configuration-wide comparisons for provenance, but remove
    # them from the active output location: they can mix observing episodes.
    legacy = [path for config in configs for suffix in ('_comparison.png', '_noise_metrics.csv')
              if (path := out / ('_'.join(config) + '_background_methods' + suffix)).is_file()]
    if legacy and not plots_only:
        from datetime import datetime, timezone
        archive = out / 'legacy_cross_epoch' / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        archive.mkdir(parents=True)
        for path in legacy:
            path.rename(archive / path.name)
        print(f'Archived older configuration-wide comparisons: {archive}', flush=True)
    for config, epoch_date, available in jobs:
        out = Path(output_dir) / epoch_date
        print(f'{"_".join(config)} comparison methods: ' + ', '.join(available), flush=True)
        if len(available) < 2:
            print(f'Skipping {"_".join(config)} comparison: fewer than two measured methods')
            continue
        if plots_only:
            comparison_fits, residuals, scales = {}, {}, []
            for method, pairs in available.items():
                for i, (_, pair) in enumerate(pairs, 1):
                    saved = (out / "matched_smoothing" / "_".join(config)
                             / f'{method.replace(" ", "_")}_{i}'
                             / ("_".join(config) + "_smoothed_bkg.csv"))
                    if not saved.is_file():
                        raise FileNotFoundError(f"Missing saved comparison fit: {saved}; run --compare-saved-backgrounds once")
                    meta = json.loads(saved.with_suffix(".json").read_text())
                    if meta["input_raw"] != str(pair["median"].resolve()):
                        raise ValueError(f"Saved comparison fit has different input: {saved}")
                    comparison_fits[pair["median"]] = read_spectrum(saved)
                    residuals[pair["median"]] = residual_spectrum(loaded[pair["median"]], comparison_fits[pair["median"]])
                    scales.append(meta["smoothing_um"])
            if len(set(scales)) != 1:
                raise ValueError("Saved comparison fits have inconsistent smoothing scales")
            scale = scales[0]
        else:
            matched = matched_comparison_fits(available, loaded, config[0],
                prism_smoothing_fraction=prism_smoothing_fraction,
                high_smoothing_fraction=high_smoothing_fraction,
                medium_smoothing_fraction=medium_smoothing_fraction)
            if matched is None:
                print(f'Skipping {"_".join(config)} comparison: no common measured wavelength span')
                continue
            scale, smoothing_intervals, comparison_fits, residuals = matched
        out.mkdir(parents=True, exist_ok=True)
        stem = out / ("_".join(config) + "_background_methods")
        identifiers = {pair["median"]: f"{method} {i} ({epoch_date})"
                       for method, pairs in available.items()
                       for i, (_, pair) in enumerate(pairs, 1)}
        if not plots_only:
            comparison_paths = {}
            for method, pairs in available.items():
                for i, (_, pair) in enumerate(pairs, 1):
                    directory = out / 'matched_smoothing' / '_'.join(config) / f'{method.replace(" ", "_")}_{i}'
                    directory.mkdir(parents=True, exist_ok=True)
                    destination = directory / ('_'.join(config) + '_smoothed_bkg.csv')
                    wave, smooth, gaps = comparison_fits[pair['median']]
                    np.savetxt(destination, np.column_stack((wave, smooth, gaps.astype(int))), delimiter=',',
                               header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
                    destination.with_suffix('.json').write_text(json.dumps(dict(
                        source='comparison-only matched smoothing', input_raw=str(pair['median'].resolve()),
                        smoothing_um=scale, common_intervals_um=smoothing_intervals,
                        span_definition='outer endpoints of common measured raw coverage; gaps excluded from fit constraints',
                        prism_smoothing_fraction=prism_smoothing_fraction,
                        high_smoothing_fraction=high_smoothing_fraction,
                        medium_smoothing_fraction=medium_smoothing_fraction), indent=2) + '\n')
                    comparison_paths[pair['median']] = destination
            identifiers, rows = {}, []
            for method, pairs in available.items():
                for i, (_, pair) in enumerate(pairs, 1):
                    identifiers[pair['median']] = f'{method} {i} ({epoch_date})'
            for method_a, method_b in combinations(available, 2):
                for _, pair_a in available[method_a]:
                    for _, pair_b in available[method_b]:
                        old = compare_noise(residuals[pair_a['median']], residuals[pair_b['median']])
                        row = dict(grating=config[0], filter=config[1],
                            method_a=method_a, method_b=method_b,
                            spectrum_a=identifiers[pair_a['median']], spectrum_b=identifiers[pair_b['median']],
                            median_csv_a=str(pair_a['median'].resolve()), smoothed_csv_a=str(comparison_paths[pair_a['median']].resolve()),
                            median_csv_b=str(pair_b['median'].resolve()), smoothed_csv_b=str(comparison_paths[pair_b['median']].resolve()))
                        for key, value in old.items():
                            if key.startswith('fs_'):
                                key = 'a_' + key[3:]
                            elif key.startswith('ifu_'):
                                key = 'b_' + key[4:]
                            else:
                                key = key.replace('_fs_over_ifu', '_a_over_b')
                            row[key] = value
                        rows.append(row)
            out.mkdir(parents=True, exist_ok=True)
            stem = out / ('_'.join(config) + '_background_methods')
            metrics = Path(str(stem) + '_noise_metrics.csv')
            with metrics.open('w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
        plot_methods = tuple(method for method in TABLE_METHODS
                             if include_other_fs or method not in ('FS', 'FS_no1600'))
        displayed = {method: pairs for method, pairs in available.items() if method in plot_methods}
        if not displayed:
            print(f'Skipping {"_".join(config)} PNG: no selected display methods available')
            continue
        summary = Path(str(stem) + "_plot_summary.json")
        summary_key = ",".join(plot_methods)
        if plots_only:
            if not summary.is_file():
                raise FileNotFoundError(f"Missing saved comparison summary: {summary}; run --compare-saved-backgrounds once")
            saved_summary = json.loads(summary.read_text())
            if summary_key not in saved_summary:
                raise ValueError(f"Missing summary for selected display methods: {summary}; run --compare-saved-backgrounds with the same display options")
            table_cells, table_intervals = saved_summary[summary_key]
        else:
            table_cells, table_intervals = method_table(displayed, residuals, methods=plot_methods,
                smoothing_scales={path: scale for path in comparison_fits})
            summary.write_text(json.dumps({summary_key: [table_cells, table_intervals]}, indent=2) + "\n")
        table_height = 3.1 + .6 * max(len(pairs) for pairs in displayed.values())
        fig = Figure(figsize=(16, 11 + table_height), layout='constrained')
        FigureCanvasAgg(fig)
        grid = fig.add_gridspec(4, 1, height_ratios=[3.5, 3.5, 3.5, table_height])
        axes = [fig.add_subplot(grid[i]) for i in range(3)]
        for ax in axes[1:]:
            ax.sharex(axes[0])
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)
        brightness_values, residual_values = [], []
        # Draw fixed-slit estimates after the IFU estimates.
        for method in PLOT_METHODS:
            if method not in displayed:
                continue
            pairs = displayed[method]
            colors = method_colors(method, len(pairs))
            for (key, pair), color in zip(pairs, colors):
                root = next(root for root in directories[method] if key[2].is_relative_to(root))
                relative = key[2].relative_to(root)
                if len(directories[method]) > 1:
                    relative = Path(root.parent.name) / relative
                name = identifiers[pair['median']]
                if str(relative) != '.':
                    name += ': ' + str(relative)
                for ax, kind in zip(axes[:2], ('median', 'smoothed')):
                    wave, value, gaps = (loaded[pair['median']] if kind == 'median'
                                         else comparison_fits[pair['median']])
                    brightness_values.append(value[~gaps])
                    ax.plot(wave, np.where(gaps, np.nan, value), color=color,
                            drawstyle='steps-mid' if kind == 'median' else 'default',
                            lw=.7 if kind == 'median' else 1.4, label=name)
                    if gaps.any():
                        ax.plot(wave, value, color=color, ls='--', lw=.7, zorder=1,
                                drawstyle='steps-mid' if kind == 'median' else 'default')
                wave, values, valid = residuals[pair['median']]
                residual_values.append(values[valid])
                axes[2].step(wave, np.where(valid, values, np.nan), where='mid', color=color, lw=.7, label=name)
        display_target = target_name
        if display_target is None and out.parent.name == 'backgrounds':
            display_target = out.parent.parent.name
        brightness_limits = ((0, .45) if display_target and
                             _target_name(display_target).upper() == 'SUNBURST'
                             else comparison_ylim(brightness_values))
        for ax in axes[:2]:
            if brightness_limits is not None:
                ax.set_ylim(*brightness_limits)
        residual_limits = comparison_ylim(residual_values, residual=True)
        if residual_limits is not None:
            axes[2].set_ylim(*residual_limits)
        titles = ['Raw background spectra', 'Matched-scale smoothed backgrounds (dashed: gap estimates)',
                  'Raw − smoothed residuals (unmeasured bins excluded)']
        for ax, title in zip(axes, titles):
            ax.set(title=title, ylabel='MJy/sr')
            ax.grid(alpha=.2)
            ax.legend(fontsize=7)
        axes[2].axhline(0, color='grey', lw=.7)
        axes[2].set_xlabel('Wavelength (μm)')
        table_ax = fig.add_subplot(grid[3]); table_ax.axis('off')
        table_ax.set_title('Background-method summary; residual amplitudes in MJy/sr\n'
                           'All displayed spectra use their common measured coverage; gaps excluded', fontsize=10)
        table = table_ax.table(cellText=table_cells, colLabels=['Statistic', *plot_methods],
            colWidths=[.28] + [.72 / len(plot_methods)] * len(plot_methods), bbox=[0, .34, 1, .62], cellLoc='center')
        table.auto_set_font_size(False); table.set_fontsize(9)
        for (r, _), cell in table.get_celld().items():
            cell.set_facecolor('0.9' if r == 0 else 'white'); cell.set_edgecolor('0.8')
            if r == 3:
                cell.set_text_props(weight='bold')
        table_ax.text(0, .28,
            'Robust scatter = 1.4826 × MAD of raw − smoothed residuals. Ratios use the smallest displayed scatter as 1 (undefined if zero).\n'
            'Area and area × time: wavelength medians after summing accepted contributors over all included slits/pointings.\n'
            'Geometric exposure accounts for slit width, spatial masks, cube pixel area, and each input integration time; not independent samples.\n'
            'One smoothing scale per configuration from common raw wavelength span; subtraction fits unchanged.\n'
            'Target lines, sampling, and correlations affect these statistics. Numbered entries match plot legends.\n'
            + ('—: missing method or insufficient samples; not recorded: source geometry or integration time unavailable.'
               if table_intervals else 'No wavelength coverage is common to all displayed spectra; summary statistics are undefined.'),
            transform=table_ax.transAxes, fontsize=8, va='top')
        fig.suptitle((f'{display_target} — ' if display_target else '') + ' / '.join(config) + f' background methods — {epoch_date}')
        destination = Path(str(stem) + '_comparison.png')
        fig.savefig(destination, dpi=150)
        outputs.append(destination)
    return outputs


def add_plot_arguments(parser):
    parser.add_argument('--include-other-fs', action='store_true',
                        help='Also show FS and FS_no1600 in PNGs (default: FS_200 only among fixed slits)')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target', nargs='?', type=Path, help='Reduced target directory')
    parser.add_argument('--fs-dir', type=Path)
    parser.add_argument('--peripheral-dir', type=Path)
    parser.add_argument('--fs-200-dir', type=Path, help='Explicit saved S200A1/S200A2-only FS_200 spectra')
    parser.add_argument('--fs-no1600-dir', type=Path, help='Explicit saved FS_no1600 spectra; normally prepared from target S2Ds')
    parser.add_argument('--ifu-dir', '--dedicated-ifu-dir', dest='ifu_dir', type=Path)
    parser.add_argument('--output-dir', type=Path)
    add_plot_arguments(parser)
    from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
    add_smoothing_arguments(parser)
    args = parser.parse_args(argv)
    if args.target is not None and args.fs_dir is None:
        from .fs_variants import prepare_fs_variants
        prepare_fs_variants(args.target, prism_smoothing_fraction=args.prism_smoothing,
                            high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
    roots = locate_method_directories(args.target, fs_dir=args.fs_dir,
                                     peripheral_dir=args.peripheral_dir, ifu_dir=args.ifu_dir)
    if args.fs_200_dir is not None:
        roots['FS_200'] = args.fs_200_dir
    if args.fs_no1600_dir is not None:
        roots['FS_no1600'] = args.fs_no1600_dir
    if len(roots) < 2:
        parser.error('At least two measured background methods are required')
    base = args.target.expanduser() if args.target else next(iter(roots.values()))
    for path in compare_methods(roots, args.output_dir or base / 'backgrounds' / 'comparisons',
                                target_name=args.target.name if args.target else None,
                                include_other_fs=args.include_other_fs,
                                prism_smoothing_fraction=args.prism_smoothing,
                                high_smoothing_fraction=args.Hsmoothing,
                                medium_smoothing_fraction=args.Msmoothing):
        print(path)


if __name__ == '__main__':
    main()
