"""Shared backgrounds assembled from independently selected pointing/slit pairs."""
from collections import defaultdict
from pathlib import Path
from nirspec_ninja.subtract_background.paths import fs_background_root, fs_root_for_group
import csv
import hashlib
import json

import numpy as np
from astropy.time import Time
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from nirspec_ninja.pointings import exposure_identity, safe_component
from nirspec_ninja.diagnostics import fs_gradients as diag
from nirspec_ninja.subtract_background import fs_background as bg


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def plan_background_groups(records, target, assignments=None):
    """Group configurations across visits/placements, splitting gaps >2 days.

    Optional pointing-ID -> label assignments split observing episodes further;
    they cannot join different configurations or bridge a >2-day gap.
    """
    assignments = assignments or {}
    unknown = set(assignments) - {r['id'] for r in records}
    if unknown:
        raise ValueError(f'Unknown background-map pointings: {sorted(unknown)}')
    configurations = defaultdict(list)
    for record in records:
        configurations[(record['grating'], record['filter'])].append(record)
    groups = []
    for (grating, filt), members in sorted(configurations.items()):
        episodes = []
        end = None
        for record in sorted(members, key=lambda r: (r['start_mjd'], r['id'])):
            if end is None or record['start_mjd'] - end > 2.:
                episodes.append([])
            episodes[-1].append(record)
            end = max(end, record['end_mjd']) if end is not None else record['end_mjd']
        for episode_number, episode in enumerate(episodes, 1):
            partitions = defaultdict(list)
            for record in episode:
                partitions[str(assignments.get(record['id'], 'shared'))].append(record)
            for label, subset in sorted(partitions.items()):
                start = min(r['start_mjd'] for r in subset)
                date = Time(start, format='mjd').isot[:10]
                identifier = f'bg_{date}_{grating}-{filt}_e{episode_number:02d}_{safe_component(label)}'
                groups.append(dict(id=identifier, target=target, grating=grating, filter=filt,
                    start_mjd=start, end_mjd=max(r['end_mjd'] for r in subset),
                    pointings=sorted(subset, key=lambda r: (r['start_mjd'], r['id'])),
                    weighting='equal pointing/slit measurements', time_gap_days=2.))
    if len({g['id'] for g in groups}) != len(groups):
        raise ValueError('Background labels collide after filename sanitization')
    return groups


def prepare_background_groups(fs_root, records, target):
    """Migrate selections once, preserve products, and publish explicit membership."""
    root = Path(fs_root)
    mapping_file = root / 'background_group_map.json'
    assignments = json.loads(mapping_file.read_text()) if mapping_file.exists() else None
    groups = plan_background_groups(records, target, assignments)
    manifest = root / 'background_groups.json'
    plan = dict(schema_version=1, groups=groups,
                background_map_sha256=digest(mapping_file) if mapping_file.exists() else None)
    if manifest.exists() and json.loads(manifest.read_text()) != plan:
        raise ValueError(f'Background membership changed in {manifest}; archive backgrounds/FS '
                         'and background_groups.json before regrouping (keep FS/L2b and pointings)')
    migrated = set()
    for group in groups:
        destination = fs_background_root(root) / group['id']
        destination.mkdir(parents=True, exist_ok=True)
        selection = destination / 'FS_bkg_override.txt'
        migrations = []
        legacy_selection = root / 'backgrounds' / group['id'] / 'FS_bkg_override.txt'
        if not selection.exists() and legacy_selection.is_file():
            selection.write_bytes(legacy_selection.read_bytes())
        if not selection.exists():
            rows = []
            for record in group['pointings']:
                local = root / 'pointings' / record['id'] / 'diagnostics' / 'FS_bkg_override.txt'
                shared = root / 'diagnostics' / 'FS_bkg_override.txt'
                # Archived selections remain usable if migration was interrupted.
                candidates = [local, local.with_suffix('.txt.migrated'), shared,
                              shared.with_suffix('.txt.migrated')]
                source = next((p for p in candidates if p.is_file()), None)
                if source:
                    marks, _ = diag.read_bkg_override(source, root.parent.name,
                        group['grating'], fallback_target=target)
                    values = [(-1 if marks.get(s) == -1 else int(marks.get(s) is True))
                              for s in diag.GRADIENT_SLITS]
                    migrations.append(dict(pointing_id=record['id'], source=str(source), sha256=digest(source)))
                    if source.suffix != '.migrated':
                        migrated.add(source)
                else:
                    values = [1] * len(diag.GRADIENT_SLITS)
                rows.append(record['id'] + ' ' + ' '.join(map(str, values)))
            selection.write_text('# 1: mask sources; 0: exclude; -1: whole valid slit.\n'
                '# One independent background measurement per pointing/slit.\n'
                'pointing_id ' + ' '.join(diag.GRADIENT_SLITS) + '\n' + '\n'.join(rows) + '\n')
            (destination / 'selection_migration.json').write_text(json.dumps(migrations, indent=2) + '\n')
        (destination / 'members.json').write_text(json.dumps(group, indent=2) + '\n')
        for record in group['pointings']:
            pointing_root = root / 'pointings' / record['id']
            (pointing_root / 'background_group.json').write_text(json.dumps(dict(
                background_group_id=group['id'], directory=f'backgrounds/FS/{group["id"]}',
                selection=f'backgrounds/FS/{group["id"]}/FS_bkg_override.txt'), indent=2) + '\n')
    # All selections are copied before retiring the previous active tables.
    for path in migrated:
        backup = path.with_suffix('.txt.migrated')
        if backup.exists():
            if backup.read_bytes() != path.read_bytes():
                backup = path.with_name(path.name + '.' + digest(path)[:12] + '.migrated')
        if not backup.exists():
            path.rename(backup)
        elif backup.read_bytes() == path.read_bytes():
            path.unlink()  # Identical recoverable copy already exists.
    for directory in [root / 'diagnostics', *(root / 'pointings' / r['id'] / 'diagnostics' for r in records)]:
        if directory.exists():
            (directory / 'BACKGROUND_PRODUCTS_MOVED.txt').write_text(
                'Background selection and final fits now live under backgrounds/FS/.\n'
                'See FS/background_groups.json and each pointing/background_group.json.\n'
                'Older plots/curves here are retained as legacy products, not used for subtraction.\n')
    manifest.write_text(json.dumps(plan, indent=2) + '\n')
    return groups


def read_group_selection(path, group):
    """Require exactly one complete, valid row for every member pointing."""
    rows = {}
    header = None
    for line in Path(path).read_text().splitlines():
        fields = line.split('#', 1)[0].split()
        if not fields:
            continue
        if header is None:
            header = fields
            if header != ['pointing_id', *diag.GRADIENT_SLITS]:
                raise ValueError(f'{path}: expected pointing_id and four slit columns')
            continue
        if len(fields) != 5 or any(v not in ('-1', '0', '1') for v in fields[1:]) or fields[0] in rows:
            raise ValueError(f'{path}: invalid or duplicate pointing selection: {line}')
        rows[fields[0]] = dict(zip(diag.GRADIENT_SLITS, map(int, fields[1:])))
    expected = {r['id'] for r in group['pointings']}
    if set(rows) != expected:
        raise ValueError(f'{path}: selection rows do not match background membership')
    return rows


def fit_background_group(fs_root, group, *, detect_traces=True, jbt_background=True,
                         grating_smoothing_um=None, grating_smoothing_fraction=None,
                         prism_smoothing_fraction=diag.DEFAULT_PRISM_SMOOTHING_FRACTION, full_yrange=False, include_l2=False,
                         high_smoothing_fraction=diag.DEFAULT_H_SMOOTHING_FRACTION,
                         medium_smoothing_fraction=diag.DEFAULT_M_SMOOTHING_FRACTION):
    """Measure every pointing/slit once; pool selected measurements before fitting."""
    root = Path(fs_root)
    destination = fs_background_root(root) / group['id']
    legacy_selection = root / 'backgrounds' / group['id'] / 'FS_bkg_override.txt'
    destination.mkdir(parents=True, exist_ok=True)
    if not (destination / 'FS_bkg_override.txt').exists() and legacy_selection.is_file():
        (destination / 'FS_bkg_override.txt').write_bytes(legacy_selection.read_bytes())
    members = destination / 'members.json'
    if not members.exists():
        members.write_text(json.dumps(group, indent=2) + '\n')
    output = destination
    output.mkdir(parents=True, exist_ok=True)
    override = destination / 'FS_bkg_override.txt'
    selection = read_group_selection(override, group)
    print(f'Background {group["id"]}: using {override}', flush=True)
    records, profiles, spectra, marks, input_stats, stretch = [], [], [], {}, [], []
    figure = Figure(figsize=(19, 4 * (len(group['pointings']) + 1)))
    FigureCanvasAgg(figure)
    axes = figure.subplots(len(group['pointings']) + 1, 4, squeeze=False)
    styles = ['-', '--', '-.', ':']
    for row, pointing in enumerate(group['pointings']):
        pid = pointing['id']
        label = f'P{row + 1}'
        paths = sorted((root / 'pointings' / pid / 'L3').glob('*_s2d.fits'))
        if not paths:
            raise FileNotFoundError(f'No S2Ds for background member {pid}')
        by_slit = {}
        for path in paths:
            h = fits.getheader(path)
            if (h['GRATING'].upper(), h['FILTER'].upper()) != (group['grating'], group['filter']):
                continue
            for slit in bg.read_slit_pixels(path):
                if slit.name not in diag.GRADIENT_SLITS or not slit.calibrated:
                    continue
                if slit.name in by_slit:
                    raise ValueError(f'Duplicate {pid}/{slit.name} S2Ds; archive stale L3 products')
                by_slit[slit.name] = (path, slit)
        for column, name in enumerate(diag.GRADIENT_SLITS):
            axis = axes[row, column]
            key = f'{label}/{name}'
            mark = selection[pid][name]
            marks[key] = -1 if mark == -1 else bool(mark)
            axis.set(title=f'{label}: {name}' + (' — DO NOT USE' if mark == 0 else ''),
                     xlabel='Linear spatial row fraction', ylabel='Median brightness [MJy/sr]')
            if name not in by_slit:
                axis.text(.5, .5, 'No calibrated coverage', ha='center', transform=axis.transAxes)
                continue
            path, slit = by_slit[name]
            stat = path.stat()
            input_stats.append(dict(file=str(path.resolve()), size=stat.st_size, mtime_ns=stat.st_mtime_ns))
            try:
                x, _, values, interval = diag.profile(slit)
            except ValueError as error:
                axis.text(.5, .5, str(error), ha='center', transform=axis.transAxes)
                continue
            if include_l2:
                for l2file in sorted((root / 'pointings' / pid / 'L2b').glob('*_s2d.fits')):
                    for original in bg.read_slit_pixels(l2file):
                        if original.name == name and original.calibrated:
                            try:
                                l2x, _, l2values, _ = diag.profile(original)
                            except ValueError:
                                continue
                            axis.plot(l2x, l2values, color='gray', lw=.7, alpha=.3)
            if full_yrange or mark != 0:
                stretch.append(values[np.isfinite(values)])
            trace = diag.diagnostic_trace(slit) if detect_traces else dict(detected=False, status='disabled')
            mask = np.zeros(slit.brightness.shape[0], bool) if mark == -1 else diag.trace_row_mask(trace, slit.brightness.shape[0])
            trace['masked_source_rows'] = np.flatnonzero(mask).tolist()
            _, excluded = bg.spatial_pixel_mask(slit)
            usable = np.flatnonzero(~excluded)
            masked = values.copy()
            masked[mask[usable[0]:usable[-1] + 1]] = np.nan
            flatness = diag.spatial_flatness(x, masked)
            flatness['trace_masked'] = bool(trace['detected']) and mark != -1
            score = flatness.get('fractional_departure')
            metric_label = f'{100 * score:.1f}%' if score is not None else 'undefined'
            axis.set_xlabel('Linear spatial row fraction\nSpatial non-flatness: ' + metric_label)
            profiles.append((key, x, masked))
            axis.plot(x, values, color=diag.SLIT_COLORS[name], ls='--' if mark == 0 else styles[row % len(styles)])
            if mark == 0:
                axis.set_facecolor('#fff0f0')
            if trace['detected']:
                origin, span = usable[0], usable[-1] - usable[0]
                axis.axvline((trace['center'] - origin) / span, color='tab:green', ls=':')
                if mark != -1:
                    lo, hi = [(bound - origin) / span for bound in trace['bounds_flux_rows']]
                    axis.axvspan(lo, hi, color='tab:green', alpha=.18, label='Mask: ±3 Gaussian σ')
                    axis.legend(fontsize=7)
            records.append(dict(pointing_id=pid, label=label, slit=name, value=mark,
                                file=str(path.resolve()), trace=trace, range_um=interval,
                                grating=group['grating'], filter=group['filter'],
                                excluded_from_background=mark == 0, spatial_flatness=flatness))
            if mark != 0:
                try:
                    wave, spectrum = diag.spatial_median_spectrum(slit, extra_excluded_rows=mask)
                except ValueError as error:
                    print(f'{pid}/{name}: no usable background spectrum: {error}', flush=True)
                else:
                    spectra.append((key, wave, spectrum))
    if stretch and any(v.size for v in stretch):
        values = np.concatenate(stretch)
        lo, hi = float(values.min()), float(values.max())
        pad = max((hi - lo) * .05, abs(lo) * .01, 1e-6)
        for axis in axes[:-1].ravel():
            axis.set_ylim(lo - pad, hi + pad)
    # Four slit panels per pointing, then two wide panels for the common fit.
    grid_spec = axes[-1, 0].get_subplotspec().get_gridspec()
    for axis in axes[-1]:
        axis.remove()
    spatial_axis = figure.add_subplot(grid_spec[-1, :2])
    spectral_axis = figure.add_subplot(grid_spec[-1, 2:])
    for key, x, values in profiles:
        label, name = key.split('/')
        spatial_axis.plot(x, values, color=diag.SLIT_COLORS[name],
                          ls=styles[(int(label[1:]) - 1) % len(styles)],
                          alpha=1. if marks[key] else .10, label=key + (' excluded' if not marks[key] else ''))
    x, median, _ = diag.median_good_profiles(profiles, marks)
    if median is not None:
        spatial_axis.plot(x, median, color='black', lw=2, label='Shared median background')
    spatial_axis.set(title='Selected pointing/slit measurements', xlabel='Linear spatial row fraction',
                     ylabel='Median brightness [MJy/sr]')
    spatial_axis.legend(fontsize=7)
    for key, wave, values in spectra:
        label, name = key.split('/')
        spectral_axis.plot(wave, values, color=diag.SLIT_COLORS[name],
            ls=styles[(int(label[1:]) - 1) % len(styles)], lw=.8, alpha=.55, label=key)
    wave, median = diag.combined_median_spectrum(spectra)
    prefix = group['grating'] + '_' + group['filter']
    curve = destination / (prefix + '_smoothed_bkg.csv')
    if not len(wave) or not np.any(np.isfinite(median)):
        if curve.exists():
            curve.replace(curve.with_suffix('.csv.unavailable'))
        raise ValueError(f'No selected usable background measurements for {group["id"]}')
    scale = diag.background_smoothing_for_grating(group['grating'], wave, median,
        prism_smoothing_fraction=prism_smoothing_fraction, high_smoothing_fraction=high_smoothing_fraction,
        medium_smoothing_fraction=medium_smoothing_fraction, grating_smoothing_um=grating_smoothing_um,
        grating_smoothing_fraction=grating_smoothing_fraction)
    background_model = None
    if scale is not None:
        filled, interpolated, background_model = diag.smooth_background_spline(
            wave, median, scale, return_model=True)
    else:
        filled, interpolated = diag.interpolate_background_gaps(wave, median)
    counts = np.sum([np.isfinite(diag.interpolate_valid_runs(w, v, wave)) for _, w, v in spectra], axis=0)
    np.savetxt(destination / (prefix + '_median_bkg.csv'), np.column_stack((wave, median, counts)),
        delimiter=',', header='wavelength_um,median_bkg_MJy_sr,n_measurements', comments='')
    np.savetxt(curve, np.column_stack((wave, filled, interpolated.astype(int), counts)), delimiter=',',
        header='wavelength_um,median_bkg_MJy_sr,interpolated,n_measurements', comments='')
    spectral_axis.plot(wave, np.where(np.isfinite(median), filled, np.nan), color='black', lw=2, label='Shared fitted background')
    if np.any(interpolated):
        spectral_axis.plot(wave, np.where(interpolated, filled, np.nan), color='black', ls='--', lw=2, label='Interpolated gaps')
    extrapolated = diag.plot_background_extrapolation(
        spectral_axis, group['grating'], group['filter'], wave, filled, background_model)
    if jbt_background and input_stats:
        try:
            predicted_wave, total, _ = diag.predicted_jbt_background(fits.getheader(input_stats[0]['file']), output / 'jbt_cache', {})
            keep = (predicted_wave >= wave.min()) & (predicted_wave <= wave.max())
            spectral_axis.plot(predicted_wave[keep], total[keep], color='purple', ls='--', lw=.7, label='JBT predicted total')
        except Exception as error:
            print(f'JBT unavailable for {group["id"]}: {error}', flush=True)
    requested_fraction = (prism_smoothing_fraction if group['grating'] == 'PRISM' else
                          high_smoothing_fraction if group['grating'].endswith('H') else medium_smoothing_fraction)
    if group['grating'] != 'PRISM' and grating_smoothing_fraction is not None:
        requested_fraction = grating_smoothing_fraction
    if scale is None:
        smoothing_label = 'Smoothing disabled'
    elif group['grating'] != 'PRISM' and grating_smoothing_um is not None:
        smoothing_label = f'Fixed smoothing scale: {scale:.2g} μm'
    else:
        smoothing_label = f'Smooth continuum: {100 * requested_fraction:g}% of measured span ({scale:.2g} μm)'
    spectral_axis.set(title=prefix + ': shared background spectrum\n' + smoothing_label,
                      xlabel='Wavelength [μm]', ylabel='Brightness [MJy/sr]')
    # Individual spectra and JBT are comparisons, not scale references.
    # Follow the fitted black curve (including interpolated gaps), with 25%
    # headroom and a zero baseline, so outliers cannot flatten its appearance.
    fitted_values = np.concatenate((filled[np.isfinite(filled)], extrapolated))
    if fitted_values.size:
        lower = min(0., float(extrapolated.min()) - .05 * np.ptp(extrapolated)) if extrapolated.size else 0.
        spectral_axis.set_ylim(lower, max(1.25 * float(fitted_values.max()), 1e-6))
    else:
        spectral_axis.set_ylim(bottom=0)
    spectral_axis.legend(fontsize=7)
    labels = '\n'.join(f'P{i + 1}: {p["id"]}' for i, p in enumerate(group['pointings']))
    figure.suptitle(group['id'] + '\n' + labels, fontsize=10)
    figure.tight_layout(rect=(0, 0, 1, max(.7, .96 - .025 * len(group['pointings']))))
    figure.savefig(output / f'L2_L3_spatial_gradients_{group["grating"].upper()}.png', dpi=150)
    figure.clear()
    metadata = dict(background_group_id=group['id'], grating=group['grating'], filter=group['filter'],
        units='MJy/sr', contributing_slits=[s[0] for s in spectra],
        weighting='equal pointing/slit measurement at each wavelength; union coverage',
        background_override_table=str(override.resolve()), override_sha256=digest(override),
        members_sha256=digest(destination / 'members.json'), inputs=input_stats,
        smoothing_um=scale, measured_wavelength_span_um=float(np.ptp(wave[np.isfinite(median)])),
        high_smoothing_fraction=high_smoothing_fraction,
        medium_smoothing_fraction=medium_smoothing_fraction, prism_smoothing_fraction=prism_smoothing_fraction,
        source_mask_gaussian_sigma=3., extrapolation=False,
        uncertainty='not estimated; science ERR unchanged')
    curve.with_suffix('.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (output / 'gradient_summary.json').write_text(json.dumps(records, indent=2) + '\n')
    (output / 'diagnostic_settings.json').write_text(json.dumps(dict(metadata,
        grating_smoothing_um=scale if group['grating'] != 'PRISM' else None,
        grating_smoothing_fraction=grating_smoothing_fraction,
        prism_smoothing_fraction=prism_smoothing_fraction, detect_traces=detect_traces), indent=2) + '\n')
    columns = ['pointing_id', 'label', 'slit', 'value', 'non_flatness_percent',
               'trace_detected', 'trace_fwhm_rows', 'file']
    with (output / 'spatial_flatness.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for record in records:
            metric = record['spatial_flatness'].get('fractional_departure')
            writer.writerow({**{k: record[k] for k in ('pointing_id', 'label', 'slit', 'value', 'file')},
                'non_flatness_percent': '' if metric is None else metric * 100,
                'trace_detected': record['trace']['detected'],
                'trace_fwhm_rows': record['trace'].get('fwhm')})
    print(f'Shared background: {curve}', flush=True)
    return str(curve)


def build_background_groups(fs_root, records, target, **settings):
    groups = prepare_background_groups(fs_root, records, target)
    for group in groups:
        fit_background_group(fs_root, group, **settings)
    from nirspec_ninja.subtract_background.pool_backgrounds import dedicated_fs_pointing, pool_combined_backgrounds
    science = Path(fs_root).resolve().parent
    if dedicated_fs_pointing(science) is not None:
        pool_combined_backgrounds(science, **settings)
    return groups


def load_background_plan(fs_root):
    root = Path(fs_root)
    plan = json.loads((root / 'background_groups.json').read_text())
    mapping = root / 'background_group_map.json'
    current = digest(mapping) if mapping.exists() else None
    if plan.get('background_map_sha256') != current:
        raise ValueError('Background group map changed; rebuild group membership and refit backgrounds')
    return plan


def assign_background_groups(rows, fs_root):
    """Map each IFU exposure to exactly one explicit background group.

    Runtime epoch keys become group IDs, so separate groups always receive
    independent detector-level subtraction before IFU combination.
    """
    manifest = Path(fs_root) / 'background_groups.json'
    if not manifest.exists():
        return rows
    groups = load_background_plan(fs_root)['groups']
    lookup = {}
    for group in groups:
        for pointing in group['pointings']:
            for identity in pointing.get('exposure_ids', [exposure_identity(f) for f in pointing['files']]):
                key = (group['grating'], group['filter'], identity)
                if key in lookup and lookup[key] != group['id']:
                    raise ValueError(f'Ambiguous background membership for {identity}')
                lookup[key] = group['id']
    result = []
    for row in rows:
        partitions = defaultdict(list)
        for file in row['files']:
            key = (row['grating'], row['filter'], exposure_identity(file))
            if key not in lookup:
                raise ValueError(f'No background group for IFU exposure {file}; rebuild FS products')
            partitions[lookup[key]].append(file)
        for identifier, files in partitions.items():
            result.append(dict(row, files=files, observing_epoch=row.get('observing_epoch', row['epoch']),
                               epoch=identifier, background_group=identifier))
    for row in result:
        count = len({r['background_group'] for r in result if (r['grating'], r['filter']) == (row['grating'], row['filter'])})
        row['method'] = 'detector' if count > 1 else 'cube'
    return result


def plan_background_epochs(files, fs_root, assignments=None):
    """Keep legacy epoch labels, using explicit groups to resolve nearby dates."""
    from nirspec_ninja.pipeline.epochs import plan_epochs
    if not (Path(fs_root) / 'background_groups.json').exists():
        return plan_epochs(files, assignments)
    dates = {}
    for filename in files:
        h = fits.getheader(filename)
        sequence = '/'.join(str(h[k]).zfill(n) for k, n in
                            (('PROGRAM', 5), ('OBSERVTN', 3), ('VISIT', 3)))
        date = str(h['DATE-OBS'])
        dates[sequence] = min(date, dates.get(sequence, date))
    dates.update(assignments or {})
    # Every date label is now explicit; actual background routing is governed
    # by exposure/group membership, not the legacy adjacent-date ambiguity rule.
    return plan_epochs(files, dates)


def validate_group_fit(directory, grating, filt):
    """Reject fitted curves after membership, selection, or S2D inputs change."""
    directory = Path(directory)
    curve = directory / f'{grating}_{filt}_smoothed_bkg.csv'
    metadata = curve.with_suffix('.json')
    if not curve.is_file() or not metadata.is_file():
        raise FileNotFoundError(f'Missing shared background: {curve}; rerun FS diagnostics')
    saved = json.loads(metadata.read_text())
    planned = [g for g in load_background_plan(fs_root_for_group(directory))['groups'] if g['id'] == directory.name]
    if len(planned) != 1 or planned[0] != json.loads((directory / 'members.json').read_text()):
        raise ValueError(f'Stale shared background {curve}: global and group membership disagree')
    for filename, key in [('members.json', 'members_sha256'), ('FS_bkg_override.txt', 'override_sha256')]:
        if saved.get(key) != digest(directory / filename):
            raise ValueError(f'Stale shared background {curve}: {filename} changed; rerun FS diagnostics')
    for item in saved.get('inputs', []):
        stat = Path(item['file']).stat()
        if (stat.st_size, stat.st_mtime_ns) != (item['size'], item['mtime_ns']):
            raise ValueError(f'Stale shared background {curve}: S2D input changed; rerun FS diagnostics')
