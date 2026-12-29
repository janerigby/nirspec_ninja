"""Pool science and dedicated-sky FS measurements for subtraction and comparisons.

FS inputs retain equal weight per reviewed pointing/slit. Peripheral inputs
retain equal weight per cube estimate, with each spatial sampling kept separate.
Sunburst/WAZ FS subtraction uses these pools, including the selected sky slits.
Peripheral estimates remain comparison products.
"""
from nirspec_ninja.pipeline.cube_layout import combined_manifests
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
from functools import lru_cache

import numpy as np
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from nirspec_ninja.diagnostics import fs_gradients as diag
from nirspec_ninja.pipeline.fs_background_groups import (
    load_background_plan, read_group_selection,
)
from . import fs_background as fs
from .paths import fs_background_root
from .pool_publication import pool_reader


@lru_cache(maxsize=512)
def _file_digest(path, size, mtime_ns, ctime_ns):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def fingerprint(path, *, scope=None):
    path = Path(path).resolve()
    if scope is not None:
        if 'slits' in scope:
            rows = [line.split('#', 1)[0].split() for line in path.read_text().splitlines()]
            rows = [r for r in rows if r]
            selected = {r[0]: dict(zip(rows[0][1:], r[1:])) for r in rows[1:]}
            saved = {p: {slit: selected[p][slit] for slit in scope['slits']} for p in scope['pointings']}
        else:
            saved = json.loads(path.read_text())
        if 'settings' in scope:
            saved = {key: saved.get(key, True) for key in scope['settings']}
        elif 'group' in scope:
            saved = next((g for g in saved['groups'] if g['id'] == scope['group']), None)
            if saved is None:
                raise ValueError(f'Missing reviewed group {scope["group"]} in {path}')
        elif 'slits' not in scope:
            saved = {p: saved[p] for p in scope['pointings'] if p in saved}
        digest = hashlib.sha256(json.dumps(saved, sort_keys=True).encode()).hexdigest()
        return dict(path=str(path), sha256=digest, scope=scope)
    stat = path.stat()
    digest = _file_digest(str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    return dict(path=str(path), sha256=digest)


def unique_inputs(inputs):
    return list({(i['path'], json.dumps(i.get('scope'), sort_keys=True)): i for i in inputs}.values())


def validate_pool(directory, config=None, *, fallback_inputs=()):
    paths = ([Path(directory) / ('_'.join(config) + '_smoothed_bkg.json')] if config else
             sorted(Path(directory).glob('*_smoothed_bkg.json')))
    if not paths:
        raise FileNotFoundError(f'Missing pool metadata: {directory}')
    for path in paths:
        metadata = json.loads(path.read_text())
        for item in metadata.get('inputs', fallback_inputs):
            if fingerprint(item['path'], scope=item.get('scope')) != item:
                raise ValueError(f'Stale pooled background input: {item["path"]}')


def pool_current(directory, config, *, smoothing, members, method=None):
    path = Path(directory) / ('_'.join(config) + '_smoothed_bkg.json')
    try:
        saved = json.loads(path.read_text())
        key, default = (('prism_smoothing_fraction', diag.DEFAULT_PRISM_SMOOTHING_FRACTION) if config[0] == 'PRISM'
                        else ('high_smoothing_fraction', diag.DEFAULT_H_SMOOTHING_FRACTION) if config[0].endswith('H')
                        else ('medium_smoothing_fraction', diag.DEFAULT_M_SMOOTHING_FRACTION))
        if (not isinstance(saved.get('smoothing'), dict)
                or saved['smoothing'].get(key, default) != smoothing.get(key, default)
                or saved.get('members') != members or 'inputs' not in saved):
            return False
        if method and saved.get('source') != method:
            return False
        if method in ('FS', 'FS_no1600', 'FS_200') and not any('scope' in i for i in saved.get('inputs', [])):
            return False  # Upgrade broad old dependency records once.
        validate_pool(directory, config)
        for suffix in ('_median_bkg.csv', '_smoothed_bkg.csv', '_measurement_counts.csv'):
            if not (Path(directory) / ('_'.join(config) + suffix)).is_file():
                return False
        return True
    except (OSError, ValueError, KeyError, StopIteration):
        return False


def effective_smoothing(directory, config, requested):
    path = Path(directory) / ('_'.join(config) + '_smoothed_bkg.json')
    saved = json.loads(path.read_text()).get('smoothing', {}) if path.is_file() else {}
    return dict(saved, **requested) if isinstance(saved, dict) else dict(requested)


def combined_sources(target, *, inventory=None):
    """Use recorded mosaic membership, never infer members from similar names."""
    target = Path(target)
    from nirspec_ninja.pipeline.combined_cubes import mosaic_target
    family_root = target.parent / mosaic_target(target.name)
    result = defaultdict(set)
    manifests = sorted(set(combined_manifests(target) + combined_manifests(family_root)))
    for manifest in manifests:
        saved = json.loads(manifest.read_text())
        config = (saved['grating'].upper(), saved['filter'].upper())
        for name in saved['sources']:
            if Path(name).name != name or name in ('.', '..', manifest.parent.parent.name):
                raise ValueError(f'Invalid combined source in {manifest}: {name}')
            result[config].add(name)
    # A first mosaic also needs a pool: do not require an older mosaic manifest.
    recorded = result
    result = defaultdict(set)
    from .dedicated_background import _family
    from nirspec_ninja.pipeline.combined_cubes import is_background_target
    target = Path(target)
    for sibling in sorted(target.parent.iterdir()):
        if not sibling.is_dir() or is_background_target(sibling.name) or _family(sibling.name) != _family(target.name):
            continue
        files = inventory.files.get(sibling.name, []) if inventory else (sibling / 'L2b/sci').glob('*_cal.fits')
        for path in files:
            h = inventory.headers[str(Path(path).resolve())] if inventory else fits.getheader(path)
            result[str(h['GRATING']).upper(), str(h['FILTER']).upper()].add(sibling.name)
    return result or recorded


def dedicated_fs_pointing(target):
    """Find the reviewed sky sibling even before its L3 products exist."""
    from .dedicated_background import _family
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX
    target = Path(target)
    if BACKGROUND_SUFFIX.search(target.name):
        return None
    family = _family(target.name)
    if family not in ('SUNBURST', 'WAZ'):
        return None
    candidates = [p for p in target.parent.iterdir() if p.is_dir()
                  and BACKGROUND_SUFFIX.search(p.name) and _family(p.name) == family]
    if family == 'SUNBURST':
        candidates = [p for p in candidates if p.name.upper() == 'SUNBURST1SKY']
    if len(candidates) > 1:
        raise ValueError(f'Ambiguous dedicated FS sky pointing for {target}: {candidates}')
    return candidates[0] if candidates else None


def pool_owner(target, *, sources=None):
    """Store a shared family pool once, independently of the requesting pointing."""
    target = Path(target).resolve()
    from nirspec_ninja.pipeline.combined_cubes import mosaic_target
    sources = combined_sources(target) if sources is None else sources
    if any(len(names) > 1 for names in sources.values()):
        return target.parent / mosaic_target(target.name)
    return target


def fs_measurements(root, group, *, pixel_sources=None):
    """Re-extract selected slit measurements using the existing FS calculation."""
    directory = fs_background_root(root) / group['id']
    override = directory / 'FS_bkg_override.txt'
    selection = read_group_selection(override, group)
    settings_file = directory / 'diagnostic_settings.json'
    if not settings_file.is_file():
        settings_file = directory / 'diagnostics/diagnostic_settings.json'
    if not settings_file.is_file():
        raise FileNotFoundError(f'Missing FS fit settings: {directory}; refit FS backgrounds first')
    settings = json.loads(settings_file.read_text())
    inputs = [fingerprint(override), fingerprint(settings_file)]
    spectra, skipped = [], []
    for record in group['pointings']:
        seen = set()
        for path in sorted((root / 'pointings' / record['id'] / 'L3').glob('*_s2d.fits')):
            header = fits.getheader(path)
            if (header['GRATING'].upper(), header['FILTER'].upper()) != (group['grating'], group['filter']):
                continue
            inputs.append(fingerprint(path))
            for slit in fs.read_slit_pixels(path):
                if slit.name not in diag.GRADIENT_SLITS or not slit.calibrated:
                    continue
                if slit.name in seen:
                    raise ValueError(f'Duplicate S2D for {record["id"]}/{slit.name}')
                seen.add(slit.name)
                mark = selection[record['id']][slit.name]
                if mark == 0:
                    continue
                label = f'{root.parent.name}/{record["id"]}/{slit.name}'
                try:
                    diag.profile(slit)
                except ValueError as error:
                    skipped.append(dict(measurement=label, reason=str(error)))
                    continue
                trace = (diag.diagnostic_trace(slit) if settings.get('detect_traces', True)
                         else dict(detected=False, status='disabled'))
                mask = (np.zeros(slit.brightness.shape[0], bool) if mark == -1
                        else diag.trace_row_mask(trace, slit.brightness.shape[0]))
                try:
                    wave, values = diag.spatial_median_spectrum(slit, extra_excluded_rows=mask)
                except ValueError as error:
                    skipped.append(dict(measurement=label, reason=str(error)))
                else:
                    spectra.append((record['id'], label, wave, values))
                    if pixel_sources is not None:
                        pixel_sources[label] = (slit, mask)
        if not seen:
            raise FileNotFoundError(f'No calibrated S2Ds for background member {record["id"]}')
    return spectra, inputs, skipped


def subtraction_pool_directory(fs_root, row):
    """Return the validated science + dedicated-sky FS pool for subtraction."""
    target = Path(fs_root).resolve().parent
    owner = pool_owner(target)
    return _select_fs_pool(owner, Path(fs_root), row)


@pool_reader
def _select_fs_pool(owner, fs_root, row):
    target = Path(fs_root).resolve().parent
    roots = load_pooled_roots(owner, validate_inputs=False, methods=('FS',), validate_products=False)
    if 'FS' not in roots:
        sources = combined_sources(target).get((row['grating'], row['filter']), set())
        if dedicated_fs_pointing(target) is not None or len(sources) > 1:
            raise FileNotFoundError(f'Missing contemporaneous FS pool for {target}; '
                                    'run background_diagnostics to prepare reviewed FS pools')
        return None
    group = next(g for g in load_background_plan(fs_root, config=(row['grating'], row['filter']))['groups']
                 if g['id'] == row['background_group'])
    wanted = {p['id'] for p in group['pointings']}
    matches = []
    for directory in roots['FS']:
        metadata = directory / f'{row["grating"]}_{row["filter"]}_smoothed_bkg.json'
        if not metadata.is_file():
            continue
        saved = json.loads(metadata.read_text())
        local = {p['id'] for p in saved['members'] if p['source_directory'] == target.name}
        if wanted <= local:
            matches.append(directory)
    if len(matches) != 1:
        raise ValueError(f'Expected one science + sky FS pool for {group["id"]}; found {len(matches)}')
    validate_pool(matches[0], (row['grating'], row['filter']))
    return matches[0]


def write_pool(directory, config, spectra, *, method, inputs, members, skipped, smoothing,
               pixel_sources=None, pixel_estimates=None, transaction=None, metadata_extra=None, force=False):
    """Take a median on the existing gap-preserving union grid; fit afterward."""
    logical_directory = Path(directory)
    smoothing = effective_smoothing(directory, config, smoothing)
    if not force and pool_current(directory, config, smoothing=smoothing, members=members, method=method):
        return logical_directory
    if transaction is not None:
        directory = transaction.output(directory)
    wave, median = diag.combined_median_spectrum(spectra)
    if not len(wave) or np.isfinite(median).sum() < 2:
        raise ValueError(f'No usable pooled {method} measurements for {directory}')
    scale = diag.background_smoothing_for_grating(config[0], wave, median, **smoothing)
    smooth, gaps = (diag.smooth_background_spline(wave, median, scale) if scale is not None
                    else diag.interpolate_background_gaps(wave, median))
    directory.mkdir(parents=True, exist_ok=True)
    stem = directory / '_'.join(config)
    # Keep the established spectrum schemas; extra provenance belongs in JSON.
    np.savetxt(str(stem) + '_median_bkg.csv', np.column_stack((wave, median)),
               delimiter=',', header='wavelength_um,median_bkg_MJy_sr', comments='')
    np.savetxt(str(stem) + '_smoothed_bkg.csv', np.column_stack((wave, smooth, gaps.astype(int))),
               delimiter=',', header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
    counts = np.sum([np.isfinite(diag.interpolate_valid_runs(w, v, wave)) for _, w, v in spectra], axis=0)
    np.savetxt(str(stem) + '_measurement_counts.csv', np.column_stack((wave, counts)),
               delimiter=',', header='wavelength_um,n_measurements', comments='', fmt=['%.18e', '%d'])
    spatial_counts = None
    if pixel_sources:
        spatial_counts = sum((diag.spatial_pixel_counts(pixel_sources[label][0], wave,
                            extra_excluded_rows=pixel_sources[label][1]) for label, _, _ in spectra),
                             np.zeros(len(wave), dtype=int))
    elif pixel_estimates and len(pixel_estimates) == len(spectra):
        spatial_counts = np.zeros(len(wave), dtype=int)
        for w, values, n_pixels in pixel_estimates:
            right = np.clip(np.searchsorted(w, wave), 0, len(w) - 1)
            left = np.maximum(right - 1, 0)
            nearest = np.where(np.abs(w[left] - wave) <= np.abs(w[right] - wave), left, right)
            valid = np.isfinite(diag.interpolate_valid_runs(w, values, wave))
            spatial_counts[valid] += n_pixels[nearest[valid]].astype(int)
    count_path = Path(str(stem) + '_spatial_pixel_counts.csv')
    if spatial_counts is not None:
        np.savetxt(count_path, np.column_stack((wave, spatial_counts)), delimiter=',',
                   header='wavelength_um,n_spatial_pixels', comments='', fmt=['%.18e', '%d'])
    else:
        count_path.unlink(missing_ok=True)
    metadata = dict(source=method, pooled=True, grating=config[0], filter=config[1],
                    weighting=('equal selected pointing/slit measurements' if method in ('FS', 'FS_no1600', 'FS_200')
                               else 'equal unsmoothed peripheral cube estimates'),
                    estimator='median of aligned valid measurements; smoothing after pooling',
                    smoothing_um=scale, smoothing=smoothing, inputs=inputs,
                    members=members, measurements=[s[0] for s in spectra], skipped=skipped,
                    spatial_pixel_counts=('sum of valid source spatial pixels per wavelength; '
                        'peripheral counts use nearest native wavelength bin; not independent samples'),
                    units='MJy/sr', uncertainty='not estimated; resampling correlations excluded')
    metadata.update(metadata_extra or {})
    Path(str(stem) + '_smoothed_bkg.json').write_text(json.dumps(metadata, indent=2) + '\n')
    figure = Figure(figsize=(12, 5), layout='constrained'); FigureCanvasAgg(figure)
    axis = figure.subplots()
    for label, w, v in spectra:
        axis.step(w, v, where='mid', alpha=.25, lw=.6)
    axis.step(wave, median, where='mid', color='gray', lw=.8, label='Pooled median')
    axis.plot(wave, smooth, color={'FS': 'black', 'FS_no1600': '#0072B2', 'FS_200': '#CC79A7'}.get(method, 'green'), label='Pooled fit')
    axis.set(title=f'{method}: {directory.name}', xlabel='Wavelength (μm)', ylabel='MJy/sr')
    axis.legend(); axis.grid(alpha=.2)
    figure.savefig(str(stem) + '_pooled_diagnostics.png', dpi=150)
    print(f'Pooled {method}: {len(spectra)} measurements -> {logical_directory}', flush=True)
    return logical_directory


@pool_reader
def load_pooled_roots(target, *, validate_inputs=True, methods=None, config=None, validate_products=True):
    """Read completed pools; only saved-spectrum comparisons may omit source checks."""
    index = Path(target) / 'backgrounds/pooling.json'
    if not index.is_file():
        return {}
    saved = json.loads(index.read_text())
    if saved.get('status') != 'ok':
        raise ValueError(f'Incomplete pooled backgrounds for {target}; rerun background_diagnostics')
    roots = {method: [Path(target) / path for path in paths]
             for method, paths in saved['directories'].items() if methods is None or method in methods}
    if config:
        roots = {method: [p for p in paths if (p / ('_'.join(config) + '_smoothed_bkg.json')).is_file()]
                 for method, paths in roots.items()}
    for directories in roots.values():
        for directory in directories:
            if not validate_products:
                continue
            if not any(directory.glob('*_median_bkg.csv')) or not any(directory.glob('*_smoothed_bkg.csv')):
                raise FileNotFoundError(f'Missing pooled spectra in {directory}; rerun background_diagnostics')
            if validate_inputs:
                try:
                    validate_pool(directory, config, fallback_inputs=saved['inputs'])
                except ValueError as error:
                    raise ValueError(f'Stale pooled backgrounds: {error}; rerun background_diagnostics') from error
    return roots


def pool_combined_backgrounds(target, *, measure=False, plan=None, transaction=None, force=False, **settings):
    """Prepare shared FS/peripheral pools using the common observing plan."""
    from .pool_plan import make_pool_plan, write_fs_products
    from .pool_publication import PoolTransaction
    plan = plan or make_pool_plan(target)
    target, sources = plan.target, plan.sources
    if not sources or (not plan.combined and dedicated_fs_pointing(target) is None):
        return {}
    if measure:
        from .peripheral_ifu import measure_target
        for name in sorted(set.union(*sources.values())):
            measure_target(target.parent / name, force=force, **settings)
    if transaction is None:
        with PoolTransaction(target) as publication:
            return pool_combined_backgrounds(target, plan=plan, transaction=publication, force=force, **settings)
    smoothing = {k: v for k, v in settings.items() if k in (
        'prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')}
    directories, all_inputs = defaultdict(list), []
    for config, names in sorted(sources.items()):
        episodes = plan.configurations[config]['episodes']
        products, _ = write_fs_products(plan, config,
            [('FS', 'FS', False, 'backgrounds/FS/pooled')], transaction, smoothing=smoothing, force=force)
        directories['FS'].extend(products.get('FS', []))
        for directory in products.get('FS', []):
            metadata = transaction.path(directory) / ('_'.join(config) + '_smoothed_bkg.json')
            all_inputs.extend(json.loads(metadata.read_text())['inputs'])
        peripheral = defaultdict(list)
        peripheral_inputs = defaultdict(list)
        peripheral_pixels = defaultdict(list)
        for name in sorted(names):
            source = target.parent / name / 'backgrounds/peripheral_IFU'
            # Direct cube-level estimates only: never reuse candidate or pooled products.
            for path in sorted(source.glob('*/' + '_'.join(config) + '_median_bkg.csv')):
                from nirspec_ninja.pipeline.epoch_cubes import current_spectrum
                if not current_spectrum(path):
                    print(f'Using single-epoch peripheral spectra instead of {path}', flush=True)
                    continue
                metadata_path = path.with_name('_'.join(config) + '_smoothed_bkg.json')
                metadata = json.loads(metadata_path.read_text())
                cube = Path(metadata['input_cube'])
                header = fits.getheader(cube)
                start = float(header['EXPSTART'])
                end = float(header['EXPEND'])
                matched = [e for e in episodes if start <= e['end_mjd'] + 1e-6 and end >= e['start_mjd'] - 1e-6
                           and any(r['source_directory'] == name for r in e['pointings'])]
                if len(matched) != 1:
                    raise ValueError(f'{cube}: expected one observing episode, found {len(matched)}; do not pool mixed epochs')
                sampling = re.search(r'XY([0-9]+p[0-9]+)', cube.stem, re.I)
                if not sampling:
                    raise ValueError(f'Cannot identify spatial sampling for {cube}; expected XY0p1-style cube name')
                key = (matched[0]['id'], sampling.group(1).lower())
                table = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
                peripheral[key].append((f'{name}/{cube.stem}', table['wavelength_um'], table['median_bkg_MJy_sr']))
                stats_path = path.with_name('_'.join(config) + '_spatial_stats.csv')
                if stats_path.is_file():
                    stats = np.atleast_1d(np.genfromtxt(stats_path, delimiter=',', names=True))
                    if not np.array_equal(stats['wavelength_um'], table['wavelength_um']):
                        raise ValueError(f'Spatial statistics wavelength grid differs from {path}')
                    peripheral_pixels[key].append((table['wavelength_um'], table['median_bkg_MJy_sr'], stats['n_spaxels']))
                    peripheral_inputs[key].append(fingerprint(stats_path))
                peripheral_inputs[key].extend([fingerprint(path), fingerprint(metadata_path), fingerprint(cube)])
                state = path.parent / 'measurement.json'
                if state.is_file():
                    peripheral_inputs[key].append(fingerprint(state))
        for episode in episodes:
            members = episode['pointings']
            for (epoch, sampling), estimates in sorted(peripheral.items()):
                if epoch != episode['id']:
                    continue
                directory = target / 'backgrounds/peripheral_IFU/pooled' / f'{epoch}_XY{sampling}'
                used_sources = {label.split('/', 1)[0] for label, _, _ in estimates}
                missing_sources = sorted(({r['source_directory'] for r in members} & names) - used_sources)
                if missing_sources:
                    print(f'{target.name}/{epoch}/XY{sampling}: no peripheral estimate for '
                          + ', '.join(missing_sources), flush=True)
                directories['peripheral IFU'].append(write_pool(directory, config, estimates,
                    method='peripheral IFU', inputs=peripheral_inputs[epoch, sampling],
                    members=members, skipped=[dict(source=name, reason='no saved peripheral estimate')
                                              for name in missing_sources], smoothing=smoothing,
                    pixel_estimates=peripheral_pixels[epoch, sampling], transaction=transaction, force=force))
                all_inputs.extend(peripheral_inputs[epoch, sampling])
            if not any(epoch == episode['id'] for epoch, _ in peripheral):
                print(f'{target.name}/{episode["id"]}: no saved peripheral cube estimates', flush=True)
    transaction.index(target / 'backgrounds/pooling.json', dict(status='ok',
        directories={method: [str(p.relative_to(target)) for p in paths] for method, paths in directories.items()},
        inputs=unique_inputs(all_inputs)))
    return dict(directories)
