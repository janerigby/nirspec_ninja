"""Prepare science-only FS comparisons and slit-restricted subtraction backgrounds.

Use reviewed slit extraction and equal-weight pooling. Comparison pools exclude
sky; subtraction retains eligible sky slits. Original FS fits are preserved.
"""
from collections import defaultdict
import json
from pathlib import Path

from . import pool_backgrounds as pools
from nirspec_ninja.pipeline.fs_background_groups import load_background_plan, plan_background_groups
from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role

INDEX = 'fs_method_variants.json'
SCIENCE_POINTING_DIRECTORIES = {
    'comparison_FS': 'FS_scipointings',
    'comparison_FS_no1600': 'FS_no1600_scipointings',
    'comparison_FS_200': 'FS_200_scipointings',
}


def rename_science_pointing_directories(target, *, dry_run=False):
    """Rename saved science-only pools and their local JSON/CSV path references.

    Keep spectra, selections, index keys and file formatting unchanged. Refuse
    to merge old and new directories; references outside backgrounds are not edited.
    """
    background = Path(target) / 'backgrounds'
    moves = [(background / old, background / new)
             for old, new in SCIENCE_POINTING_DIRECTORIES.items()
             if (background / old).is_dir()]
    for source, destination in moves:
        if destination.exists():
            raise FileExistsError(f'Cannot rename {source}: {destination} already exists')
    if dry_run or not moves:
        return moves
    for source, destination in moves:
        source.rename(destination)
    for path in background.rglob('*'):
        if path.is_file() and path.suffix in ('.json', '.csv'):
            original = path.read_bytes()
            updated = original
            for source, destination in moves:
                updated = updated.replace(
                    f'/{source.name}/'.encode(), f'/{destination.name}/'.encode())
            if updated != original:
                path.write_bytes(updated)
    return moves


def load_variant_roots(target, *, validate_inputs=True):
    """Validate products and, normally, their extraction inputs.

    Saved-background comparisons may read completed products without the original
    input files. Subtraction and measurement callers retain input validation.
    """
    target = Path(target)
    index = target / 'backgrounds' / INDEX
    if not index.is_file():
        return {}
    saved = json.loads(index.read_text())
    if saved.get('status') != 'ok':
        raise ValueError(f'Incomplete FS method variants: {index}; run background_diagnostics to update backgrounds')
    for item in saved['inputs'] if validate_inputs else []:
        if pools.fingerprint(item['path']) != item:
            raise ValueError(f'Stale FS method variants: {item["path"]}; run background_diagnostics to update backgrounds')
    roots = {method: [target / p for p in paths] for method, paths in saved['directories'].items()}
    for paths in roots.values():
        for directory in paths:
            if not any(directory.glob('*_median_bkg.csv')) or not any(directory.glob('*_smoothed_bkg.csv')):
                raise FileNotFoundError(f'Missing FS method variant: {directory}; run background_diagnostics to update backgrounds')
    return roots


def prepare_fs_variants(target, **settings):
    """Rebuild science-only FS comparisons and slit-restricted subtraction pools.

    Read source S2Ds, reviewed selections and membership manifests. IFU cubes
    are not remeasured. Empty narrow pools are unavailable, never replaced by FS.
    """
    target = Path(target).expanduser().resolve()
    if BACKGROUND_SUFFIX.search(target.name) or reduction_role(target) == 'bkg':
        return {}
    sources = pools.combined_sources(target)
    combined = bool(sources)
    if not sources:
        plan_path = target / 'FS/background_groups.json'
        if not plan_path.is_file():
            if any((target / 'backgrounds/FS').glob('bg*/*_median_bkg.csv')):
                raise FileNotFoundError(f'Missing reviewed FS membership: {plan_path}')
            return {}
        plan = load_background_plan(target / 'FS')
        if not plan['groups']:
            return {}
        for group in plan['groups']:
            sources[(group['grating'], group['filter'])].add(target.name)
    rename_science_pointing_directories(target)
    index = target / 'backgrounds' / INDEX
    index.parent.mkdir(parents=True, exist_ok=True)
    index.write_text(json.dumps(dict(status='building')) + '\n')
    inputs = [pools.fingerprint(p) for p in (target / 'L3/combined').glob('*/inputs.json')]
    smoothing = {k: v for k, v in settings.items() if k in (
        'prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')}
    directories, unavailable = defaultdict(list), []
    sky = pools.dedicated_fs_pointing(target)
    for config, names in sorted(sources.items()):
        records, extracted, assignments, pixels, skipped, local_inputs = [], {}, {}, {}, [], []
        def extract(source):
            root = source / 'FS'
            plan_path = root / 'background_groups.json'
            local_inputs.append(pools.fingerprint(plan_path))
            mapping = root / 'background_group_map.json'
            if mapping.is_file():
                local_inputs.append(pools.fingerprint(mapping))
                if source != sky:
                    assignments.update(json.loads(mapping.read_text()))
            for group in load_background_plan(root)['groups']:
                if (group['grating'], group['filter']) == config:
                    spectra, provenance, omitted = pools.fs_measurements(root, group, pixel_sources=pixels)
                    local_inputs.extend(provenance); skipped.extend(omitted)
                    yield group, spectra
        for name in sorted(names):
            source = target.parent / name
            if BACKGROUND_SUFFIX.search(name) or reduction_role(source) == 'bkg':
                raise ValueError(f'Dedicated sky cannot be a science comparison member: {name}')
            for group, spectra in extract(source):
                for record in group['pointings']:
                    if record['id'] in extracted:
                        raise ValueError(f'Duplicate science pointing: {record["id"]}')
                    records.append(dict(record, source_directory=name))
                    extracted[record['id']] = [(label, w, v) for pid, label, w, v in spectra if pid == record['id']]
        if not records:
            raise ValueError(f'No science FS pointings for {target.name}/{config}')
        assignments = {r['id']: assignments[r['id']] for r in records if r['id'] in assignments}
        episodes = plan_background_groups(records, target.name, assignments)
        science_members = {e['id']: list(e['pointings']) for e in episodes}
        if sky is not None and sky.name not in names:
            for group, spectra in extract(sky):
                for episode in episodes:
                    # Sky must not bridge or expand science episodes.
                    for record in group['pointings']:
                        if (record['start_mjd'] <= episode['end_mjd'] + 2.
                                and record['end_mjd'] >= episode['start_mjd'] - 2.):
                            identifier = sky.name + '/' + record['id']
                            episode['pointings'].append(dict(record, id=identifier, source_directory=sky.name))
                            extracted[identifier] = [(label, w, v) for pid, label, w, v in spectra if pid == record['id']]
        for episode in episodes:
            for key, method, members, directory in [
                ('comparison_FS', 'FS', science_members[episode['id']], target / 'backgrounds/FS_scipointings' / episode['id']),
                ('comparison_FS_no1600', 'FS_no1600', science_members[episode['id']], target / 'backgrounds/FS_no1600_scipointings' / episode['id']),
                ('FS_no1600', 'FS_no1600', episode['pointings'], target / 'backgrounds/FS_no1600/pooled' / episode['id']),
                ('comparison_FS_200', 'FS_200', science_members[episode['id']], target / 'backgrounds/FS_200_scipointings' / episode['id']),
                ('FS_200', 'FS_200', episode['pointings'], target / 'backgrounds/FS_200/pooled' / episode['id']),
            ]:
                all_spectra = [s for r in members for s in extracted[r['id']]]
                if key.startswith('comparison_') and not combined:
                    # Match native diagnostic order, including coarsest-grid ties.
                    from nirspec_ninja.diagnostics.fs_gradients import GRADIENT_SLITS
                    order = {s[0].rsplit('/', 1)[0]: i for i, s in reversed(list(enumerate(all_spectra)))}
                    slit_order = {name: i for i, name in enumerate(GRADIENT_SLITS)}
                    all_spectra.sort(key=lambda s: (order[s[0].rsplit('/', 1)[0]],
                        slit_order.get(s[0].rsplit('/', 1)[-1], len(slit_order))))
                spectra = [s for s in all_spectra
                           if (method != 'FS_no1600' or not s[0].endswith('/S1600A1'))
                           and (method != 'FS_200' or s[0].rsplit('/', 1)[-1] in ('S200A1', 'S200A2'))]
                if not spectra:
                    unavailable.append(dict(method=key, configuration=list(config), episode=episode['id'],
                                            reason='No usable selected slits remain'))
                    continue
                pools.write_pool(directory, config, spectra, method=method, inputs=local_inputs,
                                 members=members, skipped=skipped, smoothing=smoothing, pixel_sources=pixels)
                metadata_path = directory / ('_'.join(config) + '_smoothed_bkg.json')
                metadata = json.loads(metadata_path.read_text())
                metadata.update(scope='science-only comparison' if key.startswith('comparison_') else 'science + eligible sky subtraction',
                                excluded_slits=(['S200B1', 'S400A1', 'S1600A1'] if method == 'FS_200'
                                                else ['S1600A1'] if method == 'FS_no1600' else []))
                if method == 'FS_200':
                    metadata['allowed_slits'] = ['S200A1', 'S200A2']
                metadata_path.write_text(json.dumps(metadata, indent=2) + '\n')
                directories[key].append(str(directory.relative_to(target)))
        inputs.extend(local_inputs)
    index.write_text(json.dumps(dict(status='ok', directories=dict(directories), unavailable=unavailable,
        inputs=list({i['path']: i for i in inputs}.values())), indent=2) + '\n')
    return {key: [target / p for p in paths] for key, paths in directories.items()}


def subtraction_directory(fs_root, row, *, method='FS_no1600'):
    """Choose the prepared slit-restricted subtraction pool for this science group."""
    if method not in ('FS_no1600', 'FS_200'):
        raise ValueError(f'Unknown slit-restricted FS method: {method}')
    fs_root = Path(fs_root)
    roots = load_variant_roots(fs_root.parent)
    group = next(g for g in load_background_plan(fs_root)['groups'] if g['id'] == row['background_group'])
    wanted = {p['id'] for p in group['pointings']}
    matches = []
    for directory in roots.get(method, []):
        metadata = directory / f'{row["grating"]}_{row["filter"]}_smoothed_bkg.json'
        if not metadata.is_file():
            continue
        saved = json.loads(metadata.read_text())
        local = {p['id'] for p in saved['members'] if p['source_directory'] == fs_root.parent.name}
        if wanted <= local:
            matches.append(directory)
    if len(matches) != 1:
        raise ValueError(f'Expected one usable {method} subtraction pool for {group["id"]}; '
                         f'found {len(matches)}. Regenerate FS variants and review narrow-slit selections.')
    return matches[0]


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=(
        'Rename existing science-pointing FS directories without refitting spectra.'))
    parser.add_argument('targets', nargs='+', type=Path, help='Target directories')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    # Check every target for conflicting destinations before changing any target.
    planned = [(target, rename_science_pointing_directories(target, dry_run=True))
               for target in args.targets]
    for target, moves in planned:
        if not args.dry_run:
            rename_science_pointing_directories(target)
        for source, destination in moves:
            print(f'{source} -> {destination}')
