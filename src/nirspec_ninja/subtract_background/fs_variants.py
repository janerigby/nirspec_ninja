"""Prepare science-only FS comparisons and slit-restricted subtraction backgrounds.

Use reviewed slit extraction and equal-weight pooling. Comparison pools exclude
sky; subtraction retains eligible sky slits. Original FS fits are preserved.
"""
from collections import defaultdict
import json
from pathlib import Path

from . import pool_backgrounds as pools
from .pool_publication import pool_reader
from nirspec_ninja.pipeline.fs_background_groups import load_background_plan
from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role

INDEX = 'fs_method_variants.json'


@pool_reader
def load_variant_roots(target, *, validate_inputs=True, methods=None, config=None, validate_products=True):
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
    roots = {method: [target / p for p in paths] for method, paths in saved['directories'].items()
             if methods is None or method in methods}
    if config:
        roots = {method: [p for p in paths if (p / ('_'.join(config) + '_smoothed_bkg.json')).is_file()]
                 for method, paths in roots.items()}
    for paths in roots.values():
        for directory in paths:
            if not validate_products:
                continue
            if not any(directory.glob('*_median_bkg.csv')) or not any(directory.glob('*_smoothed_bkg.csv')):
                raise FileNotFoundError(f'Missing FS method variant: {directory}; run background_diagnostics to update backgrounds')
            if validate_inputs:
                try:
                    pools.validate_pool(directory, config, fallback_inputs=saved['inputs'])
                except ValueError as error:
                    raise ValueError(f'Stale FS method variants: {error}; run background_diagnostics') from error
    return roots


def prepare_fs_variants(target, *, plan=None, transaction=None, force=False, **settings):
    """Prepare slit choices with the shared membership/extraction engine."""
    from .pool_plan import make_pool_plan, write_fs_products
    from .pool_publication import PoolTransaction
    target = Path(target).expanduser().resolve()
    if BACKGROUND_SUFFIX.search(target.name) or reduction_role(target) == 'bkg':
        return {}
    plan = plan or make_pool_plan(target)
    if not plan.sources:
        if any((target / 'backgrounds/FS').glob('bg*/*_median_bkg.csv')):
            raise FileNotFoundError(f'Missing reviewed FS membership: {target / "FS/background_groups.json"}')
        return {}
    if transaction is None:
        with PoolTransaction(plan.target) as publication:
            return prepare_fs_variants(target, plan=plan, transaction=publication, force=force, **settings)
    specifications = [
        ('comparison_FS', 'FS', True, 'backgrounds/FS_scipointings'),
        ('comparison_FS_no1600', 'FS_no1600', True, 'backgrounds/FS_no1600_scipointings'),
        ('FS_no1600', 'FS_no1600', False, 'backgrounds/FS_no1600/pooled'),
        ('comparison_FS_200', 'FS_200', True, 'backgrounds/FS_200_scipointings'),
        ('FS_200', 'FS_200', False, 'backgrounds/FS_200/pooled'),
    ]
    smoothing = {k: v for k, v in settings.items() if k in (
        'prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')}
    directories, unavailable, inputs = defaultdict(list), [], []
    for config in sorted(plan.configurations):
        products, missing = write_fs_products(plan, config, specifications, transaction,
                                              smoothing=smoothing, force=force)
        unavailable.extend(missing)
        for key, paths in products.items():
            directories[key].extend(paths)
            for directory in paths:
                metadata = transaction.path(directory) / ('_'.join(config) + '_smoothed_bkg.json')
                inputs.extend(json.loads(metadata.read_text())['inputs'])
    transaction.index(plan.target / 'backgrounds' / INDEX, dict(status='ok',
        directories={key: [str(p.relative_to(plan.target)) for p in paths] for key, paths in directories.items()},
        unavailable=unavailable, inputs=pools.unique_inputs(inputs)))
    return dict(directories)


def subtraction_directory(fs_root, row, *, method='FS_no1600'):
    """Choose the prepared slit-restricted subtraction pool for this science group."""
    if method not in ('FS_no1600', 'FS_200'):
        raise ValueError(f'Unknown slit-restricted FS method: {method}')
    fs_root = Path(fs_root)
    return _select_variant(pools.pool_owner(fs_root.parent), fs_root, row, method)


@pool_reader
def _select_variant(owner, fs_root, row, method):
    roots = load_variant_roots(owner, validate_inputs=False, methods=(method,), validate_products=False)
    group = next(g for g in load_background_plan(fs_root, config=(row['grating'], row['filter']))['groups'] if g['id'] == row['background_group'])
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
    pools.validate_pool(matches[0], (row['grating'], row['filter']))
    return matches[0]


