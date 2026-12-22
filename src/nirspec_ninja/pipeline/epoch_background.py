"""Apply one background per header-derived epoch, reusing unsubtracted cubes."""
from pathlib import Path
import json

from astropy.io import fits

from nirspec_ninja.pipeline.epochs import file_epochs
from nirspec_ninja.subtract_background.fs_background import (
    build_subtracted_cube, clone_spec3_parameters, cube_wavelengths,
    load_diagnostic_background, subtract_cube_background,
)


def background_directory(fs_root, row, *, method='FS'):
    root = Path(fs_root)
    if row.get('background_group'):
        if method in ('FS_no1600', 'FS_200'):
            from nirspec_ninja.subtract_background.fs_variants import subtraction_directory
            return subtraction_directory(root, row, method=method)
        from nirspec_ninja.subtract_background.pool_backgrounds import subtraction_pool_directory
        pooled = subtraction_pool_directory(root, row)
        if pooled is not None:
            return pooled
        from nirspec_ninja.subtract_background.paths import fs_background_root
        directory = fs_background_root(root) / row['background_group']
        legacy = root / 'backgrounds' / row['background_group']
        return directory if directory.exists() or not legacy.is_dir() else legacy
    if (root / 'background_groups.json').exists():
        from nirspec_ninja.pipeline.fs_background_groups import assign_background_groups
        assigned = assign_background_groups([row], root)
        if len(assigned) != 1:
            raise ValueError('Multiple backgrounds for this observing sequence; use explicit exposure/group rows')
        return background_directory(root, assigned[0], method=method)
    if method in ('FS_no1600', 'FS_200'):
        raise ValueError(f'{method} requires reviewed shared background groups')
    epoch_root = root / row['epoch'] if row['method'] == 'detector' else root
    manifest = epoch_root / 'pointing_groups.json'
    if manifest.exists():
        groups = [g for g in json.loads(manifest.read_text())['groups']
                  if (g['grating'], g['filter']) == (row['grating'], row['filter'])]
        if len(groups) == 1:
            return root / 'pointings' / groups[0]['id'] / 'diagnostics'
        raise ValueError(f'{manifest}: {len(groups)} pointings for '
                         f'{row["grating"]}/{row["filter"]}; epoch-wide background '
                         'application requires an explicit reviewed background_provider')
    return epoch_root / 'diagnostics'


def validate_backgrounds(rows, fs_root, *, method='FS'):
    from nirspec_ninja.pipeline.fs_background_groups import assign_background_groups, validate_group_fit
    rows = assign_background_groups(rows, fs_root)
    for row in rows:
        if row.get('background_group'):
            directory = background_directory(fs_root, row, method=method)
            if directory.parent.name != 'pooled':
                validate_group_fit(directory, row['grating'], row['filter'])
        path = background_directory(fs_root, row, method=method) / f'{row["grating"]}_{row["filter"]}_smoothed_bkg.csv'
        if not path.is_file():
            raise FileNotFoundError(f'Missing saved FS background: {path}; '
                                    'prepare and review separate epoch backgrounds before building cubes')


def run_epoch_background(spec3, association_file, context):
    """Spec3 once if NOBG is missing; then cube- or detector-level subtraction.

    A custom provider(grating, filter, wavelength_um, epoch) may supply any
    measured background estimate, independently of the FS CSV implementation.
    """
    from nirspec_ninja.pipeline.execution import check_pipeline_step_statuses, close_pipeline_result
    association = json.loads(Path(association_file).read_text())
    product = association['products'][0]
    base = Path(association_file).resolve().parent
    members = [str((base / m['expname']).resolve()) for m in product['members']
               if m['exptype'].lower() == 'science']
    rows = context['epoch_rows']
    if not context.get('background_provider'):
        from nirspec_ninja.pipeline.fs_background_groups import assign_background_groups
        rows = assign_background_groups(rows, context['fs_root'])
    selected = [dict(r, files=[f for f in r['files'] if f in members]) for r in rows]
    selected = [r for r in selected if r['files']]
    if set(file_epochs(selected)) != set(members):
        raise ValueError('Association members do not match the header epoch plan')
    configurations = {(r['grating'], r['filter']) for r in selected}
    from .background_selection import intervals, episodes, validate_times
    actual_epochs = {config: episodes(intervals(f for r in selected
        if (r['grating'], r['filter']) == config for f in r['files'])) for config in configurations}
    supplied_ranges = getattr(context.get('background_provider'), 'science_epochs', None)
    if isinstance(supplied_ranges, dict):
        actual_epochs = {config: supplied_ranges[config] for config in configurations}
    # Provider keys must never collapse physically separate observing epochs.
    for config in configurations:
        assigned = {}
        for row in selected:
            if (row['grating'], row['filter']) != config:
                continue
            for start, end in intervals(row['files']):
                matches = [i for i, (a, b) in enumerate(actual_epochs[config]) if a <= start and end <= b]
                if len(matches) != 1:
                    raise ValueError('Science exposure has ambiguous epoch membership')
                assigned.setdefault(row['epoch'], set()).update(matches)
        if any(len(indices) != 1 for indices in assigned.values()):
            raise ValueError('One background assignment cannot serve multiple observing epochs')
    # An association subset (e.g. WOPR-only) can contain just one of the epochs.
    for row in selected:
        row['application_method'] = ('cube' if len({r['epoch'] for r in selected
            if (r['grating'], r['filter']) == (row['grating'], row['filter'])}) == 1 else 'detector')
    fs_root = Path(context['fs_root'])
    background_method = context.get('background_method', 'FS')
    def provider(grating, filt, wavelength, epoch):
        matches = [r for r in selected if (r['grating'], r['filter'], r['epoch']) ==
                   (grating, filt, epoch)]
        if not matches:
            raise ValueError(f'No background assignment for {grating}/{filt}/{epoch}')
        return load_diagnostic_background(background_directory(fs_root, matches[0], method=background_method), grating, filt, wavelength)
    raw_provider = context.get('background_provider') or provider
    def provider(grating, filt, wavelength, epoch):
        estimate = raw_provider(grating, filt, wavelength, epoch)
        matching = [r for r in selected if (r['grating'], r['filter'], r['epoch']) == (grating, filt, epoch)]
        start = min(a for r in matching for a, _ in intervals(r['files']))
        ranges = actual_epochs[grating, filt]
        index = next(i for i, (a, b) in enumerate(ranges) if a <= start <= b)
        if not estimate.get('used') or any(not item.get('file') for item in estimate['used']):
            raise ValueError('Background provider must supply files with verifiable temporal provenance')
        for item in estimate['used']:
            validate_times(item['file'], ranges, index)
            item.update(science_files=sorted(f for r in matching for f in r['files']),
                        science_epoch=matching[0].get('observing_epoch', Time(ranges[index][0], format='mjd').isot[:10]),
                        background_epoch=matching[0].get('observing_epoch', Time(ranges[index][0], format='mjd').isot[:10]))
        return estimate
    if not context.get('background_provider'):
        validate_backgrounds(selected, fs_root, method=background_method)
    # Validate all providers before building even a missing NOBG cube.
    import numpy as np
    from astropy.time import Time
    for row in selected:
        provider(row['grating'], row['filter'], np.array([1., 2.]), row['epoch'])
    parameters = clone_spec3_parameters(spec3)
    output = Path(spec3.output_dir)
    def existing_cubes():
        found = {}
        for path in sorted(output.glob(product['name'] + '*_s3d.fits')):
            header = fits.getheader(path)
            key = (header['GRATING'].upper(), header['FILTER'].upper())
            if key in configurations:
                if key in found:
                    raise ValueError(f'Ambiguous NOBG cubes for {key} in {output}')
                found[key] = path
        return found
    cubes = existing_cubes()
    if context.get('rebuild_nobg') or set(cubes) != configurations:
        result = spec3.run(association_file)
        try:
            check_pipeline_step_statuses(result, association_file)
        finally:
            close_pipeline_result(result)
        cubes = existing_cubes()
    if set(cubes) != configurations:
        candidates = sorted(path.name for path in output.glob('*_s3d.fits'))
        raise FileNotFoundError(
            f'Incomplete NOBG cube set for {product["name"]} in {output}; '
            f'expected configurations {sorted(configurations)}, found {sorted(cubes)}. '
            f'Available S3D files: {candidates}')
    for configuration, cube in cubes.items():
        group = [r for r in selected if (r['grating'], r['filter']) == configuration]
        method = group[0]['application_method']
        if method == 'cube':
            epoch = group[0]['epoch']
            estimate = provider(*configuration, cube_wavelengths(cube), epoch)
            name = cube.name.replace('NOBG', context.get('output_tag', 'BGSUB'))
            if name == cube.name:
                raise ValueError(f'Expected NOBG in reference cube name: {cube}')
            print(f'Reusing {cube.name}: cube subtraction, epoch {epoch}', flush=True)
            subtract_cube_background(cube, estimate, cube.with_name(name),
                                     context.get('gap_policy', 'flag'), epoch)
        else:
            print(f'{cube.name}: detector subtraction for epochs '
                  f'{sorted({r["epoch"] for r in group})}; rebuilding BGSUB', flush=True)
            build_subtracted_cube(cube, association_file, parameters,
                                  s2d_files=[], trace_records=None,
                                  background_dir=context['background_dir'], target=context['target'],
                                  gap_policy=context.get('gap_policy', 'flag'),
                                  epoch_by_file=file_epochs(group), background_provider=provider,
                                  output_tag=context.get('output_tag', 'BGSUB'))
