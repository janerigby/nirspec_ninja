"""Combine calibrated pointings using reviewed FS or dedicated IFU backgrounds."""
from copy import deepcopy
from collections import defaultdict
import json
import re
from pathlib import Path

from nirspec_ninja.pipeline import leggos as pipeline
from nirspec_ninja.pipeline.dataset_settings import canonical_target, BACKGROUND_SUFFIX


def is_background_target(name):
    """Dedicated sky directories are never science mosaic members."""
    return bool(BACKGROUND_SUFFIX.search(name))


def mosaic_target(name):
    """Recognize position suffixes for arbitrary targets, beyond LEGGOS names."""
    target = canonical_target(name)
    if target != name:
        return target
    return re.sub(r'[-_.](?:IFU[-_.])?(?:POS\d+|P\d+|[A-Z])$', '', name,
                  flags=re.IGNORECASE)


def discover_combined_jobs(output_root, jobs):
    """Find shared configurations across pointing directories of each target."""
    groups = defaultdict(list)
    for name, target in jobs:
        if is_background_target(name):
            continue
        target = mosaic_target(name)
        configurations = set()
        for path in (output_root / name / 'L2b' / 'sci').glob('*_cal.fits'):
            header = pipeline.fits.getheader(path)
            if header.get('BKGDTARG', False):
                continue
            configurations.add((str(header['GRATING']).upper(), str(header['FILTER']).upper()))
        for grating, filt in sorted(configurations):
            groups[target, grating, filt].append((name, target))
    return [(target, grating, filt, members)
            for (target, grating, filt), members in sorted(groups.items())
            if len(members) > 1]


def build_combined_cubes(args, jobs):
    """Preflight all inputs before building one grating/filter mosaic per scale.

    Unique background keys force detector-level subtraction before resampling
    whenever the selected inputs use different background measurements. One
    shared dedicated IFU spectrum can serve only one observing epoch. Mixed
    epochs always require distinct validated backgrounds before resampling.
    """
    if args.epoch_map:
        raise ValueError('--epoch-map is retired; observing gaps greater than two days define epochs')
    target = mosaic_target(jobs[0][0])
    source = getattr(args, "background_source", "auto")
    from .background_selection import select_backgrounds
    providers = {}
    rows, files, sources = [], [], []
    configurations = set()
    for name, _ in jobs:
        reduced = args.output_root / name
        selected = []
        for path in sorted((reduced / 'L2b' / 'sci').glob('*_cal.fits')):
            header = pipeline.fits.getheader(path)
            if header.get('BKGDTARG', False):
                continue
            if (str(header['GRATING']).upper() == args.grating
                    and (not getattr(args, 'filter', None)
                         or str(header['FILTER']).upper() == args.filter)):
                selected.append(str(path.resolve()))
                configurations.add((args.grating, str(header['FILTER']).upper()))
        if not selected:
            raise ValueError(f'{name}: no CAL files for {args.grating}')
        if set(files).intersection(selected):
            raise ValueError('Selected directories contain duplicate CAL paths')
        planned, selected_provider = select_backgrounds(
            reduced, sorted((reduced / "L2b/sci").glob("*_cal.fits")),
            source=source, dedicated_dir=getattr(args, "dedicated_background_dir", None))
        for row in planned:
            if (row["grating"], row["filter"]) not in configurations:
                continue
            key = row['observing_epoch'] + '/' + row['selected_background']
            providers[key] = (selected_provider, row["epoch"])
            rows.append(dict(row, epoch=key))
        files.extend(selected)
        sources.append(name)
    if len(configurations) != 1:
        raise ValueError('Combined cubes require exactly one grating/filter configuration')
    # Basenames are used by JWST offset files and detector-background products.
    if len({Path(f).name for f in files}) != len(files):
        raise ValueError('Duplicate CAL filenames across selected pointings')
    grating, filt = next(iter(configurations))
    output = args.output_root / target / 'L3'
    print(f'Combined cube output: {output}; {len(files)} CALs from {len(sources)} pointings', flush=True)
    manifest = dict(target=target, grating=grating, filter=filt, sources=sources,
                    files=files, backgrounds=rows, cube_resolutions=args.cube_resolutions)
    manifest_path = output / f'combined_{grating}-{filt}_inputs.json'
    if manifest_path.exists() and not args.rebuild_nobg:
        previous = json.loads(manifest_path.read_text())
        # NOBG depends on the science inputs and cube settings, not on the
        # subsequently applied background or its provenance representation.
        cube_keys = ('target', 'grating', 'filter', 'sources', 'files', 'cube_resolutions')
        changed = [key for key in cube_keys if previous.get(key) != manifest[key]]
        if changed:
            raise ValueError('Combined NOBG inputs/settings changed (' + ', '.join(changed) +
                             '); use --rebuild-nobg')
    if args.dry_run:
        print('Preflight complete; no combined products written.')
        return
    output.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + '\n')

    def provider(grating, filt, wavelength, epoch):
        selected_provider, original_epoch = providers[epoch]
        return selected_provider(grating, filt, wavelength, original_epoch)

    provider.science_epochs = selected_provider.science_epochs

    offset = pipeline.make_offset_file(target, files, str(output / f'combined_{grating}-{filt}_offsets.asdf'))
    for resolution in args.cube_resolutions:
        # stpipe treats a trailing decimal as a filename extension and strips
        # it when forming output paths. Keep the scale in the basename.
        scale = f'{resolution:g}'.replace('.', 'p')
        product = f'Level3_{target}_COMBINED_{grating}-{filt}_NOBG_SKYALIGN_XY{scale}'
        association = output / (product + '_asn.json')
        pipeline.writel3asn(files, None, str(association), product)
        parameters = deepcopy(pipeline.spec3_param_nested_dict)
        parameters['output_dir'] = str(output)
        parameters['cube_build'].update(coord_system='skyalign', scalexy=resolution,
                                        output_type='band')
        # Deliberately omit historical fixed footprints: the union must fit.
        if offset is not None:
            parameters['cube_build']['offset_file'] = offset
        spec3 = pipeline.Spec3Pipeline()
        pipeline.apply_pipeline_parameters(spec3, parameters)
        pipeline.run_jwst_spec3(spec3, str(association), fs_background_context=dict(
            epoch_rows=rows, background_provider=provider, fs_root=output,
            background_dir=output / f'background_{grating}-{filt}', target=target,
            gap_policy=args.gap_policy, rebuild_nobg=args.rebuild_nobg,
            output_tag=f'BGSUB_{source}' if source in ('FS_no1600', 'FS_200') else 'BGSUB'))

    if not getattr(args, 'run_background_diagnostics', True):
        return
    from nirspec_ninja.pipeline.background_diagnostics import refresh_background_diagnostics
    from nirspec_ninja.subtract_background.peripheral_ifu import peripheral_settings
    refresh_background_diagnostics(args.output_root / target, cube_dir=output,
                                   fs_dirs=[args.output_root / name / 'FS' for name, _ in jobs],
                                   dedicated_dir=getattr(args, 'dedicated_background_dir', None),
                                   include_other_fs=getattr(args, 'include_other_fs', False),
                                   **peripheral_settings(args))


def main(argv=None):
    """Build missing all-pointings cubes from existing CALs, reusing NOBG cubes."""
    import argparse
    from nirspec_ninja.pipeline.background_subtract_IFUcubes import discover_reduced_targets
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('--output-root', type=Path, default=Path(pipeline.dir_outputdata))
    parser.add_argument('--targets', nargs='+', required=True)
    parser.add_argument('--background-source', choices=['auto', 'FS', 'FS_no1600', 'FS_200', 'DEDICATED_IFU', 'PERIPHERAL_IFU', 'IFU'], default='auto')
    parser.add_argument('--dedicated-background-dir', type=Path)
    parser.add_argument('--cube-resolutions', nargs='+', type=float, default=[0.1])
    parser.add_argument('--grating', type=str.upper)
    parser.add_argument('--epoch-map', type=Path)
    parser.add_argument('--gap-policy', choices=['flag', 'withhold'], default='flag')
    parser.add_argument('--rebuild-nobg', action='store_true')
    parser.add_argument('--dry-run', action='store_true')
    from nirspec_ninja.subtract_background.peripheral_ifu import add_peripheral_arguments, peripheral_settings
    add_peripheral_arguments(parser)
    from nirspec_ninja.subtract_background.compare_backgrounds import add_plot_arguments
    add_plot_arguments(parser)
    args = parser.parse_args(argv)
    args.output_root = args.output_root.expanduser().resolve()
    if any(not 0 < r < float('inf') for r in args.cube_resolutions):
        parser.error('cube resolutions must be positive and finite')
    jobs = discover_reduced_targets(args.output_root)
    missing = set(args.targets) - {name for name, _ in jobs}
    if missing:
        parser.error(f'Reduced targets with CAL files not found: {sorted(missing)}')
    jobs = [job for job in jobs if job[0] in args.targets]
    plans = discover_combined_jobs(args.output_root, jobs)
    plans = [p for p in plans if not args.grating or p[1] == args.grating]
    if not plans:
        parser.error('No shared grating/filter configurations across selected science pointings')
    tasks = []
    for _, grating, filt, members in plans:
        options = argparse.Namespace(**vars(args))
        options.grating, options.filter = grating, filt
        preflight = argparse.Namespace(**vars(options))
        preflight.dry_run = True
        build_combined_cubes(preflight, members)
        tasks.append((options, members))
    if not args.dry_run:
        for options, members in tasks:
            build_combined_cubes(options, members)


if __name__ == '__main__':
    main()
