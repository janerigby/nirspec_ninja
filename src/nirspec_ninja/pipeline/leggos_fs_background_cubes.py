#!/usr/bin/env python
"""Build LEGGOS IFU cubes using the saved, reviewed fixed-slit backgrounds.

Discovers existing reductions and defaults to 0.1 arcsec cubes. Existing flat target/position
output directories are retained. Detector1, Spec2, fixed-slit reductions,
and background diagnostics are not rerun unless explicitly preparing epochs.
Existing NOBG cubes are reused. Single epochs use direct cube subtraction;
multiple epochs use separate saved curves before combining corrected CALs.
Separate pointing cubes are retained. Combined cubes are added automatically
for every target/grating/filter shared by multiple reduction directories.

python -u -m nirspec_ninja.pipeline.leggos_fs_background_cubes
python -m nirspec_ninja.pipeline.leggos_fs_background_cubes --dry-run
"""

import argparse
import json
from pathlib import Path

from nirspec_ninja.pipeline import leggos as pipeline
from nirspec_ninja.pipeline.dataset_settings import canonical_target
from nirspec_ninja.pipeline.leggos_targets import program_id


def discover_reduced_targets(output_root, pids=None):
    """Discover CAL-backed target/position directories without consulting raw data."""
    jobs = []
    from nirspec_ninja.pipeline.combined_cubes import is_background_target
    for reduced in sorted(output_root.iterdir()):
        if is_background_target(reduced.name):
            continue
        calibrations = sorted((reduced / 'L2b' / 'sci').glob('*_cal.fits'))
        if not calibrations:
            continue
        if pids:
            programs = {str(pipeline.fits.getheader(path)['PROGRAM']).zfill(5)
                        for path in calibrations}
            if not programs.intersection(pids):
                continue
            if not programs.issubset(set(pids)):
                raise ValueError(f'Mixed selected/unselected programs in {reduced}')
        jobs.append((reduced.name, canonical_target(reduced.name)))
    return jobs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--output-root', type=Path, default=Path(pipeline.dir_outputdata))
    parser.add_argument('--pids', nargs='+', type=program_id,
                        default=None, help='Optional filter using PROGRAM in existing CAL headers')
    parser.add_argument('--targets', nargs='+', help='reduced directory names, e.g. SGAS1110-IFU-POS1')
    parser.add_argument('--cube-resolutions', nargs='+', type=float, default=[0.1])
    parser.add_argument('--combine-pointings', action=argparse.BooleanOptionalAction, default=True,
                        help='Automatically add combined cubes for shared target/grating/filter configurations (default: enabled)')
    parser.add_argument('--grating', type=str.upper,
                        help='Optional restriction on automatically combined gratings; defaults to all')
    parser.add_argument('--gap-policy', choices=['flag', 'withhold'], default='flag')
    parser.add_argument('--dry-run', action='store_true', help='validate inputs and show jobs without reducing')
    parser.add_argument('--epoch-map', type=Path,
                        help='JSON mapping PROGRAM/OBSERVTN/VISIT to reviewed ISO epoch dates')
    parser.add_argument('--rebuild-nobg', action='store_true',
                        help='Rebuild unsubtracted cubes after changing CAL inputs or cube settings')
    parser.add_argument('--prepare-epoch-backgrounds', action='store_true',
                        help='Build pointing S2Ds and shared background groups; review choices before cube subtraction')
    parser.add_argument('--pointing-grouping', choices=['auto', 'visit', 'exposure'], default='auto')
    parser.add_argument('--pointing-separation', type=float, default=1., metavar='ARCSEC')
    args = parser.parse_args(argv)
    if not 0 < args.pointing_separation < float('inf'):
        parser.error('--pointing-separation must be positive and finite')
    if any(not 0 < resolution < float('inf') for resolution in args.cube_resolutions):
        parser.error('cube resolutions must be positive finite values')

    args.output_root = args.output_root.expanduser().resolve()
    if not args.output_root.is_dir():
        parser.error(f'Reduction root does not exist: {args.output_root}')
    jobs = discover_reduced_targets(args.output_root, args.pids)
    if args.targets:
        from nirspec_ninja.pipeline.combined_cubes import is_background_target
        science_targets = [name for name in args.targets if not is_background_target(name)]
        for name in args.targets:
            if is_background_target(name):
                print(f'Skipping dedicated background directory: {name}', flush=True)
        missing = set(science_targets) - {name for name, _ in jobs}
        if missing:
            parser.error('reduced targets with CAL files not found: ' + ', '.join(sorted(missing)))
        jobs = [(name, target) for name, target in jobs if name in science_targets]
    if not jobs:
        parser.error(f'No matching IFU CAL reductions in {args.output_root}')
    from nirspec_ninja.pipeline.combined_cubes import build_combined_cubes, discover_combined_jobs
    combined_jobs = []
    if args.combine_pointings and not args.prepare_epoch_backgrounds:
        for target, grating, filt, members in discover_combined_jobs(args.output_root, jobs):
            if args.grating and grating != args.grating:
                continue
            options = argparse.Namespace(**vars(args))
            options.grating, options.filter = grating, filt
            combined_jobs.append((options, members))
        # Validate every mosaic before starting any individual cube builds.
        for options, members in combined_jobs:
            preflight = argparse.Namespace(**vars(options))
            preflight.dry_run = True
            build_combined_cubes(preflight, members)

    from nirspec_ninja.pipeline.epochs import plan_epochs, write_epoch_table, prepare_epoch_fs
    from nirspec_ninja.pipeline.epoch_background import background_directory, validate_backgrounds
    from nirspec_ninja.pipeline.fs_background_groups import assign_background_groups, plan_background_epochs
    assignments = json.loads(args.epoch_map.read_text()) if args.epoch_map else None
    plans = {}
    table = []
    for name, target in jobs:
        reduced = args.output_root / name
        rows = plan_background_epochs(sorted((reduced / 'L2b' / 'sci').glob('*_cal.fits')), reduced / 'FS', assignments)
        if not args.prepare_epoch_backgrounds:
            rows = assign_background_groups(rows, reduced / 'FS')
        plans[name] = rows
        for row in rows:
            directory = (reduced / 'FS' / 'backgrounds' if args.prepare_epoch_backgrounds else
                         background_directory(reduced / 'FS', row))
            row.update(target=name, background=str(directory / f'{row["grating"]}_{row["filter"]}_smoothed_bkg.csv'))
            table.append(row)
            print(f'{name}: {row["grating"]}/{row["filter"]} {row["sequence"]} '
                  f'{row["start"]} to {row["end"]}: epoch {row["epoch"]}, '
                  f'{row["method"]} subtraction', flush=True)
    table_path = args.output_root / 'background_epochs.csv'
    write_epoch_table(table, table_path)
    print(f'Header epoch preflight: {table_path}', flush=True)
    if args.prepare_epoch_backgrounds:
        if not args.dry_run:
            for name, target in jobs:
                prepare_epoch_fs(target, args.output_root / name, plans[name],
                                 args.pointing_grouping, args.pointing_separation)
        print('Dry run: pointing products and shared background groups would be prepared.' if args.dry_run else
              'FS preparation complete; review shared background groups before cube subtraction.')
        return

    # Validate every job before starting any expensive cube builds.
    for name, target in jobs:
        reduced = args.output_root / name
        validate_backgrounds(plans[name], reduced / 'FS')
        calibrations = sorted((reduced / 'L2b' / 'sci').glob('*_cal.fits'))
        if not calibrations:
            raise FileNotFoundError(f'No IFU Spec2 CAL files in {reduced / "L2b" / "sci"}')
        configurations = set()
        for calibration in calibrations:
            with pipeline.fits.open(calibration) as hdus:
                configurations.add((str(hdus[0].header['GRATING']).upper(),
                                    str(hdus[0].header['FILTER']).upper()))
        for grating, filt in sorted(configurations):
            for row in plans[name]:
                if (row['grating'], row['filter']) == (grating, filt):
                    print(f'{name}: {grating}/{filt} uses {row["background"]}', flush=True)
        print(f'Cube output: {reduced / "L3"}', flush=True)
    if args.dry_run:
        print('Preflight complete; no reductions started.')
        return

    for name, target in jobs:
        print(f'Starting FS-background cubes: {name}', flush=True)
        pipeline.run_pipeline(
            target, reuse_calibrated=True, output_root=args.output_root,
            output_target=name, rundet1=False, runspec2=False, runspec3=True,
            runspec3_PRISM=False, clean_data=False,
            run_bgsub=True, background_source='FS',
            cube_resolutions=tuple(args.cube_resolutions), cores2use=1,
            runfs_spec2=False, runfs_spec3=False, runfs_extract=False,
            runfs_background=True, fs_background_gap_policy=args.gap_policy,
            runfs_tracefinding=False, runfs_gradients=False,
            runfs_sources=False,
            epoch_assignments=assignments, rebuild_nobg=args.rebuild_nobg,
        )
    for options, members in combined_jobs:
        build_combined_cubes(options, members)
    print('Completed FS-background cubes for all selected targets.', flush=True)


if __name__ == '__main__':
    main()
