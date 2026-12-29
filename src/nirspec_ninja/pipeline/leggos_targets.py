#!/usr/bin/env python
"""Run the NIRSpec IFU and fixed-slit pipeline for every target directory in Raw_data."""

import time
import argparse
import re
from pathlib import Path

from nirspec_ninja.pipeline import leggos as pipeline
from nirspec_ninja.pipeline.dataset_settings import canonical_target


CORES_TO_USE = 6


def discover_targets(pid_root):
    """Keep each existing raw target/position directory as a separate reduction."""
    groups = {}
    for entry in sorted(Path(pid_root).iterdir()):
        if not entry.is_dir() or not any(entry.rglob('*_uncal.fits')):
            continue
        groups[entry.name] = (canonical_target(entry.name), [entry])
    if not groups:
        raise RuntimeError(f'No target directories with UNCAL files in {pid_root}')
    return groups


def program_id(value):
    value = value.upper().removeprefix('PID')
    if not value.isdigit() or len(value) > 5 or not 0 < int(value) <= 99999:
        raise argparse.ArgumentTypeError('program ID must be a positive integer up to five digits')
    return value.zfill(5)


def discover_programs(input_root, pids=None):
    """Accept a single PID directory or discover PID directories below a parent."""
    root = Path(input_root)
    if re.fullmatch(r'PID\d{5}', root.name):
        programs = [(root.name[3:], root)]
    else:
        programs = [(entry.name[3:], entry) for entry in sorted(root.iterdir())
                    if entry.is_dir() and re.fullmatch(r'PID\d{5}', entry.name)]
    if pids:
        available = dict(programs)
        missing = set(pids) - available.keys()
        if missing:
            raise ValueError(f'PID directories not found under {root}: {sorted(missing)}')
        programs = [(pid, available[pid]) for pid in dict.fromkeys(pids)]
    if not programs:
        raise ValueError(f'No PID directories found in {root}')
    return programs


def main(argv=None):
    parser = argparse.ArgumentParser(description='Reduce existing LEGGOS raw directories into flat target/position output directories.')
    parser.add_argument('--input-root', type=Path, default=Path('/Volumes/Rawdata/Raw_LEGGOS'))
    parser.add_argument('--output-root', type=Path, default=Path(pipeline.dir_outputdata))
    parser.add_argument('--pids', nargs='+', type=program_id,
                        help='Optional program filter; default: all PID directories in --input-root')
    parser.add_argument('--skip-background-subtraction', '--prepare-only',
                        dest='skip_background_subtraction', action='store_true',
                        help='Run calibration, cubes and fixed-slit diagnostics without applying background subtraction (--prepare-only is a legacy alias)')
    parser.add_argument('--background-source', choices=['auto', 'FS', 'FS_no1600', 'FS_200', 'DEDICATED_IFU', 'PERIPHERAL_IFU', 'IFU', 'expected'], default='auto',
                        help='auto prefers contemporaneous dedicated IFU sky, otherwise reviewed FS pools; epochs split at gaps >2 days')
    parser.add_argument('--dedicated-background-dir', type=Path)
    parser.add_argument('--combine-pointings', action=argparse.BooleanOptionalAction, default=True,
                        help='Build all-pointings cubes for auto/FS/IFU backgrounds (default: enabled)')
    parser.add_argument('--targets', nargs='+', help='Raw target/position directory names to reduce')
    parser.add_argument('--no-dedicated-backgrounds', action='store_true',
                        help='Skip Spec2 calibration of dedicated background exposures')
    parser.add_argument('--cores', type=int, default=CORES_TO_USE)
    parser.add_argument('--dry-run', action='store_true', help='show input groups and outputs without reducing')
    parser.add_argument('--no-fs-sources', action='store_true', help='Skip the default discrete-source extraction stage')
    parser.add_argument('--keep-source-intermediates', action='store_true',
                        help='Retain source-only FITS and per-position artifact reports')
    parser.add_argument('--pointing-grouping', choices=['auto', 'visit', 'exposure'], default='auto')
    parser.add_argument('--pointing-separation', type=float, default=1., metavar='ARCSEC')
    from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
    add_smoothing_arguments(parser)
    from nirspec_ninja.subtract_background.peripheral_ifu import add_peripheral_arguments, peripheral_settings
    add_peripheral_arguments(parser)
    from nirspec_ninja.subtract_background.compare_backgrounds import add_plot_arguments
    add_plot_arguments(parser)
    args = parser.parse_args(argv)
    if args.cores < 1:
        parser.error('--cores must be positive')
    if not 0 < args.pointing_separation < float('inf'):
        parser.error('--pointing-separation must be positive and finite')
    start_time = time.monotonic()
    try:
        programs = discover_programs(args.input_root, args.pids)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    jobs = [(pid, output_target, target, roots) for pid, pid_root in programs
            for output_target, (target, roots) in discover_targets(pid_root).items()]
    if args.targets:
        missing = set(args.targets) - {name for _, name, _, _ in jobs}
        if missing:
            parser.error(f'Raw target directories not found: {sorted(missing)}')
        jobs = [job for job in jobs if job[1] in args.targets]
    destinations = [name for _, name, _, _ in jobs]
    if len(set(destinations)) != len(destinations):
        raise ValueError('Multiple raw directories would write to the same output directory')
    # Dedicated cubes and their fitted spectra must exist before arc subtraction.
    from nirspec_ninja.pipeline.combined_cubes import is_background_target
    jobs.sort(key=lambda job: not is_background_target(job[1]))
    for pid, output_target, target, roots in jobs:
        output = args.output_root
        print(f'PID{pid} {output_target}: {", ".join(map(str, roots))} -> {output / output_target}', flush=True)
        print('Stages: extended-source calibration; dedicated backgrounds ' +
              ('skipped' if args.no_dedicated_backgrounds else 'calibrated separately') +
              ('; background subtraction skipped' if args.skip_background_subtraction else f'; background source {args.background_source}'), flush=True)
        if args.dry_run:
            continue
        pipeline.run_pipeline(
            target,
            include_other_fs=args.include_other_fs,
            peripheral_ifu_pixels=args.peripheral_pixels,
            peripheral_ifu_regions_per_pointing=args.peripheral_regions,
            peripheral_ifu_min_distance_arcsec=args.peripheral_min_distance,
            run_bgsub=not args.skip_background_subtraction,
            background_source=args.background_source,
            dedicated_background_dir=args.dedicated_background_dir,
            reduce_dedicated_backgrounds=not args.no_dedicated_backgrounds,
            cube_resolutions=(0.1,),
            cores2use=args.cores,
            input_directories=roots,
            output_root=output,
            output_target=output_target,
            runfs_spec2=True,
            runfs_spec3=True,
            runfs_extract=True,
            runfs_background=False,
            runfs_tracefinding=False,
            runfs_gradients=True,
            runfs_sources=not args.no_fs_sources,
            keep_source_intermediates=args.keep_source_intermediates,
            prism_smoothing_fraction=args.prism_smoothing,
            high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing,
            pointing_grouping=args.pointing_grouping, pointing_separation=args.pointing_separation,
        )

    if args.dry_run:
        return
    if args.combine_pointings and not args.skip_background_subtraction and args.background_source != 'expected':
        from nirspec_ninja.pipeline.combined_cubes import main as combine, discover_combined_jobs
        members = [(name, target) for _, name, target, _ in jobs]
        if discover_combined_jobs(args.output_root, members):
            combine_args = ['--output-root', str(args.output_root), '--targets',
                            *[name for name, _ in members],
                            '--background-source', args.background_source]
            if args.include_other_fs:
                combine_args += ['--include-other-fs']
            if args.dedicated_background_dir:
                combine_args += ['--dedicated-background-dir', str(args.dedicated_background_dir)]
            combine_args += ['--peripheral-pixels', str(args.peripheral_pixels),
                             '--peripheral-regions', str(args.peripheral_regions),
                             '--peripheral-min-distance', str(args.peripheral_min_distance)]
            combine(combine_args)
    from nirspec_ninja.artifacts.leggos import combine_reports
    combine_reports([args.output_root / name / 'L2a' for _, name, _, _ in jobs],
                    args.output_root / 'artifact_scores_all.csv')
    elapsed_seconds = time.monotonic() - start_time
    hours, remainder = divmod(elapsed_seconds, 3600)
    minutes, seconds = divmod(remainder, 60)
    print(
        f"\nCompleted all targets in "
        f"{int(hours):02d}:{int(minutes):02d}:{seconds:05.2f} (HH:MM:SS)."
    )


if __name__ == "__main__":
    main()
