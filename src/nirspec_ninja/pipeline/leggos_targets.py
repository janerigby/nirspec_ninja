#!/usr/bin/env python
"""Run the NIRSpec IFU and fixed-slit pipeline for every target directory in Raw_data."""

import glob
import os
import time
import argparse
from pathlib import Path

from nirspec_ninja.pipeline import leggos as pipeline


CORES_TO_USE = 6


def discover_targets(pid_root):
    """Keep each existing raw target/position directory as a separate reduction."""
    groups = {}
    known = pipeline.targetlist + ['SPARKLER', 'SUNBURST', 'J1757132']
    for entry in sorted(Path(pid_root).iterdir()):
        if not entry.is_dir() or not any(entry.rglob('*_uncal.fits')):
            continue
        matches = [name for name in known if entry.name.upper() == name.upper()
                   or any(entry.name.upper().startswith(name.upper() + sep)
                          for sep in ('-', '.', '_'))]
        if len(matches) != 1:
            raise ValueError(f'Unrecognized target directory: {entry}')
        groups[entry.name] = (matches[0], [entry])
    if not groups:
        raise RuntimeError(f'No target directories with UNCAL files in {pid_root}')
    return groups


def main(argv=None):
    parser = argparse.ArgumentParser(description='Reduce existing LEGGOS raw directories into flat target/position output directories.')
    parser.add_argument('--input-root', type=Path, default=Path('/Volumes/Rawdata/Raw_LEGGOS'))
    parser.add_argument('--output-root', type=Path, default=Path(pipeline.dir_outputdata))
    parser.add_argument('--pids', nargs='+', default=['03843', '04125'], choices=['03843', '04125'])
    parser.add_argument('--cores', type=int, default=CORES_TO_USE)
    parser.add_argument('--dry-run', action='store_true', help='show input groups and outputs without reducing')
    parser.add_argument('--no-fs-sources', action='store_true', help='Skip the default discrete-source extraction stage')
    parser.add_argument('--keep-source-intermediates', action='store_true',
                        help='Retain source-only FITS and per-position artifact reports')
    parser.add_argument('--pointing-grouping', choices=['auto', 'visit', 'exposure'], default='auto')
    parser.add_argument('--pointing-separation', type=float, default=1., metavar='ARCSEC')
    from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
    add_smoothing_arguments(parser)
    args = parser.parse_args(argv)
    if args.cores < 1:
        parser.error('--cores must be positive')
    if not 0 < args.pointing_separation < float('inf'):
        parser.error('--pointing-separation must be positive and finite')
    start_time = time.monotonic()
    jobs = [(pid, output_target, target, roots) for pid in dict.fromkeys(args.pids)
            for output_target, (target, roots) in discover_targets(args.input_root / f'PID{pid}').items()]
    destinations = [name for _, name, _, _ in jobs]
    if len(set(destinations)) != len(destinations):
        raise ValueError('Multiple raw directories would write to the same output directory')
    for pid, output_target, target, roots in jobs:
        output = args.output_root
        print(f'PID{pid} {output_target}: {", ".join(map(str, roots))} -> {output / output_target}', flush=True)
        if args.dry_run:
            continue
        pipeline.run_pipeline(
            target,
            run_bgsub=False,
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
