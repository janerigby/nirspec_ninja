#!/usr/bin/env python3
"""Regenerate fixed-slit gradient diagnostics from existing LEGGOS L2/L3 files."""
import argparse
import math
from pathlib import Path


def discover_jobs(root):
    """Infer product target names, preserving separate target/position folders."""
    jobs = []
    candidates = (set(root.glob('**/FS/L3')) | set(root.glob('**/FS/????-??-??/L3')) |
                  set(root.glob('**/FS/pointings/*/L3')))
    for l3 in sorted(candidates):
        if (l3.parent / 'pointing_groups.json').exists() or (l3.parent / 'pointings').is_dir():
            continue  # Legacy combined products must not re-enter diagnostics.
        names = {p.name.removeprefix('Level3_').split('_FS_', 1)[0]
                 for p in l3.glob('Level3_*_FS_*_s2d.fits')}
        if not names:
            continue
        if len(names) != 1:
            raise ValueError(f'Ambiguous product targets in {l3}: {sorted(names)}')
        jobs.append((l3.parent, names.pop()))
    return jobs


def reduced_name(fs):
    if fs.parent.name == 'pointings':
        return fs.parent.parent.parent.name
    return fs.parent.name if fs.name == 'FS' else fs.parent.parent.name


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path,
                        default=Path('~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p'),
                        help='Reduction root containing target/FS/L3 directories')
    parser.add_argument('--crowding-notes', type=Path,
                        default=Path('~/SCIENCE/JWST_Data/LEGGOS/Aperture_placement/FS_crowding_notes.txt'))
    parser.add_argument('--no-crowding-notes', action='store_true',
                        help='Plot without human selection; no good-slit candidate median')
    parser.add_argument('--targets', nargs='+', help='Limit to target/position directory names')
    parser.add_argument('--dry-run', action='store_true', help='List plots without writing them')
    parser.add_argument('--no-jbt', action='store_true', help='Disable predicted JBT total-background overlay')
    parser.add_argument('--include-l2', action='store_true', help='Opt in to L2 overlays in row coordinates')
    parser.add_argument('--full-yrange', action='store_true',
                        help='Include DO NOT USE L3 profiles in the shared slit-panel y-range; background selection is unchanged')
    parser.add_argument('--no-traces', action='store_true', help='Disable diagnostic L3 continuum trace detection')
    parser.add_argument('--use-bkg-overrides', action='store_true',
                        help='Use each object\'s FS/diagnostics/FS_bkg_override.txt instead of the crowding table')
    parser.add_argument('--grating-smoothing', type=float, default=None, metavar='MICRONS',
                        help='Override fractional grating smoothing with a fixed scale in microns')
    parser.add_argument('--grating-smoothing-fraction', type=float, default=.2,
                        help='Grating smoothing scale as a fraction of usable wavelength span (default 0.2)')
    parser.add_argument('--prism-smoothing', type=float, default=.1, metavar='MICRONS',
                        help='PRISM median background robust cubic spline scale in microns (default 0.1)')
    args = parser.parse_args(argv)
    if not math.isfinite(args.grating_smoothing_fraction) or not 0 < args.grating_smoothing_fraction <= 1:
        parser.error('--grating-smoothing-fraction must be finite and in (0, 1]')
    if args.grating_smoothing is not None and (
            not math.isfinite(args.grating_smoothing) or args.grating_smoothing <= 0):
        parser.error('--grating-smoothing must be positive and finite')
    if args.prism_smoothing is not None and (
            not math.isfinite(args.prism_smoothing) or args.prism_smoothing <= 0):
        parser.error('--prism-smoothing must be positive and finite')
    root = args.root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f'Reduction root does not exist: {root}')
    notes = None if args.no_crowding_notes or args.use_bkg_overrides else args.crowding_notes.expanduser().resolve()
    if notes is not None and not notes.is_file():
        parser.error(f'Crowding notes do not exist: {notes}')
    jobs = discover_jobs(root)
    if args.targets:
        wanted = {name.casefold() for name in args.targets}
        found = {reduced_name(fs).casefold() for fs, _ in jobs}
        if wanted - found:
            parser.error(f'Target directories with FS products not found: {sorted(wanted - found)}')
        jobs = [(fs, target) for fs, target in jobs if reduced_name(fs).casefold() in wanted]
    if not jobs:
        parser.error(f'No Level3_*_FS_*_s2d.fits products under {root}')
    if not args.dry_run:
        from nirspec_ninja.diagnostics.fs_gradients import make_fs_gradient_report
    failures = []
    for fs, target in jobs:
        destination = fs / 'diagnostics'
        print(f'{reduced_name(fs)} (product target {target}) -> {destination}', flush=True)
        if args.dry_run:
            continue
        try:
            result = make_fs_gradient_report(fs, destination, target, crowding_notes=notes,
                                             jbt_background=not args.no_jbt,
                                             include_l2=args.include_l2, detect_traces=not args.no_traces,
                                             full_yrange=args.full_yrange,
                                             use_bkg_override=True if args.use_bkg_overrides else
                                                 (False if args.no_crowding_notes else None),
                                             grating_smoothing_um=args.grating_smoothing,
                                             grating_smoothing_fraction=args.grating_smoothing_fraction,
                                             prism_smoothing_um=args.prism_smoothing)
            if result is None:
                raise RuntimeError('No gradient plot produced')
        except Exception as error:
            failures.append(fs.parent.name)
            print(f'FAILED {fs.parent.name}: {error}', flush=True)
    if args.dry_run:
        print(f'Dry run: {len(jobs)} target directories; crowding notes: {notes}')
    else:
        print(f'Completed {len(jobs) - len(failures)}/{len(jobs)} target directories.')
    return 1 if failures else 0


if __name__ == '__main__':
    raise SystemExit(main())
