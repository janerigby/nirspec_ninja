#!/usr/bin/env python3
"""Regenerate fixed-slit gradient diagnostics from existing LEGGOS L2/L3 files."""
import argparse
import math
import json
from pathlib import Path
from nirspec_ninja.diagnostics import fs_gradients as diag
from nirspec_ninja.subtract_background.paths import fs_background_root, fs_root_for_group


def group_for_job(directory):
    """Recover group membership from the plan when members.json is missing."""
    member_file = directory / 'members.json'
    if member_file.is_file():
        return json.loads(member_file.read_text())
    if directory.parent.name != 'backgrounds' and not (
            directory.parent.name == 'FS' and directory.parent.parent.name == 'backgrounds'):
        return None
    manifest = fs_root_for_group(directory) / 'background_groups.json'
    if manifest.is_file():
        return next((g for g in json.loads(manifest.read_text())['groups']
                     if g['id'] == directory.name), None)
    return None


def discover_jobs(root):
    """Infer product target names, preserving separate target/position folders."""
    jobs = []
    canonical = list(root.glob('**/backgrounds/FS/*/members.json'))
    legacy = [p for p in root.glob('**/FS/backgrounds/*/members.json')
              if not (p.parents[3] / 'backgrounds' / 'FS' / p.parent.name).exists()]
    for member_file in sorted(canonical + legacy):
        group = json.loads(member_file.read_text())
        jobs.append((member_file.parent, group['target']))
    # A saved plan still defines jobs if measurement directories were removed
    # or a previous migration stopped before publishing members.json.
    known = {(fs_root_for_group(directory), directory.name) for directory, _ in jobs}
    for manifest in sorted(root.glob('**/FS/background_groups.json')):
        for group in json.loads(manifest.read_text())['groups']:
            key = (manifest.parent, group['id'])
            if key in known:
                continue
            directory = fs_background_root(manifest.parent) / group['id']
            legacy_directory = manifest.parent / 'backgrounds' / group['id']
            if not (directory / 'FS_bkg_override.txt').is_file() and (legacy_directory / 'FS_bkg_override.txt').is_file():
                directory = legacy_directory
            jobs.append((directory, group['target']))
            known.add(key)
    candidates = (set(root.glob('**/FS/L3')) | set(root.glob('**/FS/????-??-??/L3')) |
                  set(root.glob('**/FS/pointings/*/L3')))
    for l3 in sorted(candidates):
        fs_root = next((p for p in l3.parents if p.name == 'FS'), None)
        if fs_root and (fs_root / 'background_groups.json').exists():
            continue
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
    if fs.parent.name == 'FS' and fs.parent.parent.name == 'backgrounds':
        return fs.parents[2].name
    if fs.parent.name in ('pointings', 'backgrounds'):
        return fs.parent.parent.parent.name
    return fs.parent.name if fs.name == 'FS' else fs.parent.parent.name


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path,
                        default=Path('~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p'),
                        help='Reduction root containing target/FS/L3 directories')
    parser.add_argument('--targets', nargs='+', help='Limit to target/position directory names')
    parser.add_argument('--dry-run', action='store_true', help='List plots without writing them')
    parser.add_argument('--no-jbt', action='store_true', help='Disable predicted JBT total-background overlay')
    parser.add_argument('--include-l2', action='store_true', help='Opt in to L2 overlays in row coordinates')
    parser.add_argument('--full-yrange', action='store_true',
                        help='Include DO NOT USE L3 profiles in the shared slit-panel y-range; background selection is unchanged')
    parser.add_argument('--no-traces', action='store_true', help='Disable diagnostic L3 continuum trace detection')
    parser.add_argument('--use-bkg-overrides', action='store_true',
                        help='Compatibility flag: background override files are always used')
    diag.add_smoothing_arguments(parser)
    args = parser.parse_args(argv)
    root = args.root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f'Reduction root does not exist: {root}')
    jobs = discover_jobs(root)
    if args.targets:
        wanted = {name.casefold() for name in args.targets}
        found = {reduced_name(fs).casefold() for fs, _ in jobs}
        if wanted - found:
            parser.error(f'Target directories with FS products not found: {sorted(wanted - found)}')
        jobs = [(fs, target) for fs, target in jobs if reduced_name(fs).casefold() in wanted]
    if not jobs:
        parser.error(f'No background groups or eligible Level3_*_FS_*_s2d.fits jobs under {root}; '
                     'check FS/background_groups.json and FS/pointings/*/L3')
    if not args.dry_run:
        from nirspec_ninja.diagnostics.fs_gradients import make_fs_gradient_report
    failures = []
    for fs, target in jobs:
        group = group_for_job(fs)
        is_group = group is not None
        destination = (fs_background_root(fs_root_for_group(fs)) / fs.name if is_group else fs / 'diagnostics')
        print(f'{reduced_name(fs)} (product target {target}) -> {destination}', flush=True)
        if args.dry_run:
            continue
        try:
            if is_group:
                from nirspec_ninja.pipeline.fs_background_groups import fit_background_group
                result = fit_background_group(fs_root_for_group(fs), group,
                    jbt_background=not args.no_jbt, detect_traces=not args.no_traces,
                    full_yrange=args.full_yrange, include_l2=args.include_l2,
                    high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing,
                    prism_smoothing_fraction=args.prism_smoothing)
            else:
                result = make_fs_gradient_report(fs, destination, target,
                                                 jbt_background=not args.no_jbt,
                                                 include_l2=args.include_l2, detect_traces=not args.no_traces,
                                                 full_yrange=args.full_yrange,
                                                 high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing,
                                                 prism_smoothing_fraction=args.prism_smoothing)
            if result is None:
                raise RuntimeError('No gradient plot produced')
        except Exception as error:
            failures.append(fs.parent.name)
            print(f'FAILED {fs.parent.name}: {error}', flush=True)
    if args.dry_run:
        print(f'Dry run: {len(jobs)} diagnostic directories; using FS_bkg_override.txt files')
    else:
        print(f'Completed {len(jobs) - len(failures)}/{len(jobs)} target directories.')
    return 1 if failures else 0


if __name__ == '__main__':
    raise SystemExit(main())
