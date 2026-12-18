"""Automatically measure peripheral IFU spectra and compare saved methods."""
from pathlib import Path
import argparse
import json

from nirspec_ninja.subtract_background.peripheral_ifu import measure_target
from nirspec_ninja.subtract_background.compare_backgrounds import locate_method_directories, compare_methods, optional_dedicated_directory


def refresh_background_diagnostics(target, *, cube_dir=None, dedicated_dir=None, fs_dirs=None, measure=True, compare=True, include_other_fs=False, **smoothing):
    """Prepare default FS methods and measure saved NOBG cubes; sky is optional.

    Missing methods are reported, never replaced with fabricated estimates.
    Malformed saved spectra and ambiguous dedicated associations remain errors.
    """
    target = Path(target).expanduser().resolve()
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role
    if BACKGROUND_SUFFIX.search(target.name) or reduction_role(target) == 'bkg':
        return []
    # FS methods, including FS_200, are default measurements even when
    # IFU cubes are unavailable or comparison plotting is disabled.
    from nirspec_ninja.subtract_background.fs_variants import prepare_fs_variants
    prepare_fs_variants(target, **smoothing)
    cube_dir = Path(cube_dir) if cube_dir else target / 'L3'
    if not cube_dir.is_dir() or not any(cube_dir.glob('**/*NOBG*_s3d.fits')):
        return []
    if measure:
        measure_target(target, cube_dir=cube_dir, **smoothing)
    from nirspec_ninja.subtract_background.pool_backgrounds import pool_combined_backgrounds
    pooled = pool_combined_backgrounds(target, measure=measure, **smoothing)
    if not compare:
        return []
    if measure:
        sky = optional_dedicated_directory(target, dedicated_dir)
        if sky is not None:
            from nirspec_ninja.subtract_background.ifu_background import extract_background
            fits_settings = {key: value for key, value in smoothing.items()
                             if key in ('prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')}
            for cube in sorted(sky.rglob('*NOBG*_s3d.fits')):
                if 'BGSUB' in cube.name.upper():
                    continue
                from nirspec_ninja.subtract_background.paths import dedicated_output
                saved = dedicated_output(cube)
                if not any(saved.glob('*_smoothed_bkg.csv')):
                    result = extract_background(cube, **fits_settings)
                    print(f'dedicated IFU pointing: {result["spectrum_path"]}', flush=True)
    roots = locate_method_directories(target, ifu_dir=dedicated_dir)
    if fs_dirs and not pooled and 'FS_no1600' not in roots:
        fs_roots = []
        for directory in fs_dirs:
            directory = Path(directory)
            from nirspec_ninja.subtract_background.paths import fs_background_root
            if fs_background_root(directory).is_dir():
                directory = fs_background_root(directory)
            elif (directory / 'backgrounds').is_dir():
                directory = directory / 'backgrounds'
            elif (directory / 'diagnostics').is_dir():
                directory = directory / 'diagnostics'
            if directory.is_dir() and any(directory.rglob('*_smoothed_bkg.csv')):
                fs_roots.append(directory)
        if fs_roots:
            roots['FS'] = list(dict.fromkeys(fs_roots))
    if len(roots) < 2:
        print(f'Background comparison pending for {target.name}: measured methods = {list(roots)}', flush=True)
        return []
    for method, directories in roots.items():
        directories = directories if isinstance(directories, (list, tuple)) else [directories]
        print(f'{target.name} comparison input — {method}: ' + ', '.join(map(str, directories)), flush=True)
    missing = {'FS', 'FS_no1600', 'FS_200', 'peripheral IFU', 'dedicated IFU pointing'} - set(roots)
    if missing:
        print(f'{target.name}: unavailable comparison methods: {", ".join(sorted(missing))}', flush=True)
    outputs = compare_methods(roots, target / 'backgrounds' / 'comparisons', target_name=target.name,
        include_other_fs=include_other_fs,
        **{key: value for key, value in smoothing.items() if key in (
            'prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')})
    for path in outputs:
        print(f'Background comparison: {path}', flush=True)
    return outputs


def main(argv=None):
    """Measure/compare every saved science-cube target, without any reduction."""
    from nirspec_ninja.subtract_background.peripheral_ifu import add_peripheral_arguments, peripheral_settings
    from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('--output-root', type=Path, required=True, help='Existing Reduced_v3.0p directory')
    parser.add_argument('--targets', nargs='+', help='Optional reduced-directory names; default: all PIDs with cubes')
    parser.add_argument('--dry-run', action='store_true')
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument('--comparison-only', action='store_true', help='Reuse existing CSVs without remeasuring peripheral IFU')
    stages.add_argument('--measure-only', action='store_true', help='Measure peripheral IFU without comparison plots')
    add_peripheral_arguments(parser)
    add_smoothing_arguments(parser)
    from nirspec_ninja.subtract_background.compare_backgrounds import add_plot_arguments
    add_plot_arguments(parser)
    args = parser.parse_args(argv)
    root = args.output_root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f'Reduction directory does not exist: {root}')
    if args.peripheral_pixels < 1 or args.peripheral_regions < 1 or not 0 <= args.peripheral_min_distance < float('inf'):
        parser.error('Peripheral pixel/region counts must be positive; minimum distance must be nonnegative and finite')
    targets = [p for p in sorted(root.iterdir()) if p.is_dir() and (p / 'L3').is_dir()
               and not BACKGROUND_SUFFIX.search(p.name) and reduction_role(p) != 'bkg'
               and any((p / 'L3').rglob('*NOBG*_s3d.fits'))]
    if args.targets:
        missing = set(args.targets) - {p.name for p in targets}
        if missing:
            parser.error(f'No science NOBG cubes for {sorted(missing)}')
        targets = [p for p in targets if p.name in args.targets]
    print(f'{len(targets)} science targets with saved NOBG cubes; no PID filter')
    rows = []
    for target in targets:
        print(target)
        if args.dry_run:
            continue
        try:
            paths = refresh_background_diagnostics(target, measure=not args.comparison_only,
                compare=not args.measure_only, include_other_fs=args.include_other_fs, **peripheral_settings(args),
                prism_smoothing_fraction=args.prism_smoothing,
                high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
            rows.append(dict(target=target.name, status='ok', comparison_plots=list(map(str, paths))))
        except Exception as error:
            rows.append(dict(target=target.name, status='failed', error=f'{type(error).__name__}: {error}'))
            print(f'{target.name}: FAILED: {error}', flush=True)
        (root / 'background_methods_summary.json').write_text(json.dumps(rows, indent=2) + '\n')
    if any(row['status'] == 'failed' for row in rows):
        raise RuntimeError('Some targets failed; see background_methods_summary.json')


if __name__ == '__main__':
    main()
