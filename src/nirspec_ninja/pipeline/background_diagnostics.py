"""Update NIRSpec sky backgrounds, force remeasurement, or compare saved spectra."""
from pathlib import Path
import argparse
import json

from nirspec_ninja.subtract_background.peripheral_ifu import measure_target
from nirspec_ninja.subtract_background.paths import spectrum_files
from nirspec_ninja.subtract_background.compare_backgrounds import locate_method_directories, compare_methods, optional_dedicated_directory


def refresh_background_diagnostics(target, *, cube_dir=None, dedicated_dir=None, fs_dirs=None, measure=True, compare=True, include_other_fs=False, force_remeasure=False, compare_saved_backgrounds=False, plots_only=False, report_details=None, **smoothing):
    """Prepare default FS methods and measure saved NOBG cubes; sky is optional.

    Missing methods are reported, never replaced with fabricated estimates.
    Malformed saved spectra and ambiguous dedicated associations remain errors.
    """
    target = Path(target).expanduser().resolve()
    if plots_only:
        compare_saved_backgrounds = True
        measure = False
    if force_remeasure and not measure:
        raise ValueError('force_remeasure requires IFU measurement')
    if compare_saved_backgrounds and (force_remeasure or not compare):
        raise ValueError('Saved-background comparisons cannot remeasure backgrounds or omit comparisons')
    measurement_settings = dict(smoothing)
    if force_remeasure:
        measurement_settings['force'] = True
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role
    if BACKGROUND_SUFFIX.search(target.name) or reduction_role(target) == 'bkg':
        return []
    if plots_only:
        from nirspec_ninja.subtract_background.distant_sky import replot_candidates
        import shutil
        for state in sorted((target / 'backgrounds/peripheral_IFU').glob('*/measurement.json')):
            saved = json.loads(state.read_text())
            if saved.get('status') != 'ok':
                continue
            diagnostic = replot_candidates(state.parent / 'regions')
            stem = saved['smoothed_csv'].removesuffix('_smoothed_bkg.csv')
            shutil.copy2(diagnostic, state.parent / (stem + '_peripheral_IFU_diagnostics.png'))
    # FS methods, including FS_200, are default measurements even when
    # IFU cubes are unavailable or comparison plotting is disabled.
    pooled = {}
    if not compare_saved_backgrounds:
        from nirspec_ninja.subtract_background.fs_variants import prepare_fs_variants
        from nirspec_ninja.subtract_background.pool_plan import make_pool_plan
        from nirspec_ninja.subtract_background.pool_publication import PoolTransaction
        from nirspec_ninja.subtract_background.pool_backgrounds import pool_combined_backgrounds
        plan = make_pool_plan(target)
        with PoolTransaction(plan.target) as transaction:
            prepare_fs_variants(target, plan=plan, transaction=transaction, force=force_remeasure, **smoothing)
            cube_dir = Path(cube_dir) if cube_dir else target / 'L3'
            if not cube_dir.is_dir() or not any(cube_dir.glob('**/*NOBG*_s3d.fits')):
                return []
            if measure:
                measure_target(target, cube_dir=cube_dir, **measurement_settings)
            pooled = pool_combined_backgrounds(target, measure=measure, plan=plan,
                transaction=transaction, **measurement_settings)
    if not compare:
        return []
    if dedicated_dir is None:
        from .background_selection import sky_directories
        if len(sky_directories(target)) > 1:
            print(f'{target.name}: comparison skipped: several dedicated sky pointings; '
                  'select an epoch-specific dedicated_dir for comparison. '
                  'Validated subtraction assignments are unchanged.', flush=True)
            return []
    if measure and not compare_saved_backgrounds:
        sky = optional_dedicated_directory(target, dedicated_dir)
        if sky is not None:
            from nirspec_ninja.subtract_background.ifu_background import extract_background
            fits_settings = {key: value for key, value in smoothing.items()
                             if key in ('prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')}
            from .epoch_cubes import measurement_cubes
            for cube in measurement_cubes(sky):
                if 'BGSUB' in cube.name.upper():
                    continue
                from nirspec_ninja.subtract_background.paths import dedicated_output
                saved = dedicated_output(cube)
                if force_remeasure or not any(saved.glob('*_smoothed_bkg.csv')):
                    result = extract_background(cube, **fits_settings)
                    print(f'dedicated IFU pointing: {result["spectrum_path"]}', flush=True)
    roots = locate_method_directories(target, ifu_dir=dedicated_dir, saved_only=compare_saved_backgrounds)
    if report_details is not None:
        report_details['measured_methods'] = list(roots)
    if fs_dirs and not pooled and 'FS_no1600' not in roots:
        fs_roots = []
        for directory in fs_dirs:
            directory = Path(directory)
            from nirspec_ninja.subtract_background.paths import fs_background_root
            if fs_background_root(directory).is_dir():
                directory = fs_background_root(directory)
            if directory.is_dir() and spectrum_files(directory, '*_smoothed_bkg.csv'):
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
        **({'plots_only': True} if plots_only else {}),
        **{key: value for key, value in smoothing.items() if key in (
            'prism_smoothing_fraction', 'high_smoothing_fraction', 'medium_smoothing_fraction')})
    for path in outputs:
        print(f'Background comparison: {path}', flush=True)
    return outputs


def main(argv=None, *, legacy_summary=False):
    """Measure/compare every saved science-cube target, without any reduction."""
    from nirspec_ninja.subtract_background.peripheral_ifu import add_peripheral_arguments, peripheral_settings
    from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('--output-root', type=Path, required=True, help='Existing Reduced_v3.0p directory')
    parser.add_argument('--targets', nargs='+', help='Optional reduction-directory names; default: all eligible science targets')
    parser.add_argument('--dry-run', action='store_true')
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument('--plots-only', action='store_true',
                        help='Redraw peripheral IFU pages and method comparisons from saved plot inputs; no extraction, pooling or fitting')
    stages.add_argument('--redo-all', action='store_true',
                        help='Remeasure all backgrounds from saved calibrated products, rebuild pools and redraw diagnostics/comparisons')
    stages.add_argument('--compare-saved-backgrounds', action='store_true',
                        help='Regenerate comparison fits, plots and metrics from saved backgrounds; no extraction, pooling or cubes required')
    stages.add_argument('--reuse-saved-ifu-spectra', action='store_true',
                        help=argparse.SUPPRESS)
    stages.add_argument('--comparison-only', dest='reuse_saved_ifu_spectra', action='store_true',
                        help=argparse.SUPPRESS)
    stages.add_argument('--measure-only', action='store_true', help=argparse.SUPPRESS)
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
    if args.compare_saved_backgrounds or args.plots_only:
        targets = [p for p in sorted(root.iterdir()) if p.is_dir()
                   and not BACKGROUND_SUFFIX.search(p.name) and reduction_role(p) != 'bkg'
                   and (any((p / 'backgrounds').rglob('*_median_bkg.csv'))
                        or any((p / 'FS').rglob('*_median_bkg.csv')))]
    if args.targets:
        missing = set(args.targets) - {p.name for p in targets}
        if missing:
            parser.error(f'No eligible science background inputs for {sorted(missing)}')
        targets = [p for p in targets if p.name in args.targets]
    print(f'{len(targets)} science targets; mode: ' +
          ('plots only' if args.plots_only else 'compare saved backgrounds' if args.compare_saved_backgrounds else 'redo all' if args.redo_all else 'update backgrounds'))
    rows = []
    legacy_rows = []
    for target in targets:
        print(target)
        if args.dry_run:
            continue
        try:
            details = {}
            extra = {'compare_saved_backgrounds': True} if args.compare_saved_backgrounds else {}
            if args.plots_only:
                extra['plots_only'] = True
            if legacy_summary:
                extra['report_details'] = details
            paths = refresh_background_diagnostics(target, measure=not (args.reuse_saved_ifu_spectra or args.compare_saved_backgrounds),
                compare=not args.measure_only, include_other_fs=args.include_other_fs,
                force_remeasure=args.redo_all, **peripheral_settings(args),
                **extra,
                prism_smoothing_fraction=args.prism_smoothing,
                high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
            rows.append(dict(target=target.name, status='ok', comparison_plots=list(map(str, paths))))
            if legacy_summary:
                legacy_rows.append(dict(target=target.name, status='ok' if paths else 'unavailable',
                                        measured_methods=details.get('measured_methods', []), comparison_plots=list(map(str, paths))))
        except Exception as error:
            rows.append(dict(target=target.name, status='failed', error=f'{type(error).__name__}: {error}'))
            if legacy_summary:
                legacy_rows.append(dict(rows[-1]))
            print(f'{target.name}: FAILED: {error}', flush=True)
        (root / 'background_methods_summary.json').write_text(json.dumps(rows, indent=2) + '\n')
        if legacy_summary:
            (root / 'fs_no1600_comparison_summary.json').write_text(json.dumps(legacy_rows, indent=2) + '\n')
    failures = [row for row in rows if row['status'] == 'failed']
    if failures:
        details = '\n'.join(f'{row["target"]}: {row["error"]}' for row in failures)
        raise RuntimeError(f'{len(failures)} target(s) failed:\n{details}\n'
                           f'Full batch summary: {root / "background_methods_summary.json"}')
    return legacy_rows if legacy_summary else rows


if __name__ == '__main__':
    main()
