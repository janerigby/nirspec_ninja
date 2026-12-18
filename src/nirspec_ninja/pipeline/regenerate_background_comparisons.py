"""Regenerate background-comparison PNGs, including science-only FS_no1600.

Reuse saved IFU spectra and reviewed FS S2Ds. No Detector1, Spec2, cube building,
IFU-region measurement, or science subtraction runs. All PIDs are included.
"""
import argparse
import json
from pathlib import Path

from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX, reduction_role
from nirspec_ninja.diagnostics.fs_gradients import add_smoothing_arguments
from nirspec_ninja.subtract_background.fs_variants import prepare_fs_variants, load_variant_roots
from nirspec_ninja.subtract_background.compare_backgrounds import locate_method_directories, compare_methods


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-root', type=Path, required=True, help='Existing Reduced_v3.0p directory')
    parser.add_argument('--targets', nargs='+', help='Optional reduction-directory names; default: all science targets')
    parser.add_argument('--dry-run', action='store_true', help='List targets without writing anything')
    parser.add_argument('--reuse-variants', action='store_true', help='Validate/reuse previously prepared FS variants instead of re-extracting')
    add_smoothing_arguments(parser)
    from nirspec_ninja.subtract_background.compare_backgrounds import add_plot_arguments
    add_plot_arguments(parser)
    args = parser.parse_args(argv)
    root = args.output_root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f'Reduction directory does not exist: {root}')
    targets = [p for p in sorted(root.iterdir()) if p.is_dir()
               and not BACKGROUND_SUFFIX.search(p.name) and reduction_role(p) != 'bkg'
               and ((p / 'FS/background_groups.json').is_file()
                    or any((p / 'L3/combined').glob('*/inputs.json'))
                    or any((p / 'backgrounds').rglob('*_median_bkg.csv')))]
    if args.targets:
        missing = set(args.targets) - {p.name for p in targets}
        if missing:
            parser.error(f'No saved background inputs for {sorted(missing)}')
        targets = [p for p in targets if p.name in args.targets]
    smoothing = dict(prism_smoothing_fraction=args.prism_smoothing,
                     high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
    print(f'{len(targets)} science targets; comparison FS excludes dedicated sky; FS_no1600 excludes S1600A1', flush=True)
    rows = []
    for target in targets:
        print(target, flush=True)
        if args.dry_run:
            continue
        try:
            if args.reuse_variants:
                variants = load_variant_roots(target)
                if not variants:
                    raise FileNotFoundError(f'No prepared FS variants for {target}; omit --reuse-variants')
            else:
                prepare_fs_variants(target, **smoothing)
            roots = locate_method_directories(target)
            paths = compare_methods(roots, target / 'backgrounds/comparisons', target_name=target.name,
                                    include_other_fs=args.include_other_fs, **smoothing)
            rows.append(dict(target=target.name, status='ok' if paths else 'unavailable',
                             measured_methods=list(roots), comparison_plots=list(map(str, paths))))
        except Exception as error:
            rows.append(dict(target=target.name, status='failed', error=f'{type(error).__name__}: {error}'))
            print(f'{target.name}: FAILED: {error}', flush=True)
        (root / 'fs_no1600_comparison_summary.json').write_text(json.dumps(rows, indent=2) + '\n')
    if any(row['status'] == 'failed' for row in rows):
        raise RuntimeError('Some targets failed; see fs_no1600_comparison_summary.json')
    return rows


if __name__ == '__main__':
    main()
