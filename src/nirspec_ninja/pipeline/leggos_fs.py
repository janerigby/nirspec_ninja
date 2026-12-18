"""Rebuild the complete LEGGOS fixed-slit branch from existing Detector1 RATEs.

python -u -m nirspec_ninja.pipeline.leggos_fs --dry-run
python -u -m nirspec_ninja.pipeline.leggos_fs
"""
import argparse
import json
import math
from pathlib import Path
import time
import traceback

from nirspec_ninja.pipeline import leggos as pipeline
from nirspec_ninja.pipeline.dataset_settings import reduction_role


def discover_fs_targets(root, reuse_calibrated=False):
    """Discover FS work independently of IFU CALs and raw UNCAL directories."""
    jobs = []
    known = pipeline.targetlist + ['SPARKLER', 'SUNBURST', 'J1757132']
    for reduced in sorted(Path(root).iterdir()):
        if not reduced.is_dir():
            continue
        rates = sorted((reduced / 'L2a' / reduction_role(reduced)).glob('*_rate.fits'))
        cals = sorted((reduced / 'FS' / 'L2b').glob('*_cal.fits'))
        if not (cals if reuse_calibrated else rates):
            continue
        matches = [target for target in known if reduced.name.upper() == target.upper()
                   or any(reduced.name.upper().startswith(target.upper() + sep)
                          for sep in ('-', '.', '_'))]
        target = max(matches, key=len) if matches else reduced.name
        if reduced.name.upper() == 'COSMICEYE':
            target = 'COSMIC.EYE'
        jobs.append(dict(name=reduced.name, target=target, reduced=reduced,
                         rates=rates, cals=cals))
    return jobs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-root', '--root', type=Path,
                        default=Path(pipeline.dir_outputdata),
                        help='Existing LEGGOS reduction root')
    parser.add_argument('--targets', nargs='+', help='Reduced target/position directory names')
    parser.add_argument('--pids', nargs='+', help='Optional PROGRAM header selection')
    parser.add_argument('--sky-only', action='store_true',
                        help='Reduce only dedicated SKY/BKG/BACKGROUND directories')
    parser.add_argument('--cores', type=int, default=6)
    parser.add_argument('--reuse-calibrated', action='store_true',
                        help='Skip FS Spec2 and start from existing original FS/L2b CALs')
    parser.add_argument('--backgrounds-only', action='store_true',
                        help='Migrate/refit shared backgrounds from existing pointing S2Ds; preserve calibrations and source extractions')
    parser.add_argument('--dry-run', action='store_true', help='List inputs and stages without reducing')
    parser.add_argument('--source-significance-threshold', type=float, default=4.)
    parser.add_argument('--keep-source-intermediates', action='store_true')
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
    if not math.isfinite(args.pointing_separation) or args.pointing_separation <= 0:
        parser.error('--pointing-separation must be positive and finite')
    if not math.isfinite(args.source_significance_threshold) or args.source_significance_threshold < 0:
        parser.error('--source-significance-threshold must be finite and nonnegative')
    root = args.output_root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f'Reduction root does not exist: {root}')
    reuse_calibrated = args.reuse_calibrated or args.backgrounds_only
    jobs = discover_fs_targets(root, reuse_calibrated)
    from nirspec_ninja.pipeline.dataset_settings import BACKGROUND_SUFFIX
    if args.sky_only:
        jobs = [j for j in jobs if BACKGROUND_SUFFIX.search(j['name'])]
    if args.targets:
        missing = set(args.targets) - {j['name'] for j in jobs}
        if missing:
            parser.error(f'Target directories without required FS inputs: {sorted(missing)}')
        from nirspec_ninja.subtract_background.pool_backgrounds import dedicated_fs_pointing
        selected = set(args.targets)
        for name in args.targets:
            sky = dedicated_fs_pointing(root / name)
            if sky is not None:
                if sky.name not in {j['name'] for j in jobs}:
                    parser.error(f'Dedicated sky {sky.name} lacks required FS inputs; '
                                 'run without --reuse-calibrated/--backgrounds-only to calibrate its RATEs')
                selected.add(sky.name)
        jobs = [j for j in jobs if j['name'] in selected]
    if args.pids:
        selected = {pid.zfill(5) for pid in args.pids}
        filtered = []
        for job in jobs:
            inputs = job['cals'] if reuse_calibrated else job['rates']
            programs = {str(pipeline.fits.getheader(p)['PROGRAM']).zfill(5) for p in inputs}
            if not programs.intersection(selected):
                continue
            if not programs.issubset(selected):
                parser.error(f'Mixed selected/unselected programs in {job["reduced"]}')
            filtered.append(job)
        jobs = filtered
    if not jobs:
        required = '*/FS/L2b/*_cal.fits' if reuse_calibrated else '*/L2a/{sci,bkg}/*_rate.fits'
        parser.error(f'No FS targets found under {root}; expected {required}')
    jobs.sort(key=lambda j: not bool(BACKGROUND_SUFFIX.search(j['name'])))
    print(f'LEGGOS FS: {len(jobs)} target(s) under {root}', flush=True)
    print('Stages: ' + ('reuse pointing S2Ds -> shared background groups' if args.backgrounds_only else
          ('reuse FS CALs' if reuse_calibrated else 'FS Spec2') +
          ' -> pointing S2Ds/source extraction -> shared background groups'), flush=True)
    print(f'Grouping: {args.pointing_grouping}, {args.pointing_separation:g} arcsec; '
          'time gaps >2 days split; midnight alone does not', flush=True)
    print("Background selection: backgrounds/FS/<group>/FS_bkg_override.txt (pointing × slit)", flush=True)
    for job in jobs:
        print(f'{job["name"]}: {len(job["rates"])} RATEs, {len(job["cals"])} existing FS CALs '
              f'-> {job["reduced"] / "FS" / "pointings"}', flush=True)
    if args.dry_run:
        print('Dry run: no products written.', flush=True)
        return
    started = time.monotonic()
    reports = []
    summary = root / 'leggos_fs_summary.json'
    for index, job in enumerate(jobs, 1):
        print(f'[{index}/{len(jobs)}] Starting FS: {job["name"]}', flush=True)
        record = dict(target=job['name'], directory=str(job['reduced']))
        try:
            products = pipeline.run_fixed_slit_pipeline(
                job['target'], job['reduced'], job['rates'], cores2use=args.cores,
                runspec2=not reuse_calibrated, runspec3=not args.backgrounds_only,
                runextract=not args.backgrounds_only, rungradients=True,
                runsources=not args.backgrounds_only,
                source_significance_threshold=args.source_significance_threshold,
                keep_source_intermediates=args.keep_source_intermediates,
                prism_smoothing_fraction=args.prism_smoothing,
                high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing,
                pointing_grouping=args.pointing_grouping,
                pointing_separation=args.pointing_separation)
            from nirspec_ninja.pipeline.background_diagnostics import refresh_background_diagnostics
            refresh_background_diagnostics(job['reduced'], include_other_fs=args.include_other_fs,
                **peripheral_settings(args),
                prism_smoothing_fraction=args.prism_smoothing,
                high_smoothing_fraction=args.Hsmoothing, medium_smoothing_fraction=args.Msmoothing)
            record.update(status='ok' if products else 'no_fs_coverage', products=products)
            print(f'[{index}/{len(jobs)}] {job["name"]}: {record["status"]}', flush=True)
        except Exception as error:
            record.update(status='failed', error=f'{type(error).__name__}: {error}')
            traceback.print_exc()
        reports.append(record)
        summary.write_text(json.dumps(reports, indent=2) + '\n')
    failed = [r['target'] for r in reports if r['status'] == 'failed']
    print(f'LEGGOS FS finished in {time.monotonic() - started:.1f}s; '
          f'{len(failed)} failed. Summary: {summary}', flush=True)
    if failed:
        raise RuntimeError(f'FS reductions failed for {", ".join(failed)}; see {summary}')


if __name__ == '__main__':
    main()
