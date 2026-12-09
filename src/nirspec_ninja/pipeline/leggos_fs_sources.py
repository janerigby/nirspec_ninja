"""Extract discrete fixed-slit sources from existing LEGGOS original CALs."""
import argparse
from contextlib import nullcontext
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile
import shutil


DEFAULT_ROOT = Path('~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p')


def group_source_calibrations(cal_files):
    """Keep visits, slits, detectors and spectral configurations separate."""
    from stdatamodels.jwst import datamodels
    groups = {}
    for filename in sorted(map(Path, cal_files)):
        with datamodels.open(filename) as model:
            slits = model.slits if hasattr(model, 'slits') else [model]
            for slit in slits:
                name = str(slit.name).upper()
                if name == 'S200B1':
                    continue
                key = (str(model.meta.observation.visit_id), name,
                       str(model.meta.instrument.detector),
                       str(model.meta.instrument.grating), str(model.meta.instrument.filter))
                groups.setdefault(key, []).append(str(filename.resolve()))
    return groups


def source_group_outcome(result, threshold):
    """Summarize detection and extraction separately, preserving the blocking reason."""
    groups = result['groups']
    extractions = [group['extraction'] for group in groups]
    status = ('failed' if any(r['status'] == 'failed' for r in extractions)
              else 'ok' if any(r['status'] == 'ok' for r in extractions) else 'skipped')
    selected = [g for g in groups if g.get('selected')]
    reasons = []
    for group in selected or groups:
        extraction = group['extraction']
        for warning in extraction.get('warnings', []):
            if 'WARNING: ' + warning not in reasons:
                reasons.append('WARNING: ' + warning)
        if extraction.get('reason'):
            reason = extraction['reason']
            morphology = extraction.get('source_morphology', {})
            if morphology.get('reason'):
                reason += ': ' + morphology['reason']
            if reason not in reasons:
                reasons.append(reason)
    if result.get('status') == 'no_source_anchor':
        significance = max((g.get('trace', {}).get('significance') or 0 for g in groups), default=0)
        if significance <= threshold:
            reasons = [f'No source above {threshold:g} sigma (maximum {significance:.2f} sigma)']
        else:
            reasons = [f'No positive-brightness source anchor above {threshold:g} sigma '
                       f'(maximum trace significance {significance:.2f} sigma)']
    return status, '; '.join(reasons)


def extract_leggos_sources(cal_files, output_dir, threshold=10., keep_intermediates=False):
    """Run source-only CAL extraction and save a summary in a new run directory."""
    from nirspec_ninja.fixed_slit.source_cal import extract_source_cal
    groups = group_source_calibrations(cal_files)
    if not groups:
        raise FileNotFoundError('No eligible fixed-slit CAL exposures for source extraction')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    run_dir = Path(tempfile.mkdtemp(prefix=stamp + '_', dir=output_dir))
    reports = []
    for index, (key, members) in enumerate(sorted(groups.items()), 1):
        visit, slit, detector, grating, filt = key
        destination = run_dir / f'{index:03d}_{visit}_{slit}_{detector}_{grating}_{filt}'
        record = dict(visit=visit, slit=slit, detector=detector, grating=grating,
                      filter=filt, inputs=members, output_directory=str(destination.resolve()))
        try:
            # Rectified groups and artifact reports are scratch products unless
            # explicitly requested. Only publish final extractions by default.
            workspace = (nullcontext(str(destination)) if keep_intermediates else
                         tempfile.TemporaryDirectory(prefix='leggos-fs-source-'))
            with workspace as work:
                result = extract_source_cal(members, Path(work), slit=slit,
                                        source_id='source', threshold=threshold,
                                        best_only=True, cal_artifact_detection=True)
                extracted = Path(work) / 'extractions'
                if not keep_intermediates and extracted.is_dir():
                    final = destination / 'extractions'
                    final.mkdir(parents=True, exist_ok=True)
                    for product in extracted.iterdir():
                        if product.suffix in ('.csv', '.png'):
                            shutil.copy2(product, final / product.name)
                record['status'], record['reason'] = source_group_outcome(result, threshold)
                record['intermediates_retained'] = keep_intermediates
                record['groups'] = [dict(group=g.get('group'), selected=g.get('selected', False),
                    trace=g.get('trace'), brightness=g.get('brightness'), coverage=g.get('coverage'),
                    status=g['extraction']['status'], reason=g['extraction'].get('reason'),
                    warnings=g['extraction'].get('warnings', []),
                    background_guard=g['extraction'].get('background_guard'),
                    source_morphology=g['extraction'].get('source_morphology')) for g in result['groups']]
                record['spectra'] = [str(p.resolve()) for p in sorted(destination.glob('extractions/*.csv'))]
        except Exception as error:
            record.update(status='failed', reason=f'{type(error).__name__}: {error}')
        reports.append(record)
        reason = record.get('reason', '')
        if record['status'] == 'ok' and 'WARNING:' in reason:
            if 'NOT subtracted' in reason:
                reason = 'WARNING: aperture flux; no background subtraction'
            elif 'one spatial row' in reason or 'oversubtracted' in reason:
                reason = 'WARNING: fallback aperture; uncertain background'
            else:
                reason = 'WARNING: fallback aperture'
        if len(reason) > 100:
            reason = reason[:97] + '...'
        detail = f' — {reason}' if reason else ''
        print(f"FS source {visit}/{slit}/{detector}/{grating}/{filt}: {record['status']}{detail}", flush=True)
    summary = run_dir / 'source_extraction_summary.json'
    summary.write_text(json.dumps(reports, indent=2) + '\n')
    print(f'FS source extraction summary: {summary}', flush=True)
    if any(report['status'] == 'failed' for report in reports):
        raise RuntimeError(f'Fixed-slit source extraction failed; see {summary}')
    return reports


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    parser.add_argument('--targets', nargs='+', help='Target/position directory names; default: all')
    parser.add_argument('--threshold', type=float, default=10.)
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--keep-intermediates', action='store_true',
                        help='Retain rectified FITS and per-position artifact reports (default: discard)')
    args = parser.parse_args(argv)
    if not 0 <= args.threshold < float('inf'):
        parser.error('--threshold must be finite and nonnegative')
    root = args.root.expanduser().resolve()
    jobs = {path.parent.parent.name: path.parent for path in sorted(root.glob('*/FS/L2b'))
            if any(path.glob('*_cal.fits'))}
    if args.targets:
        missing = set(args.targets) - jobs.keys()
        if missing:
            parser.error('Targets without FS/L2b CALs: ' + ', '.join(sorted(missing)))
        jobs = {name: path for name, path in jobs.items() if name in args.targets}
    if not jobs:
        parser.error(f'No fixed-slit CAL reductions under {root}')
    failures = []
    for name, fs_root in jobs.items():
        print(f'{name}: {fs_root / "L2b"} -> {fs_root / "sources"}', flush=True)
        if args.dry_run:
            continue
        try:
            extract_leggos_sources((fs_root / 'L2b').glob('*_cal.fits'),
                                   fs_root / 'sources', args.threshold,
                                   keep_intermediates=args.keep_intermediates)
        except Exception as error:
            failures.append(name)
            print(f'FAILED {name}: {error}', flush=True)
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
