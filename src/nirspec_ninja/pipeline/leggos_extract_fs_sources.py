"""Extract discrete fixed-slit sources from existing LEGGOS original CALs."""
import argparse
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


def extract_leggos_sources(cal_files, output_dir, threshold=4., keep_intermediates=False,
                           pointing_grouping='auto', pointing_separation=1.,
                           _pointing_subset=False):
    """Extract each sky placement independently, including standalone reruns."""
    cal_files = list(cal_files)
    if _pointing_subset:
        return _extract_pointing_sources(cal_files, output_dir, threshold, keep_intermediates)
    from nirspec_ninja.pointings import plan_pointings, prepare_pointing_roots
    output_dir = Path(output_dir)
    fs_root = output_dir.parent if output_dir.name == 'sources' else output_dir
    records = plan_pointings(cal_files, pointing_grouping, pointing_separation,
        attitude_files=sorted((fs_root.parent / 'L2a' / 'sci').glob('*_rate.fits')))
    if not records:
        raise FileNotFoundError('No eligible fixed-slit CAL exposures for source extraction')
    roots = prepare_pointing_roots(fs_root, records, pointing_grouping, pointing_separation)
    reports = []
    for record, root in zip(records, roots):
        results = _extract_pointing_sources(record['files'], root / 'sources',
                                            threshold, keep_intermediates)
        reports.extend(dict(result, pointing_id=record['id'],
                            fs_directory=record['fs_directory']) for result in results)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / 'source_extraction_summary.json').write_text(json.dumps(reports, indent=2) + '\n')
    return reports


def _extract_pointing_sources(cal_files, output_dir, threshold=4., keep_intermediates=False):
    """Update spectra in slit/configuration directories and save a root summary."""
    from nirspec_ninja.fixed_slit.source_cal import extract_source_cal
    groups = group_source_calibrations(cal_files)
    if not groups:
        raise FileNotFoundError('No eligible fixed-slit CAL exposures for source extraction')
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary = output_dir / 'source_extraction_summary.json'
    previous = json.loads(summary.read_text()) if summary.exists() else []
    reports = []
    for key, members in sorted(groups.items()):
        visit, slit, detector, grating, filt = key
        destination = output_dir / f'{slit}_{grating}_{filt}'
        record = dict(visit=visit, slit=slit, detector=detector, grating=grating,
                      filter=filt, inputs=members, output_directory=str(destination.resolve()))
        try:
            # Rectified groups and artifact reports are scratch products unless
            # explicitly requested. Only publish final extractions by default.
            workspace = tempfile.TemporaryDirectory(prefix='leggos-fs-source-')
            with workspace as work:
                result = extract_source_cal(members, Path(work), slit=slit,
                                        source_id='source', threshold=threshold,
                                        best_only=True, cal_artifact_detection=True)
                extracted = Path(work) / 'extractions'
                destination.mkdir(parents=True, exist_ok=True)
                # Remove only this group's previously published spectra/plots.
                # Other visits/detectors can share the same directory.
                for old in previous:
                    if tuple(old.get(field) for field in ('visit', 'slit', 'detector', 'grating', 'filter')) == key:
                        for filename in old.get('spectra', []):
                            path = Path(filename)
                            if path.parent.resolve() == destination.resolve():
                                path.unlink(missing_ok=True)
                                path.with_suffix('.png').unlink(missing_ok=True)
                published = []
                if extracted.is_dir():
                    for product in extracted.iterdir():
                        if product.suffix in ('.csv', '.png'):
                            shutil.copy2(product, destination / product.name)
                            if product.suffix == '.csv':
                                published.append(str((destination / product.name).resolve()))
                if keep_intermediates:
                    debug = destination / '_intermediates' / f'{visit}_{detector}'
                    if debug.exists():
                        shutil.rmtree(debug)
                    shutil.copytree(work, debug)
                record['status'], record['reason'] = source_group_outcome(result, threshold)
                record['intermediates_retained'] = keep_intermediates
                record['groups'] = [dict(group=g.get('group'), selected=g.get('selected', False),
                    trace=g.get('trace'), brightness=g.get('brightness'), coverage=g.get('coverage'),
                    status=g['extraction']['status'], reason=g['extraction'].get('reason'),
                    warnings=g['extraction'].get('warnings', []),
                    background_guard=g['extraction'].get('background_guard'),
                    source_morphology=g['extraction'].get('source_morphology')) for g in result['groups']]
                record['spectra'] = sorted(published)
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
    summary.write_text(json.dumps(reports, indent=2) + '\n')
    print(f'FS source extraction summary: {summary}', flush=True)
    if any(report['status'] == 'failed' for report in reports):
        raise RuntimeError(f'Fixed-slit source extraction failed; see {summary}')
    return reports


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT)
    parser.add_argument('--targets', nargs='+', help='Target/position directory names; default: all')
    parser.add_argument('--threshold', type=float, default=4.,
                        help='Minimum corrected source significance in sigma (default: 4)')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--keep-intermediates', action='store_true',
                        help='Retain rectified FITS and per-position artifact reports (default: discard)')
    parser.add_argument('--pointing-grouping', choices=['auto', 'visit', 'exposure'], default='auto')
    parser.add_argument('--pointing-separation', type=float, default=1., metavar='ARCSEC')
    args = parser.parse_args(argv)
    if not 0 <= args.threshold < float('inf'):
        parser.error('--threshold must be finite and nonnegative')
    if not 0 < args.pointing_separation < float('inf'):
        parser.error('--pointing-separation must be positive and finite')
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
                                   keep_intermediates=args.keep_intermediates,
                                   pointing_grouping=args.pointing_grouping,
                                   pointing_separation=args.pointing_separation)
        except Exception as error:
            failures.append(name)
            print(f'FAILED {name}: {error}', flush=True)
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
