#!/usr/bin/env python3
"""Fit grizli galaxy-template redshift likelihoods for extracted FS CSVs."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
from datetime import datetime
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
from nirspec_ninja.fixed_slit.redshift import (
    DEFAULT_OUTPUT, fit_source_redshift, read_metadata, screen_spectrum, load_grizli_templates,
)
from nirspec_ninja.fixed_slit.visit_screening import DEFAULT_REJECT_FILE, DEFAULT_GLOW_FILE, load_visit_screen, visit_screen_record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Source CSV or directory searched recursively')
    parser.add_argument('--output', type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument('--grizli-path', type=Path,
                        default=Path.home() / 'AI_experiments/References_and_Tools/grizli',
                        help='Local grizli checkout; installed grizli used if this path is absent')
    parser.add_argument('--max-nonflat', type=float, default=None,
                        help='Optional non-flat percent limit; disabled by default')
    parser.add_argument('--min-significance', type=float, default=10.)
    parser.add_argument('--zmin', type=float, default=0.)
    parser.add_argument('--zmax', type=float, default=12.)
    parser.add_argument('--dlog1pz', type=float, default=.002)
    parser.add_argument('--resolution', choices=['both', 'point', 'uniform'], default='point')
    parser.add_argument('--reject-visits', type=Path, default=DEFAULT_REJECT_FILE)
    parser.add_argument('--glow-table', type=Path, default=DEFAULT_GLOW_FILE)
    args = parser.parse_args()
    if args.grizli_path.expanduser().is_dir():
        version_file = args.grizli_path.expanduser() / 'grizli' / 'version.py'
        if not version_file.is_file():
            parser.error('The local grizli checkout is not built (missing grizli/version.py). '
                         'Install it in this Python environment first: python -m pip install -e '
                         + str(args.grizli_path.expanduser()) +
                         ' . To use an installed grizli instead, pass --grizli-path /nonexistent.')
        sys.path.insert(0, str(args.grizli_path.expanduser()))
    source = args.input.expanduser().resolve()
    inputs = [source] if source.is_file() else sorted(source.rglob('*_source_extract.csv'))
    if not inputs:
        parser.error(f'No extracted source CSVs found in {source}')
    output = args.output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    policy = load_visit_screen(args.reject_visits, args.glow_table)
    (output / 'screening_policy.json').write_text(json.dumps(policy, indent=2) + '\n')
    results, templates, provenance = [], None, None
    cases = ('point', 'uniform') if args.resolution == 'both' else (args.resolution,)
    for infile in inputs:
        try:
            metadata = read_metadata(infile)
            visit_screen = visit_screen_record(infile, policy, metadata)
            reason = screen_spectrum(metadata, args.max_nonflat, args.min_significance)
            if visit_screen['rejected']:
                report = dict(input=str(infile), status='skipped', reason='; '.join(visit_screen['reasons']))
            elif reason:
                report = dict(input=str(infile), status='skipped', reason=reason)
            elif metadata.get('GRATING', '').upper() != 'PRISM':
                report = dict(input=str(infile), status='skipped', reason='Grating LSF calibration not supplied')
            else:
                if templates is None:
                    templates, provenance = load_grizli_templates()
                dest = output if source.is_file() else output / infile.parent.relative_to(source)
                report = fit_source_redshift(infile, dest, args.max_nonflat, args.min_significance,
                                              args.zmin, args.zmax, args.dlog1pz, cases,
                                              templates, provenance)
            report['visit_screening'] = visit_screen
        except Exception as error:
            report = dict(input=str(infile), status='failed', reason=f'{type(error).__name__}: {error}')
        results.append(report)
        print(f"{infile.name}: {report['status']} | {report.get('reason') or 'z=' + str(report.get('best_z'))}", flush=True)
        summary = dict(updated=datetime.now().astimezone().isoformat(), results=results,
                       max_nonflat=args.max_nonflat, min_significance=args.min_significance)
        (output / 'redshift_run_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(f'Outputs: {output}')
    return int(any(r['status'] == 'failed' for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
