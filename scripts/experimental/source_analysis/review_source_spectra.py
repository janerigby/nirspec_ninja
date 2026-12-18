#!/usr/bin/env python3
"""Make human-review PNGs for eligible extracted PRISM fixed-slit sources."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
from nirspec_ninja.fixed_slit.source_review import load_review_templates, make_source_review
from nirspec_ninja.fixed_slit.redshift import read_metadata, screen_spectrum
from nirspec_ninja.fixed_slit.visit_screening import DEFAULT_REJECT_FILE, DEFAULT_GLOW_FILE, load_visit_screen, visit_screen_record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Extraction CSV or directory')
    parser.add_argument('--output', type=Path, required=True, help='Separate review output directory')
    parser.add_argument('--s2d-root', type=Path, help='Directory containing matching S2D FITS files')
    parser.add_argument('--grizli-path', type=Path, default=Path.home() / 'AI_experiments/References_and_Tools/grizli')
    parser.add_argument('--bobcat-archive', type=Path, help='Local spectra.tar (default References_and_Tools/spectra.tar)')
    parser.add_argument('--bobcat-cache', type=Path, help='Compact cache location (default under AI_experiments/Temp)')
    parser.add_argument('--zmin', type=float, default=0.)
    parser.add_argument('--zmax', type=float, default=12.)
    parser.add_argument('--dlog1pz', type=float, default=.002)
    parser.add_argument('--resolution', choices=['both', 'point', 'uniform'], default='point')
    parser.add_argument('--max-nonflat', type=float, default=None,
                        help='Optional non-flat percent limit; disabled by default')
    parser.add_argument('--min-significance', type=float, default=10.)
    parser.add_argument('--minimum-coverage', type=float, default=.5,
                        help='Minimum fraction of usable bins covered by a suggestion (default 0.5)')
    parser.add_argument('--reject-visits', type=Path, default=DEFAULT_REJECT_FILE)
    parser.add_argument('--glow-table', type=Path, default=DEFAULT_GLOW_FILE)
    args = parser.parse_args()
    if args.grizli_path.expanduser().is_dir():
        sys.path.insert(0, str(args.grizli_path.expanduser()))
    source, output = args.input.expanduser().resolve(), args.output.expanduser().resolve()
    inputs = [source] if source.is_file() else sorted(source.rglob('*_source_extract.csv'))
    if not inputs:
        parser.error('No source extraction CSVs found')
    s2ds = {}
    if args.s2d_root:
        for path in args.s2d_root.expanduser().resolve().rglob('*s2d.fits'):
            s2ds.setdefault(path.name, []).append(path)
    families, provenance, results = None, None, []
    output.mkdir(parents=True, exist_ok=True)
    policy = load_visit_screen(args.reject_visits, args.glow_table)
    (output / 'screening_policy.json').write_text(json.dumps(policy, indent=2) + '\n')
    for infile in inputs:
        print(f'Reviewing {infile.name}...', flush=True)
        try:
            metadata = read_metadata(infile)
            visit_screen = visit_screen_record(infile, policy, metadata)
            reason = screen_spectrum(metadata, args.max_nonflat, args.min_significance)
            if visit_screen['rejected']:
                report = dict(input=str(infile), status='skipped', reason='; '.join(visit_screen['reasons']))
            elif reason or metadata.get('GRATING', '').upper() != 'PRISM':
                report = dict(input=str(infile), status='skipped', reason=reason or 'PRISM LSF only')
            else:
                if families is None:
                    families, provenance = load_review_templates(args.bobcat_archive, args.bobcat_cache)
                expected = infile.name.removesuffix('_source_extract.csv') + '.fits'
                matches = s2ds.get(expected, [])
                if len(matches) > 1:
                    raise ValueError(f'Ambiguous S2D: {len(matches)} files named {expected}')
                adjacent = infile.with_name(expected)
                s2d = matches[0] if matches else adjacent if adjacent.exists() else None
                dest = output if source.is_file() else output / infile.parent.relative_to(source)
                cases = ('point', 'uniform') if args.resolution == 'both' else (args.resolution,)
                report = make_source_review(infile, dest, families, provenance, s2d,
                                            args.zmin, args.zmax, args.dlog1pz, cases,
                                            args.max_nonflat, args.min_significance, args.minimum_coverage)
            report['visit_screening'] = visit_screen
        except Exception as exc:
            report = dict(input=str(infile), status='failed', reason=f'{type(exc).__name__}: {exc}')
        results.append(report)
        print(f"  {report['status']}: {report.get('png', report.get('reason'))}", flush=True)
        (output / 'review_run_summary.json').write_text(json.dumps(results, indent=2) + '\n')
    return int(any(r['status'] == 'failed' for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
