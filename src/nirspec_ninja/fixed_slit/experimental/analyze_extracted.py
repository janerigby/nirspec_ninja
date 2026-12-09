"""Assess existing extracted FS source CSVs without re-extraction or input edits.

PRISM template fits and spatial labels are provisional. Matching corrected S2Ds
are located through extraction background sidecars; CALs are not required.
"""
from pathlib import Path
import json
import math
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

from ..redshift import read_metadata, screen_spectrum
from ..source_review import load_review_templates, make_source_review
from ..visit_screening import load_visit_screen, visit_screen_record
from .assessment import write_assessment

OUTPUT = FAMILIES = PROVENANCE = None


def initialize(output):
    global OUTPUT, FAMILIES, PROVENANCE
    OUTPUT = Path(output)
    FAMILIES, PROVENANCE = load_review_templates()


def analyze_one(row):
    """Read one existing spectrum; fitting writes only in the assessment folder."""
    result = dict(row, analysis_mode='existing_extractions', extraction=row['input'])
    source = Path(row['input'])
    try:
        metadata = read_metadata(source)
        reason = ('; '.join(row['visit_screening']['reasons'])
                  if row['visit_screening']['rejected'] else None)
        reason = reason or screen_spectrum(metadata, min_significance=20.)
        if metadata.get('GRATING', '').upper() != 'PRISM':
            reason = reason or 'PRISM template/LSF validation only'
        if reason:
            return dict(result, status='skipped', reason=reason)
        # The sidecar points to the exact S2D used for extraction, including cache.
        background = source.with_name(source.stem + '_background.json')
        s2d = None
        if background.is_file():
            candidate = Path(json.loads(background.read_text())['input'])
            if candidate.is_file():
                s2d = candidate
        review = make_source_review(source, OUTPUT / row['relative_parent'],
            FAMILIES, PROVENANCE, s2d=s2d, min_significance=20.,
            aligned_2d=True, mask_nod_artifacts=False)
        if review['status'] != 'ok':
            return dict(result, status=review['status'], reason=review.get('reason'))
        png = Path(review['png'])
        diagnostic = json.loads(png.with_suffix('.json').read_text())
        diagnostic.update(analysis_mode='existing_extractions', visit_screening=row['visit_screening'])
        png.with_suffix('.json').write_text(json.dumps(diagnostic, indent=2, allow_nan=False) + '\n')
        aperture = source.with_name(source.stem + '_aperture.json')
        mode = 'curved' if aperture.is_file() and json.loads(aperture.read_text()).get('mode') == 'psf' else 'fixed'
        return dict(result, status='ok', png=str(png), assessment=diagnostic['assessment'],
                    galaxy_fit_z=diagnostic['fits']['Galaxy']['best']['z'], extraction_mode=mode,
                    s2d=str(s2d) if s2d else None)
    except Exception as error:
        return dict(result, status='failed', reason=f'{type(error).__name__}: {error}')


def analyze_extracted(source_dir, output_dir, *, workers=3, reject_file=None, glow_file=None):
    """Analyze source CSVs recursively, preserving every extraction and sidecar.

    Uses the existing visit-screen policy and a corrected significance cut >20.
    The report summarizes this scan only; previous review files may be replaced.
    """
    if not isinstance(workers, int) or isinstance(workers, bool) or workers < 1:
        raise ValueError('workers must be a positive integer')
    source_dir, output = Path(source_dir).expanduser().resolve(), Path(output_dir).expanduser().resolve()
    if not source_dir.is_dir():
        raise FileNotFoundError(source_dir)
    if output != source_dir and source_dir.is_relative_to(output):
        raise ValueError('Assessment output must be separate from the extraction directory')
    options = {}
    if reject_file is not None:
        options['path'] = reject_file
    if glow_file is not None:
        options['glow_path'] = glow_file
    policy = load_visit_screen(**options)
    rows = []
    for source in sorted(source_dir.rglob('*_s2d_source_extract.csv')):
        if output != source_dir and source.is_relative_to(output):
            continue
        metadata = read_metadata(source)
        significance = float(metadata.get('trace_sig2', 'nan'))
        rows.append(dict(input=str(source), sig=significance if math.isfinite(significance) else None,
                         relative_parent=str(source.parent.relative_to(source_dir)),
                         visit_screening=visit_screen_record(source.name, policy, metadata)))
    if not rows:
        raise ValueError(f'No extracted FS discrete-source spectra in {source_dir}')
    rows.sort(key=lambda r: (-(r['sig'] if r['sig'] is not None else -math.inf), r['input']))
    for rank, row in enumerate(rows, 1):
        row.update(rank=rank, trace_sig2=row.pop('sig'))
    output.mkdir(parents=True, exist_ok=True)
    (output / 'analysis_inputs.json').write_text(json.dumps(rows, indent=2, allow_nan=False) + '\n')
    (output / 'screening_policy.json').write_text(json.dumps(policy, indent=2, allow_nan=False) + '\n')
    results = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('spawn'),
                             initializer=initialize, initargs=(str(output),)) as pool:
        for future in as_completed([pool.submit(analyze_one, row) for row in rows]):
            result = future.result()
            results.append(result)
            results.sort(key=lambda r: r['rank'])
            (output / 'run_summary.json').write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')
            write_assessment(results, output, total=len(rows))
            print(f"Rank {result['rank']}: {result['status']} {result.get('reason', '')}", flush=True)
    return results


def main():
    import argparse
    import sys
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source_dir', type=Path)
    parser.add_argument('--output', type=Path, help='Output directory; default: source_dir (FS_sources)')
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--grizli-path', type=Path, default=Path.home() / 'AI_experiments/References_and_Tools/grizli')
    parser.add_argument('--reject-file', type=Path)
    parser.add_argument('--glow-file', type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.grizli_path.expanduser().resolve()))
    output = args.output if args.output is not None else args.source_dir
    results = analyze_extracted(args.source_dir, output, workers=args.workers,
                               reject_file=args.reject_file, glow_file=args.glow_file)
    print('Report:', output.expanduser().resolve() / 'ASSESSMENT.md', flush=True)
    return int(any(r['status'] == 'failed' for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
