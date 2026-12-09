"""IFU exposure-quality scoring and ranked LEGGOS RATE inventories.

Scores apply to cleaned full detector images, not fixed-slit extractions.
Only PRISM/NRS1 full-frame IFU data currently have supported measurements.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from astropy.io import fits
from .pipeline import score_cleaned, annotate

FIELDS = ('target', 'role', 'rate_file', 'detector', 'grating', 'filter',
          'glow_score', 'column_score', 'status', 'error', 'diagnostic_png')


def _signature(path):
    path = Path(path)
    if not path.exists():
        return None
    stat = path.stat()
    return [str(path.resolve()), stat.st_size, stat.st_mtime_ns]


def _sidecar(path):
    return Path(path).with_suffix('.artifacts.json')


def _save_record(path, record):
    sidecar = _sidecar(path)
    temporary = sidecar.with_suffix('.tmp')
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False))
    temporary.replace(sidecar)


def score_ifu_rate(path, mask_path, model=None, save_png=True):
    """Use final Detector1 arrays, or read an existing cleaned RATE for backfill."""
    path, mask_path = Path(path), Path(mask_path)
    header = fits.getheader(path)
    if header.get('S_CLNFNS') != 'COMPLETE':
        record = dict(version='0.3', file=str(path.resolve()), status='not_cleaned',
                      glow_score=None, column_score=None,
                      error='1/f cleaning did not complete')
    elif 'IFU' not in str(header.get('TEMPLATE', '')):
        record = dict(version='0.3', file=str(path.resolve()), status='unsupported',
                      glow_score=None, column_score=None, error='Not an IFU exposure')
    elif model is not None:
        record = score_cleaned(model.data, model.dq, header, path, mask_path, save_png)
    else:
        with fits.open(path, memmap=False) as hdus:
            record = score_cleaned(hdus['SCI'].data, hdus['DQ'].data, header,
                                   path, mask_path, save_png)
    annotate(path, record)
    record.update(rate_signature=_signature(path), mask_signature=_signature(mask_path))
    _save_record(path, record)
    return record


def _rank(row):
    values = [float(row[key]) for key in ('glow_score', 'column_score')
              if row.get(key) not in (None, '') and math.isfinite(float(row[key]))]
    return (not bool(values), -max(values) if values else 0, row['rate_file'])


def _write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.csv.tmp')
    with temporary.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(sorted(rows, key=_rank))
    temporary.replace(path)
    return path


def summarize_l2a(l2a, rate_files=None, backfill=False, save_png=True):
    """Build a report in the parent process; no concurrent CSV appends.

    Passing expected RATE paths retains missing/failed inputs in the inventory.
    Report-only runs never rescore unless backfill is explicitly enabled.
    """
    l2a = Path(l2a)
    paths = sorted(set(Path(p).resolve() for p in rate_files)) if rate_files is not None else sorted(
        p.resolve() for role in ('sci', 'bkg') for p in (l2a / role).glob('*_rate.fits'))
    rows = []
    for path in paths:
        if path.parent not in {(l2a / role).resolve() for role in ('sci', 'bkg')}:
            raise ValueError(f'RATE outside IFU L2a/sci or L2a/bkg: {path}')
        row = dict.fromkeys(FIELDS, '')
        row.update(target=l2a.parent.name, role=path.parent.name, rate_file=str(path), status='missing_rate')
        if path.exists():
            header = fits.getheader(path)
            row.update(detector=header.get('DETECTOR', ''), grating=header.get('GRATING', ''), filter=header.get('FILTER', ''))
            mask = path.parent / 'custom_masks' / (path.name.removesuffix('_rate.fits') + '_mask.fits')
            record = json.loads(_sidecar(path).read_text()) if _sidecar(path).exists() else None
            valid = record is not None and record.get('version') == '0.3' and record.get('rate_signature') == _signature(path) and record.get('mask_signature') == _signature(mask)
            if not valid and backfill:
                record = score_ifu_rate(path, mask, save_png=save_png)
                valid = True
            if valid:
                row.update(glow_score=record.get('glow_score'), column_score=record.get('column_score'),
                           status=record['status'], error=record.get('error', ''), diagnostic_png=record.get('diagnostic', ''))
            else:
                row['status'] = 'stale_record' if record else 'not_scored'
                if header.get('S_CLNFNS') != 'COMPLETE':
                    row.update(status='not_cleaned', error='1/f cleaning did not complete')
                elif header.get('GRATING') != 'PRISM' or header.get('DETECTOR') != 'NRS1' or 'IFU' not in str(header.get('TEMPLATE', '')):
                    row.update(status='unsupported', error='Scoring supports full-frame PRISM/NRS1 IFU exposures')
        rows.append(row)
    report = _write_csv(l2a / 'artifact_scores.csv', rows)
    print(f'IFU artifact report: {report} ({len(rows)} RATE files)', flush=True)
    return report


def combine_reports(l2a_dirs, output):
    """Combine only the selected targets; deduplicate by absolute RATE path."""
    rows = {}
    for directory in l2a_dirs:
        with (Path(directory) / 'artifact_scores.csv').open(newline='') as stream:
            for row in csv.DictReader(stream):
                rows[row['rate_file']] = row
    report = _write_csv(output, rows.values())
    print(f'Combined IFU artifact report: {report} ({len(rows)} RATE files)', flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output_root', type=Path)
    parser.add_argument('--targets', nargs='+', required=True, help='reduced target/position directory names')
    parser.add_argument('--backfill', action='store_true', help='score cleaned RATEs with missing/stale records')
    parser.add_argument('--no-png', action='store_true')
    args = parser.parse_args()
    directories = [args.output_root / target / 'L2a' for target in args.targets]
    for directory in directories:
        if not directory.is_dir():
            raise FileNotFoundError(directory)
        summarize_l2a(directory, backfill=args.backfill, save_png=not args.no_png)
    combine_reports(directories, args.output_root / 'artifact_scores_all.csv')


if __name__ == '__main__':
    main()
