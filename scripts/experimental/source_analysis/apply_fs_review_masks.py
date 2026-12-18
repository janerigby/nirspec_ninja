#!/usr/bin/env python3
"""Apply exported source fit masks and refit only the affected existing spectra."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from datetime import datetime, timezone
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('decisions', type=Path)
    parser.add_argument('--output', type=Path, required=True, help='Existing assessment directory')
    parser.add_argument('--grizli-path', type=Path, default=Path.home() / 'AI_experiments/References_and_Tools/grizli')
    args = parser.parse_args()
    sys.path.insert(0, str(args.grizli_path))
    from nirspec_ninja.fixed_slit.source_review import load_review_templates, make_source_review, prepare_spectrum
    from nirspec_ninja.fixed_slit.fit_masks import load_source_fit_masks
    from nirspec_ninja.fixed_slit.experimental.assessment import write_assessment
    from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review
    from nirspec_ninja.fixed_slit.experimental.review_ratings import normalize_decisions
    import numpy as np
    import pandas as pd

    output = args.output.resolve()
    raw = args.decisions.read_bytes()
    doc = json.loads(raw)
    rows = json.loads((metadata_path(output,'run_summary.json')).read_text())
    ordered = sorted(rows, key=lambda r: r['rank'])
    ids = [Path(r['input']).stem for r in ordered]
    dataset = hashlib.sha256(json.dumps(ids).encode()).hexdigest()
    if doc.get('schema_version') != 1 or doc.get('dataset') != dataset:
        raise ValueError('Decisions do not match this assessment sample')
    lookup = dict(zip(ids, ordered))
    saved_path = metadata_path(output,'human_review_decisions.json')
    saved = json.loads(saved_path.read_text()) if saved_path.exists() else json.loads(raw)
    if saved.get('dataset') != dataset:
        raise ValueError('Saved review decisions belong to another sample')
    for key in ('schema_version', 'dataset', 'exported_at'):
        if key in doc:
            saved[key] = doc[key]
    pending = []
    # Validate every requested change before writing any mask or review product.
    for source, decision in doc['decisions'].items():
        if source not in lookup:
            raise ValueError(f'Unknown source: {source}')
        for mask in decision['masks']:
            if (not np.isfinite(mask['lo']) or not np.isfinite(mask['hi'])
                    or not 0 < mask['lo'] < mask['hi'] <= 5.3
                    or not isinstance(mask['reason'], str)):
                raise ValueError(f'Invalid mask for {source}: {mask}')
        if decision['masks']:
            row = lookup[source]
            if row['status'] != 'ok':
                raise ValueError(f'Cannot refit an unassessed source: {source}')
            diagnostic = json.loads(Path(row['png']).with_suffix('.json').read_text())
            applied = diagnostic.get('fit_exclusions_um', [])
            if any(not any(lo <= mask['lo'] and hi >= mask['hi'] for lo,hi,_ in applied)
                   for mask in decision['masks']):
                pending.append((source, row, decision['masks']))
    if not pending:
        saved['decisions'].update(doc['decisions'])
        saved['decisions'] = normalize_decisions(rows, saved['decisions'])
        saved_path.write_text(json.dumps(saved, indent=2) + '\n')
        write_assessment(rows, output, total=len(rows))
        write_html_review(output)
        print('Review decisions imported; no unapplied mask requests found')
        return
    batch = output / 'manual_mask_batches' / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    batch.mkdir(parents=True)
    (batch / 'decisions.json').write_bytes(raw)
    shutil.copy2(metadata_path(output,'run_summary.json'), batch / 'run_summary_before.json')
    families, provenance = load_review_templates()
    changes = []
    for source, row, masks in pending:
        row_before = json.loads(json.dumps(row))
        png = Path(row['png'])
        old = json.loads(png.with_suffix('.json').read_text())
        backup = batch / source
        backup.mkdir()
        for suffix in ('.png', '.json', '.csv'):
            shutil.copy2(png.with_suffix(suffix), backup / png.with_suffix(suffix).name)
        mask_file = fit_mask_path(output,source)
        exclusions = list(load_source_fit_masks(mask_file))
        if mask_file.exists():
            shutil.copy2(mask_file, backup / mask_file.name)
        for mask in masks:
            entry = (mask['lo'], mask['hi'], mask['reason'])
            if entry not in exclusions:
                exclusions.append(entry)
        try:
            mask_file.write_text(json.dumps(dict(exclusions_um=exclusions), indent=2) + '\n')
            result = make_source_review(row['extraction'], output, families, provenance,
                s2d=old['s2d'], aligned_2d=True, mask_nod_artifacts=False, **old['settings'])
            if result['status'] != 'ok':
                raise RuntimeError(f'Refit failed: {source}: {result}')
            new = json.loads(png.with_suffix('.json').read_text())
            if new['input_sha256'] != old['input_sha256'] or new['s2d_sha256'] != old['s2d_sha256']:
                raise RuntimeError(f'Extraction or S2D changed: {source}')
            for key in ('cal_preparation', 'visit_screening', 'background_guard'):
                if key in old:
                    new[key] = old[key]
            table = pd.read_csv(png.with_suffix('.csv'))
            original = pd.read_csv(new['input'], comment='#')
            _, _, _, edges, _ = prepare_spectrum(original)
            for mask in masks:
                overlap = (edges[:, 1] >= mask['lo']) & (edges[:, 0] <= mask['hi'])
                assert not table.usable.to_numpy()[overlap].any()
                for family in new['fits']:
                    if new['fits'][family]['best']:
                        assert not table[family + '_used'].to_numpy()[overlap].any()
            row.update(assessment=new['assessment'], galaxy_fit_z=new['fits']['Galaxy']['best']['z'])
            png.with_suffix('.json').write_text(json.dumps(new, indent=2, allow_nan=False) + '\n')
            (metadata_path(output,'run_summary.json')).write_text(json.dumps(rows, indent=2, allow_nan=False) + '\n')
            changes.append(dict(source=source, rank=row['rank'], masks=masks,
                previous_z=old['fits']['Galaxy']['best']['z'], new_z=row['galaxy_fit_z'],
                input_sha256=new['input_sha256'], verified_masks=True))
            (batch / 'applied_masks.json').write_text(json.dumps(changes, indent=2) + '\n')
            write_assessment(rows, output, total=len(rows))
            print(f"Rank {row['rank']}: z {changes[-1]['previous_z']:.4f} -> {row['galaxy_fit_z']:.4f}", flush=True)
        except Exception:
            # A failed refit must not leave a new mask paired with an old fit.
            for suffix in ('.png', '.json', '.csv'):
                shutil.copy2(backup / png.with_suffix(suffix).name, png.with_suffix(suffix))
            saved_mask = backup / mask_file.name
            if saved_mask.exists():
                shutil.copy2(saved_mask, mask_file)
            else:
                mask_file.unlink(missing_ok=True)
            row.clear()
            row.update(row_before)
            (metadata_path(output,'run_summary.json')).write_text(json.dumps(rows, indent=2, allow_nan=False) + '\n')
            write_assessment(rows, output, total=len(rows))
            write_html_review(output)
            raise
    saved['decisions'].update(doc['decisions'])
    saved['decisions'] = normalize_decisions(rows, saved['decisions'])
    saved_path.write_text(json.dumps(saved, indent=2) + '\n')
    write_assessment(rows, output, total=len(rows))
    write_html_review(output)
    print(f'Applied masks to {len(changes)} spectra; audit: {batch}', flush=True)


if __name__ == '__main__':
    main()
