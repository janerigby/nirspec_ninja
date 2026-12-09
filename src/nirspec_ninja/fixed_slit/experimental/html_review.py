"""Generate an offline human-review page; decisions never alter spectra or fits."""
from pathlib import Path
import hashlib
import json
from .review_ratings import normalize_decisions
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path


def review_data(output_dir):
    output = Path(output_dir).resolve()
    records = json.loads((metadata_path(output,'run_summary.json')).read_text())
    sources = []
    for row in sorted(records, key=lambda r: r['rank']):
        source = Path(row['input']).name.removesuffix('.csv')
        mask_path = fit_mask_path(output,source)
        sources.append(dict(id=source, rank=row['rank'], status=row['status'],
            reason=row.get('reason', '').replace('transverse group','across-slit-position combine'), redshift=row.get('galaxy_fit_z'),
            family=row.get('assessment', {}).get('best_family'),
            png=Path(row.get('png') or row['skip_png']).relative_to(output).as_posix() if row.get('png') or row.get('skip_png') else None,
            extraction=Path(row.get('extraction_png') or Path(row['extraction']).with_suffix('.png')).relative_to(output).as_posix() if row.get('extraction') else None,
            applied_masks=json.loads(mask_path.read_text())['exclusions_um'] if mask_path.exists() else []))
    ids = [r['id'] for r in sources]
    if len(set(ids)) != len(ids):
        raise ValueError('Source identifiers must be unique')
    selection = metadata_path(output,'selected_inputs.json')
    if selection.exists():
        selected = sorted(json.loads(selection.read_text()), key=lambda r:r['rank'])
        dataset_ids = [Path(row['input']).stem for row in selected]
        if len(set(dataset_ids)) != len(dataset_ids) or not set(ids) <= set(dataset_ids):
            raise ValueError('Review sources do not match the saved selection')
    else:
        dataset_ids = ids
    # Keep exports compatible while a selected sample is still being processed.
    dataset = hashlib.sha256(json.dumps(dataset_ids).encode()).hexdigest()
    saved = metadata_path(output,'human_review_decisions.json')
    decisions = json.loads(saved.read_text()).get('decisions', {}) if saved.exists() else {}
    decisions = normalize_decisions(records, decisions)
    policy_file = metadata_path(output,'sample_policy.json')
    policy = json.loads(policy_file.read_text()) if policy_file.exists() else {}
    return dict(dataset=dataset, sources=sources, decisions={k:v for k,v in decisions.items() if k in ids}, sample_policy=policy)


def write_html_review(output_dir):
    output = Path(output_dir).resolve()
    payload = json.dumps(review_data(output), allow_nan=False).replace('<', '\\u003c')
    template = Path(__file__).with_name('review_page.html').read_text()
    target = output / 'REVIEW.html'
    target.write_text(template.replace('__REVIEW_DATA__', payload))
    return target
