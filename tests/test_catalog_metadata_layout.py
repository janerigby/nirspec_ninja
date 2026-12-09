"""Metadata relocation must preserve review identity, ratings, policy and masks."""
import json
from pathlib import Path
from nirspec_ninja.fixed_slit.experimental.html_review import review_data
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path,fit_mask_path

def test_relocated_review_preserves_all_decisions_and_masks(tmp_path):
    row=dict(rank=1,input='source1.csv',status='ok',extraction=str(tmp_path/'source1.csv'),png=str(tmp_path/'source1_review.png'),galaxy_fit_z=.7,assessment=dict(best_family='Galaxy'))
    values={'run_summary.json':[row],'selected_inputs.json':[dict(rank=1,input='source1.csv')],'human_review_decisions.json':dict(decisions={'source1':dict(status='good',notes='Keep science note',masks=[])}),'sample_policy.json':dict(minimum_selected_nod_exposure_s=500),'source1_fit_masks.json':dict(exclusions_um=[[4.9,5.,'Artifact']])}
    for name,value in values.items():(tmp_path/name).write_text(json.dumps(value))
    before=review_data(tmp_path);meta=tmp_path/'metadata';meta.mkdir();(meta/'fit_masks').mkdir()
    for name in values:
        dest=meta/'fit_masks'/name if name.endswith('_fit_masks.json') else meta/name
        (tmp_path/name).rename(dest)
    assert review_data(tmp_path)==before
    assert metadata_path(tmp_path,'run_summary.json')==meta/'run_summary.json'
    assert fit_mask_path(tmp_path,'source1')==meta/'fit_masks/source1_fit_masks.json'

def test_legacy_assessments_keep_original_paths(tmp_path):
    assert metadata_path(tmp_path,'run_summary.json')==tmp_path/'run_summary.json'
    assert fit_mask_path(tmp_path,'source1')==tmp_path/'source1_fit_masks.json'
