"""Review exports retain their sample identity while batch results accumulate."""
import json
from nirspec_ninja.fixed_slit.experimental.html_review import review_data


def test_dataset_identity_uses_full_selection_during_processing(tmp_path):
    selection=[dict(rank=1,input='source1.csv'),dict(rank=2,input='source2.csv')]
    (tmp_path/'selected_inputs.json').write_text(json.dumps(selection))
    rows=[dict(selection[0],status='skipped',reason='background unavailable')]
    (tmp_path/'run_summary.json').write_text(json.dumps(rows))
    partial=review_data(tmp_path)
    rows.append(dict(selection[1],status='skipped',reason='below cut'))
    (tmp_path/'run_summary.json').write_text(json.dumps(rows))
    complete=review_data(tmp_path)
    assert len(partial['sources'])==1
    assert len(complete['sources'])==2
    assert partial['dataset']==complete['dataset']
