"""Assessment extraction and review must use the corrected CAL-derived S2D."""
import json
import pytest
from pathlib import Path
from unittest.mock import patch
from nirspec_ninja.fixed_slit.experimental import workflow
from nirspec_ninja.fixed_slit.experimental.assessment import write_assessment


@pytest.mark.parametrize('minimum',[8.,10.,15.,20.])
def test_assessment_routes_extraction_and_review_to_corrected_s2d(tmp_path,minimum):
    workflow.OUT=tmp_path
    workflow.CAL_DIR=None
    workflow.MODELS={}
    workflow.PROVENANCE={}
    prepared=dict(status='ok',s2d='corrected_s2d.fits',center_hint=12.,
                  cal_artifacts=dict(status='complete'))
    extracted=dict(status='ok',output='spectrum.csv',background_guard={})
    png=tmp_path/'review.png'
    png.with_suffix('.json').write_text(json.dumps(dict(assessment={},fits={'Galaxy':{'best':{'z':1.}}})))
    row=dict(rank=1,input='old.csv',s2d='original_s2d.fits',sig=30.,min_significance=minimum,visit_screening=dict(rejected=False))
    with patch.object(workflow,'read_metadata',side_effect=[{},dict(trace_sig2=30.)]), \
         patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d',return_value=prepared) as prepare, \
         patch.object(workflow,'extract_source_s2d',return_value=extracted) as extract, \
         patch('nirspec_ninja.fixed_slit.redshift.screen_spectrum',return_value=None), \
         patch.object(workflow,'make_source_review',return_value=dict(status='ok',png=str(png))) as review:
        result=workflow.process(row)
    assert result['status']=='ok',result
    assert extract.call_args.args[0]=='corrected_s2d.fits'
    assert extract.call_args.kwargs['mask_nod_artifacts'] is False
    assert extract.call_args.kwargs['center_hint']==12.
    assert prepare.call_args.kwargs['threshold']==min(10.,minimum)
    assert extract.call_args.kwargs['threshold']==min(10.,minimum)
    assert 'flatness' not in extract.call_args.kwargs
    assert review.call_args.kwargs['min_significance']==minimum
    assert review.call_args.kwargs['s2d']=='corrected_s2d.fits'
    assert review.call_args.kwargs['mask_nod_artifacts'] is False
    assert result['cal_preparation']==prepared


def test_assessment_reports_real_skip_and_failure_reasons(tmp_path):
    rows=[dict(rank=1,input='VID00000000001_s200a1_test',trace_sig2=30.,status='skipped',reason='no supported source within a transverse group'),
          dict(rank=2,input='VID00000000002_s200a1_test',trace_sig2=30.,status='failed',reason='missing CAL')]
    text=write_assessment(rows,tmp_path).read_text()
    assert '1 skipped and 1 failed' in text
    assert 'Skipped: no supported source' in text
    assert 'Failed: missing CAL' in text
    assert 'pink outlines' not in text


def test_unsupported_apertures_are_scientific_skips(tmp_path):
    workflow.OUT=tmp_path;workflow.CAL_DIR=None
    prepared=dict(status='ok',s2d='corrected_s2d.fits',center_hint=12.)
    row=dict(rank=1,input='old.csv',s2d='original_s2d.fits',sig=30.,visit_screening=dict(rejected=False))
    with patch.object(workflow,'read_metadata',return_value={}), \
         patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d',return_value=prepared), \
         patch.object(workflow,'extract_source_s2d',return_value=dict(status='skipped',reason='insufficient background rows')) as extract, \
         patch.object(workflow,'make_source_review') as review:
        result=workflow.process(row)
    assert result['status']=='skipped'
    assert 'insufficient background rows' in result['reason']
    assert [c.kwargs['aperture_mode'] for c in extract.call_args_list]==['psf','fixed']
    review.assert_not_called()


def test_rerun_preserves_selection_snapshots_and_rejects_conflicts(tmp_path):
    import pytest
    selection=tmp_path/'selection.json';selection.write_text('[]\n')
    ledger=tmp_path/'screening_ledger.csv';ledger.write_text('existing screening\n')
    output=tmp_path/'output'
    workflow.rerun_selected(selection,output,workers=1)
    assert (output/'selected_inputs.json').read_bytes()==selection.read_bytes()
    assert (output/ledger.name).read_bytes()==ledger.read_bytes()
    (output/ledger.name).write_text('user edited screening\n')
    with pytest.raises(ValueError,match='choose a new output directory'):
        workflow.rerun_selected(selection,output,workers=1)
    assert (output/ledger.name).read_text()=='user edited screening\n'
    assert selection.read_text()=='[]\n'


def test_notebook_omits_standalone_analysis_and_preserves_enabled_nod_flag():
    notebook=Path(__file__).resolve().parents[1]/'Reduce-and-extract_fixedslit-multicores_v2.ipynb'
    cells=json.loads(notebook.read_text())['cells']
    sources=[''.join(c['source']) for c in cells]
    assert not any('if RUN_REDSHIFTS:' in s or 'if RUN_ASSESSMENT:' in s for s in sources)
    assert not any(s.startswith('## Analyze the extracted') or s.startswith('## Optional nod-aware') for s in sources)
    switches=next(s for s in sources if 'RUN_LEVEL3   =' in s)
    assert 'FIND_NOD_ARTIFACTS = True' in switches
    for c in cells:
        if c['cell_type']=='code':compile(''.join(c['source']),'notebook','exec')


def test_assessment_rejects_stale_staged_cal(tmp_path):
    workflow.OUT=tmp_path/'output';workflow.OUT.mkdir()
    staging=workflow.OUT/'inputs';staging.mkdir()
    source=tmp_path/'original_s2d.fits';source.touch()
    old=tmp_path/'old_cal.fits';old.write_bytes(b'old CAL')
    workflow.CAL_DIR=tmp_path/'new';workflow.CAL_DIR.mkdir()
    new=workflow.CAL_DIR/'original_cal.fits';new.write_bytes(b'new CAL')
    staged=staging/new.name;staged.symlink_to(old)
    row=dict(rank=1,input='old.csv',s2d=str(source),sig=30.,visit_screening=dict(rejected=False))
    with patch.object(workflow,'read_metadata',return_value={}), \
         patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d') as prepare:
        result=workflow.process(row)
    assert result['status']=='failed'
    assert 'Staged input differs' in result['reason']
    assert staged.resolve()==old
    prepare.assert_not_called()
    workflow.CAL_DIR=None


def test_report_uses_saved_threshold(tmp_path):
    (tmp_path/'assessment_settings.json').write_text(json.dumps(dict(min_significance=15.)))
    text=write_assessment([],tmp_path).read_text()
    assert 'cut: >15;' in text
    assert 'cut: >20;' not in text


def test_human_review_column_matches_source_ids_and_defaults_to_unreviewed(tmp_path):
    rows=[dict(rank=i,input=f'VID0000000000{i}_s200a1_test.csv',trace_sig2=16.,status='skipped',reason='background unavailable') for i in range(1,5)]
    (tmp_path/'human_review_decisions.json').write_text(json.dumps(dict(decisions={
        Path(rows[0]['input']).stem:dict(status='good'),
        Path(rows[1]['input']).stem:dict(status='bad'),
        Path(rows[2]['input']).stem:dict(status='mask requested')})))
    text=write_assessment(rows,tmp_path).read_text()
    assert '| Source | Human review |' in text
    for rank,label in [(1,'Good'),(2,'Bad'),(3,'Mask requested'),(4,'Skipped')]:
        line=next(line for line in text.splitlines() if line.startswith(f'| V0000000000{rank}_S200A1'))
        assert f'| {label} |' in line


def test_report_source_label_uses_date_visit_and_full_aperture(tmp_path):
    row=dict(rank=1,input='2026-11-11_VID09263005004_s200a1_s000000001_s2d_source_extract.csv',trace_sig2=16.,status='skipped',reason='background unavailable')
    text=write_assessment([row],tmp_path).read_text()
    assert '| 2026-11-11_V09263005004_S200A1 | Skipped |' in text
    assert '| 1 V09263005004' not in text


def test_review_priority_keeps_skipped_separate_and_bad_last(tmp_path):
    rows=[dict(rank=i,input=f'VID0000000000{i}_s200a1_test.csv',trace_sig2=16.,status='skipped',reason='background unavailable') for i in range(1,5)]
    labels={1:'good',2:'bad',3:'mask requested',4:'unreviewed'}
    (tmp_path/'human_review_decisions.json').write_text(json.dumps(dict(decisions={
        Path(r['input']).stem:dict(status=labels[r['rank']]) for r in rows})))
    lines=[line for line in write_assessment(rows,tmp_path).read_text().splitlines() if line.startswith('| V')]
    assert [next(i for i in range(1,5) if f'V0000000000{i}_' in line) for line in lines]==[3,1,4,2]
