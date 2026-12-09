"""Queue validation, source isolation, subprocess failures, and job completion."""
import json
from types import SimpleNamespace
from pathlib import Path
import pytest
from nirspec_ninja.fixed_slit.experimental.live_review import ReviewService
from nirspec_ninja.fixed_slit.experimental.html_review import review_data


def sample(tmp_path):
    (tmp_path/'run_summary.json').write_text(json.dumps([
        dict(rank=1,input='source.csv',status='ok',galaxy_fit_z=1.,
             png=str(tmp_path/'source_review.png'),assessment={'best_family':'Galaxy'}),
        dict(rank=2,input='skipped.csv',status='skipped')]))
    return review_data(tmp_path)['dataset']


def test_live_request_refits_only_selected_source_and_reports_completion(tmp_path):
    dataset=sample(tmp_path); calls=[]
    def runner(command, **kwargs):
        request=json.loads(Path(command[2]).read_text());calls.append(request)
        assert list(request['decisions'])==['source']
        assert request['decisions']['source']['notes']=='artifact note'
        return SimpleNamespace(returncode=0)
    service=ReviewService(tmp_path,runner)
    try:
        job=service.submit(dict(dataset=dataset,source='source',notes='artifact note',mask=dict(lo=4.9,hi=5.1,reason='artifact')))
        service.pool.shutdown(wait=True)
        assert service.jobs[job]['status']=='complete'
        assert service.jobs[job]['result']['id']=='source'
        assert len(calls)==1
        for request in [dict(dataset='wrong',source='source'),dict(dataset=dataset,source='skipped'),
                        dict(dataset=dataset,source='../source'),
                        dict(dataset=dataset,source='source',mask=dict(lo=5.1,hi=4.9,reason='bad'))]:
            with pytest.raises(ValueError):service.submit(request)
    finally:service.pool.shutdown(wait=True)


def test_failed_refit_is_visible(tmp_path):
    dataset=sample(tmp_path)
    service=ReviewService(tmp_path,lambda *a,**kw: SimpleNamespace(returncode=1))
    try:
        job=service.submit(dict(dataset=dataset,source='source',mask=dict(lo=4.9,hi=5.1,reason='artifact')))
        service.pool.shutdown(wait=True)
        assert service.jobs[job]['status']=='failed'
        assert 'refit.log' in service.jobs[job]['error']
    finally:service.pool.shutdown(wait=True)


def test_failed_application_restores_masks_and_review_products(tmp_path, monkeypatch):
    import importlib.util
    from nirspec_ninja.fixed_slit import source_review
    from nirspec_ninja.fixed_slit.experimental import assessment, html_review
    dataset=sample(tmp_path)
    rows=json.loads((tmp_path/'run_summary.json').read_text())
    rows[0]['extraction']='existing.csv'
    (tmp_path/'run_summary.json').write_text(json.dumps(rows))
    png=tmp_path/'source_review.png'
    png.write_bytes(b'old image');png.with_suffix('.csv').write_text('old table')
    png.with_suffix('.json').write_text(json.dumps(dict(s2d=None,settings={})))
    mask_file=tmp_path/'source_fit_masks.json'
    mask_file.write_text(json.dumps(dict(exclusions_um=[[4.,4.1,'old exclusion']])))
    original_mask=mask_file.read_bytes()
    decisions=tmp_path/'requests.json'
    decisions.write_text(json.dumps(dict(schema_version=1,dataset=dataset,decisions={
        'source':dict(status='mask requested',notes='',masks=[dict(lo=4.9,hi=5.1,reason='artifact')])})))
    def fail(*a,**kw):
        png.write_bytes(b'partial new image')
        raise RuntimeError('simulated fitting failure')
    monkeypatch.setattr(source_review,'load_review_templates',lambda: ({},{}))
    monkeypatch.setattr(source_review,'make_source_review',fail)
    monkeypatch.setattr(assessment,'write_assessment',lambda *a,**kw: None)
    monkeypatch.setattr(html_review,'write_html_review',lambda *a,**kw: None)
    script=Path(__file__).resolve().parents[1]/'scripts/experimental/source_analysis/apply_fs_review_masks.py'
    spec=importlib.util.spec_from_file_location('apply_masks_test',script)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    monkeypatch.setattr('sys.argv',[str(script),str(decisions),'--output',str(tmp_path)])
    with pytest.raises(RuntimeError,match='simulated fitting failure'):module.main()
    assert mask_file.read_bytes()==original_mask
    assert png.read_bytes()==b'old image'
    assert png.with_suffix('.csv').read_text()=='old table'
    assert json.loads((tmp_path/'run_summary.json').read_text())==rows
