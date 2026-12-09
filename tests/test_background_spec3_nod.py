"""Background flags precede outliers/resampling without changing source CALs."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock,patch
import json
import numpy as np
import pytest
from jwst.datamodels import ModelContainer
from stdatamodels.jwst import datamodels as dm
from nirspec_ninja.fixed_slit.background_cal_artifacts import prepare_background_container
from nirspec_ninja.pipeline.background_nod import install_background_nod_hook
from nirspec_ninja.pipeline.notebook_workers import run_jwst_spec3


def container(n=6):
    models=[]
    for i in range(n):
        m=dm.SlitModel(data=np.ones((10,20),np.float32),dq=np.zeros((10,20),np.uint32))
        m.name='S200A1';m.meta.instrument.detector='NRS1';m.meta.instrument.grating='PRISM';m.meta.instrument.filter='CLEAR'
        m.meta.filename=f'exposure{i}_cal.fits';m.meta.dither.position_number=i%3+1
        m.meta.bunit_data='MJy/sr';m.meta.wcsinfo.s_region='unused'
        models.append(m)
    return ModelContainer(models)


def geometry(n):
    return dict(centers=np.repeat([0.,.8],n//2),widths=np.ones(n)*.2)


def test_transverse_groups_keep_all_members_and_only_copy_flags():
    original=container()
    calls=[]
    def detect(models):
        calls.append([m.meta.filename for m in models]);flags=[np.zeros(m.data.shape,bool) for m in models];flags[0][4,5]=True
        return flags,dict(flagged_samples=1,candidates=[])
    with patch('nirspec_ninja.fixed_slit.source_cal.footprint_geometry',return_value=geometry(6)), \
         patch('nirspec_ninja.fixed_slit.background_cal_artifacts.detect_background_artifacts',side_effect=detect):
        working,report=prepare_background_container(original)
    try:
        assert len(calls)==2 and [len(c) for c in calls]==[3,3]
        assert report['retained_exposures']==6
        assert report['newly_flagged_samples']==2
        for i in range(6):
            assert not original[i].dq.any()
            np.testing.assert_array_equal(working[i].data,original[i].data)
        assert working[0].dq[4,5]==1 and working[3].dq[4,5]==1
    finally:working.close();original.close()


def test_unsupported_nods_and_gratings_are_skips():
    original=container(3)
    for m in original:m.meta.dither.position_number=1
    with patch('nirspec_ninja.fixed_slit.source_cal.footprint_geometry',return_value=dict(centers=np.zeros(3))), \
         patch('nirspec_ninja.fixed_slit.background_cal_artifacts.detect_background_artifacts') as detect:
        working,report=prepare_background_container(original)
        assert report['groups'][0]['status']=='skipped';detect.assert_not_called();working.close()
        for m in original:m.meta.instrument.grating='G395M'
        working,report=prepare_background_container(original)
        assert report['groups'][0]['reason']=='Validated PRISM fixed slits only';detect.assert_not_called();working.close()
    original.close()


def test_hook_saves_copy_then_passes_flags_to_original_outlier_step(tmp_path):
    original=container(3);working=original.copy();working[0].dq[4,5]=1
    names=[m.meta.filename for m in working]
    def outliers(value):
        assert value is working and value[0].dq[4,5]==1
        assert all(m.meta.filename==name for m,name in zip(value,names))
        assert list((tmp_path/'_background_nod_inputs').glob('*.fits'))
        return value
    pipe=SimpleNamespace(pixel_replace=SimpleNamespace(skip=False),adaptive_trace_model=SimpleNamespace(skip=False),outlier_detection=SimpleNamespace(run=Mock(side_effect=outliers)),output_file='visit_s200a1_s000000001')
    report=dict(groups=[dict(status='complete')],newly_flagged_samples=1)
    with patch('nirspec_ninja.fixed_slit.background_cal_artifacts.prepare_background_container',return_value=(working,report)):
        owned=install_background_nod_hook(pipe,tmp_path)
        result=pipe.outlier_detection.run(original)
    assert result is working and owned==[working]
    assert pipe.pixel_replace.skip and pipe.adaptive_trace_model.skip
    assert not original[0].dq.any()
    saved=json.loads(next(tmp_path.glob('*_background_nod_artifacts.json')).read_text())
    assert saved['association_members_unchanged']
    assert saved['standard_cal_file'] is None  # Generic ModelContainer has no combined CAL save.
    working.close();original.close()


def test_worker_preserves_outlier_settings_and_closes_working_copies(tmp_path):
    owned=SimpleNamespace(close=Mock());result=SimpleNamespace(close=Mock())
    pipe=SimpleNamespace(outlier_detection=SimpleNamespace(skip=None),run=Mock(return_value=result))
    params=dict(outlier_detection=dict(skip=True))
    with patch('jwst.pipeline.Spec3Pipeline',return_value=pipe), \
         patch('nirspec_ninja.pipeline.background_nod.install_background_nod_hook',return_value=[owned]) as hook, \
         patch('nirspec_ninja.artifacts.pipeline.propagate_stage3'):
        run_jwst_spec3('input.json',str(tmp_path),params,background_nod_aware=True)
    assert pipe.outlier_detection.skip is True
    hook.assert_called_once_with(pipe,str(tmp_path));owned.close.assert_called_once();result.close.assert_called_once()
    assert params==dict(outlier_detection=dict(skip=True))


def test_worker_rejects_replacement_conflict_before_pipeline_run(tmp_path):
    pipe=SimpleNamespace(outlier_detection=SimpleNamespace(skip=None),pixel_replace=SimpleNamespace(skip=None),run=Mock())
    with patch('jwst.pipeline.Spec3Pipeline',return_value=pipe),pytest.raises(ValueError,match='requires'):
        run_jwst_spec3('input.json',str(tmp_path),dict(pixel_replace=dict(skip=False)),background_nod_aware=True)
    pipe.run.assert_not_called()


def test_notebook_routes_enabled_spec3_and_extraction_to_separate_folders():
    import inspect
    from nirspec_ninja.pipeline import notebook_workers as workers
    notebook=Path(__file__).resolve().parents[1]/'Reduce-and-extract_fixedslit-multicores_v2.ipynb'
    cells=json.loads(notebook.read_text())['cells'];captured=[]
    class Pool:
        def __init__(self,*args,**kwargs):pass
        def __enter__(self):return self
        def __exit__(self,*args):pass
        def starmap(self,worker,jobs):
            jobs=list(jobs)
            for job in jobs:inspect.signature(worker).bind(*job)
            captured.append((worker,jobs));return []
    namespace=dict(RUN_LEVEL3=True,RUN_EXTRACT=True,FIND_NOD_ARTIFACTS=True,
        dirs_to_handle=['input'],leggos_out='/out/',pipev='3.0.0',
        sort_out_paths=lambda *a,**k:('epoch','visit','input','/out/epoch/visit/'),
        folder_L2b='L2b/',folder_L3='L3/',folder_extracted='extract/',
        folder_L3_background_nod='L3_nodaware/',folder_extracted_background_nod='extract_nodaware/',
        Path=Path,glob=SimpleNamespace(glob=lambda _:['input_cal.fits']),
        os=SimpleNamespace(path=SimpleNamespace(exists=lambda _:True)),
        writel3asn=Mock(),Pool=Pool,run_jwst_spec3=workers.run_jwst_spec3,
        run_extract=workers.run_extract,summarize_extract=Mock())
    with patch.object(Path,'is_dir',return_value=True):
        for marker in ('if RUN_LEVEL3:','if RUN_EXTRACT:'):
            code=next(''.join(c['source']) for c in cells if c['cell_type']=='code' and marker in ''.join(c['source']))
            exec(code,namespace)
    worker,jobs=captured[0]
    assert worker.func is workers.run_jwst_spec3
    assert worker.keywords==dict(background_nod_aware=True)
    assert jobs[0][1]=='/out/epoch/visit/L3_nodaware/'
    assert captured[1][1][0][0]=='/out/epoch/visit/L3_nodaware/'
    assert captured[1][1][0][1]=='/out/epoch/visit/extract_nodaware/'
    assert namespace['spec3_param_nested_dict']==dict(outlier_detection=dict(skip=False))
