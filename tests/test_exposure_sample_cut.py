"""The exposure cut is strict below the minimum and preserves unavailable entries."""
import hashlib
import json
from pathlib import Path
import runpy
import numpy as np
from astropy.io import fits


def test_cut_retains_exact_minimum_and_does_not_guess_missing_group_time(tmp_path,monkeypatch):
    previous=tmp_path/'previous';previous.mkdir();output=tmp_path/'filtered';rows=[]
    for rank,seconds in enumerate([399.999,400.,401.,None],1):
        name=f'2026-12-01_VID0000000000{rank}_s200a1_s000000001_s2d_source_extract.csv'
        prep=dict(status='skipped',reason='no selected group')
        if seconds is not None:
            s2d=previous/f'group{rank}.fits';sci=fits.ImageHDU(np.ones((2,2)),name='SCI');sci.header['XPOSURE']=seconds
            fits.HDUList([fits.PrimaryHDU(),sci]).writeto(s2d);prep=dict(status='ok',s2d=str(s2d))
        rows.append(dict(rank=rank,input=name,status='skipped',reason='no supported aperture',trace_sig2=15.,cal_preparation=prep))
    ids=[Path(r['input']).stem for r in rows]
    (previous/'run_summary.json').write_text(json.dumps(rows));(previous/'selected_inputs.json').write_text(json.dumps(rows))
    decisions=dict(schema_version=1,dataset=hashlib.sha256(json.dumps(ids).encode()).hexdigest(),decisions={key:dict(status='skipped',notes='keep note',masks=[]) for key in ids})
    (previous/'human_review_decisions.json').write_text(json.dumps(decisions));before=(previous/'run_summary.json').read_bytes()
    script=Path(__file__).resolve().parents[1]/'scripts/filter_fs_exposure_sample.py'
    monkeypatch.setattr('sys.argv',[str(script),str(previous),'--output',str(output),'--minimum','400'])
    runpy.run_path(str(script),run_name='__main__')
    retained=json.loads((output/'run_summary.json').read_text())
    assert [r['rank'] for r in retained]==[2,3,4]
    assert (previous/'run_summary.json').read_bytes()==before
    policy=json.loads((output/'sample_policy.json').read_text())
    assert policy['excluded_count']==1 and policy['unavailable_selected_nod_count']==1
    assert 'Minimum selected-nod exposure: 400 s' in (output/'ASSESSMENT.md').read_text()
