"""The optional notebook assessment reads existing spectra without extraction."""
import json
from pathlib import Path
from concurrent.futures import Future
from unittest.mock import patch
from nirspec_ninja.fixed_slit.experimental import analyze_extracted as analysis


def test_analysis_uses_existing_csv_and_matched_s2d(tmp_path):
    source=tmp_path/'source.csv';source.write_text('existing measured spectrum')
    s2d=tmp_path/'corrected.fits';s2d.touch()
    source.with_name('source_background.json').write_text(json.dumps(dict(input=str(s2d))))
    png=tmp_path/'review.png';png.with_suffix('.json').write_text(json.dumps(dict(assessment={},fits={'Galaxy':{'best':{'z':2.}}})))
    analysis.OUTPUT=tmp_path;analysis.FAMILIES={};analysis.PROVENANCE={}
    row=dict(rank=1,input=str(source),trace_sig2=30.,relative_parent='visit',visit_screening=dict(rejected=False,reasons=[]))
    with patch.object(analysis,'read_metadata',return_value=dict(GRATING='PRISM',trace_sig2='30.')), \
         patch.object(analysis,'screen_spectrum',return_value=None), \
         patch.object(analysis,'make_source_review',return_value=dict(status='ok',png=str(png))) as review, \
         patch('nirspec_ninja.fixed_slit.source_extraction.extract_source_s2d') as extract, \
         patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d') as prepare:
        result=analysis.analyze_one(row)
    assert result['status']=='ok',result
    assert review.call_args.args[0]==source
    assert review.call_args.args[1]==tmp_path/'visit'
    assert review.call_args.kwargs['s2d']==s2d
    assert review.call_args.kwargs['mask_nod_artifacts'] is False
    extract.assert_not_called();prepare.assert_not_called()
    assert source.read_text()=='existing measured spectrum'


def test_scan_can_write_report_to_same_fs_sources_directory(tmp_path):
    source=tmp_path/'visit'/'2026-01-12_VID06368040001_s200a1_s000000001_s2d_source_extract.csv'
    source.parent.mkdir();source.write_text('##trace_sig2  15.0\n')
    class Pool:
        def __init__(self,**kwargs):pass
        def __enter__(self):return self
        def __exit__(self,*args):pass
        def submit(self,fn,row):
            future=Future();future.set_result(dict(row,analysis_mode='existing_extractions',extraction=row['input'],status='skipped',reason='below cut'));return future
    with patch.object(analysis,'load_visit_screen',return_value={}), \
         patch.object(analysis,'read_metadata',return_value=dict(trace_sig2='15.')), \
         patch.object(analysis,'visit_screen_record',return_value=dict(rejected=False,reasons=[])), \
         patch.object(analysis,'ProcessPoolExecutor',Pool):
        result=analysis.analyze_extracted(tmp_path,tmp_path,workers=1)
    assert len(result)==1
    assert (tmp_path/'ASSESSMENT.md').is_file()
    assert (tmp_path/'run_summary.json').is_file()
    assert source.read_text()=='##trace_sig2  15.0\n'


def test_standalone_cli_defaults_outputs_to_fs_sources(tmp_path,capsys):
    import sys
    with patch.object(sys,'argv',['analyze_extracted_fs_sources.py',str(tmp_path)]), \
         patch.object(analysis,'analyze_extracted',return_value=[]) as run:
        assert analysis.main()==0
    assert run.call_args.args==(tmp_path,tmp_path)
    assert run.call_args.kwargs==dict(workers=3,reject_file=None,glow_file=None)
    assert str(tmp_path/'ASSESSMENT.md') in capsys.readouterr().out
