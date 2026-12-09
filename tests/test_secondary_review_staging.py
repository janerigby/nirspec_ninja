"""Review import validation and scientific merge gates for additional traces."""
import importlib.util
from pathlib import Path
import pytest
spec=importlib.util.spec_from_file_location('secondary_manage',Path(__file__).parents[1]/'scripts/manage_fs_secondary_review.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

def rows():
 return [dict(rank=1,input='/stage/a.csv',source_id='a',parent_source_id='parent',component_index=2,trace_sig2=9.,selected_nod_exposure_s=500.,eligible=True,status='ok',extraction='/stage/a.csv',png='/stage/a.png')]

def test_unreviewed_and_mask_requested_cannot_merge():
 r=rows();assert not m.merge_plan(r,{})['accepted_additions']
 for status,masks in [('mask requested',[]),('good',[{'lo':4.,'hi':4.1,'reason':'artifact'}])]:
  assert not m.merge_plan(r,{'a':dict(status=status,notes='',masks=masks)})['accepted_additions']
 assert len(m.merge_plan(r,{'a':dict(status='good',notes='',masks=[])})['accepted_additions'])==1

def test_human_good_cannot_override_failed_cut_or_failed_assessment():
 for eligible,status in [(False,'ok'),(True,'failed')]:
  r=rows();r[0].update(eligible=eligible,status=status)
  assert not m.merge_plan(r,{'a':dict(status='good',notes='',masks=[])})['accepted_additions']

def test_export_cannot_target_another_sample_or_unknown_id():
 r=rows();doc={'schema_version':1,'dataset':m.dataset_id(r),'decisions':{'a':dict(status='good',notes='',masks=[])}}
 assert m.validate(doc,r)==doc
 with pytest.raises(ValueError):m.validate({**doc,'dataset':'other'},r)
 with pytest.raises(ValueError):m.validate({**doc,'decisions':{'unknown':doc['decisions']['a']}},r)
 with pytest.raises(ValueError):m.validate({**doc,'decisions':{'a':dict(status='good',notes='',masks=[dict(lo=4.,hi=3.,reason='bad')])}},r)

@pytest.mark.parametrize('sig,exposure,expected',[(8,500,False),(8.01,500,True),(9,499.9,False),(9,None,False),(None,500,False),(float('nan'),500,False)])
def test_final_sample_cut_boundaries(sig,exposure,expected):
 assert m.passes_cuts(sig,exposure)==expected
