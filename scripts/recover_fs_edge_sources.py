#!/usr/bin/env python3
"""Human-requested partial-aperture trials; keep the released spectra unchanged."""
import json,sys,copy,shutil,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
sys.path.insert(0,'/Users/jrrigby1/AI_experiments/References_and_Tools/grizli')
import numpy as np
from astropy.io import fits
from nirspec_ninja.fixed_slit.source_extraction import extract_source_s2d
from nirspec_ninja.fixed_slit.source_review import load_review_templates,make_source_review
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask
P=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0')
O=P/'recovery_attempts'/'slit_edge_review_20261201'
FAMILIES=PROVENANCE=None

def initialize():
 global FAMILIES,PROVENANCE
 FAMILIES,PROVENANCE=load_review_templates()

def process(pair):
 original,recipe=pair;r=copy.deepcopy(original);n=r['original_rank'];stem=Path(r['input']).stem;source=Path(r['cal_preparation']['s2d']);out=O/f'source_{n}';out.mkdir(exist_ok=True)
 with fits.open(source) as h:
  data=np.array(h['SCI'].data,float);error=np.array(h['ERR'].data,float);wave=np.array(h['WAVELENGTH'].data,float);dq=np.array(h['DQ'].data) if 'DQ' in h else None
  if 'WHT' in h:data[np.asarray(h['WHT'].data)<=0]=np.nan
 good,excluded=spatial_pixel_mask(SlitPixels('',data,wave,error,dq),5);available=np.flatnonzero(~excluded&good.any(axis=1));sky=None
 if recipe.get('side')=='bottom':sky=available[:recipe['count']].tolist()
 if recipe.get('side')=='top':sky=available[-recipe['count']:].tolist()
 if 'rows' in recipe:sky=list(recipe['rows'])
 note=recipe['note']+(f'; zero-based background rows {sky}' if sky else '; retain automatic green background rows')
 minimum=8. if r.get('origin_batch')=='pilot' else 10.
 options=dict(threshold=minimum,clip_nan=5,center_hint=r['cal_preparation']['center_hint'],mask_nod_artifacts=False,aperture_mode='fixed',prism_smoothing_um=.5,allow_partial_aperture=True)
 if sky is not None:options['background_row_indices']=sky
 extracted=extract_source_s2d(source,out,**options)
 audit=dict(original_source_number=n,source=stem,request=recipe,extraction_options=options,extraction_result=extracted,notes=note)
 (out/'recovery_provenance.json').write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n')
 r['input']=str(O/'selection_inputs'/Path(r['input']).name);r['rank']=n;r['recovery_notes']=note;r['original_human_status']='skipped'
 if extracted['status']!='ok':
  r.update(status='skipped',reason=extracted.get('reason','extraction failed'));print(n,r['reason'],flush=True);return r
 mask=P/(stem+'_fit_masks.json')
 if mask.exists():shutil.copy2(mask,out/mask.name)
 review=make_source_review(extracted['output'],out,FAMILIES,PROVENANCE,s2d=source,min_significance=minimum,aligned_2d=True,mask_nod_artifacts=False)
 if review['status']!='ok':raise RuntimeError(review)
 png=Path(review['png']);d=json.loads(png.with_suffix('.json').read_text());d.update(cal_preparation=r['cal_preparation'],visit_screening=r['visit_screening'],background_guard=extracted['background_guard'],recovery_notes=note);png.with_suffix('.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
 r.pop('reason',None);r.pop('skip_png',None);r.update(status='ok',extraction=extracted['output'],extraction_png=extracted['plot'],png=str(png),assessment=d['assessment'],galaxy_fit_z=d['fits']['Galaxy']['best']['z'],background_guard=extracted['background_guard'],extraction_mode='fixed')
 print(n,'extracted',note,flush=True);return r

def main():
 from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review
 from nirspec_ninja.fixed_slit.experimental.assessment import write_assessment
 O.mkdir(parents=True,exist_ok=False);(O/'selection_inputs').mkdir()
 rows=json.loads((P/'run_summary.json').read_text());recipes={
 40:dict(note='Human requested extraction of available flux despite slit edge'),
 49:dict(side='bottom',count=6,note='Human requested bottom 4–6 usable rows; use six'),
 82:dict(note='Human requested extraction despite slit edge'),
 116:dict(note='Human requested extraction despite slit edge'),
 129:dict(side='top',count=4,note='Human requested top four usable rows'),
 141:dict(note='Human approved the green background region; extract despite slit edge'),
 144:dict(side='bottom',count=4,note='Human requested trial using bottom four usable rows'),
 154:dict(note='Human requested extraction despite slit edge'),
 159:dict(note='Human requested extraction despite slit edge')}
 selected=[]
 for n in recipes:
  row=next(r for r in rows if r['origin_batch']=='main' and r['original_rank']==n);selected.append(row)
  shutil.copy2(row['input'],O/'selection_inputs'/Path(row['input']).name)
 selection=[dict(input=str(O/'selection_inputs'/Path(r['input']).name),s2d=r['cal_preparation']['s2d'],rank=r['original_rank'],sig=r['trace_sig2'],visit_screening=r['visit_screening']) for r in selected]
 (O/'selected_inputs.json').write_text(json.dumps(selection,indent=2)+'\n');(O/'assessment_settings.json').write_text(json.dumps(dict(min_significance=10.))+'\n')
 results=[]
 with ProcessPoolExecutor(max_workers=3,mp_context=mp.get_context('spawn'),initializer=initialize) as pool:
  futures=[pool.submit(process,(r,recipes[r['original_rank']])) for r in selected]
  for future in as_completed(futures):
   results.append(future.result());results.sort(key=lambda r:r['rank']);(O/'run_summary.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
 ids=[Path(r['input']).stem for r in sorted(selection,key=lambda r:r['rank'])]
 decisions={Path(r['input']).stem:dict(status='unreviewed' if r['status']=='ok' else 'skipped',notes=r['recovery_notes'],masks=[]) for r in results}
 (O/'human_review_decisions.json').write_text(json.dumps(dict(schema_version=1,dataset=hashlib.sha256(json.dumps(ids).encode()).hexdigest(),decisions=decisions),indent=2)+'\n')
 write_assessment(results,O,total=len(results));write_html_review(O)
 print('Final:',sum(r['status']=='ok' for r in results),'of',len(results),'extracted;',O,flush=True)

if __name__=='__main__':main()
