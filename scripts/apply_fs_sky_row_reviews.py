#!/usr/bin/env python3
"""Apply human ratings for the four December 2 sky-row recovery trials."""
from pathlib import Path
import json,hashlib,shutil,copy,collections,argparse
from datetime import datetime,timezone
import pandas as pd
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review
from nirspec_ninja.fixed_slit.experimental.spectral_metrics import median_band_fnu
from manage_fs_secondary_review import ROOT as p

def dump(f,v):f.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--queried',action='store_true');args=parser.parse_args()
 o=p/('recovery_attempts/queried_apertures_20261202' if args.queried else 'recovery_attempts/sky_rows_20261202');trials=json.loads((o/'run_summary.json').read_text());rows=json.loads((p/'run_summary.json').read_text());doc=json.loads((p/'human_review_decisions.json').read_text());td=json.loads((o/'human_review_decisions.json').read_text());t=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv');metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');overrides=json.loads((p/'source_background_overrides.json').read_text());b=p/'provenance/sky_row_reviews'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');b.mkdir(parents=True)
 for f in [*p.glob('*.json'),*p.glob('*.md'),p/'REVIEW.html',*list((p/'reports').glob('*'))]:
  if f.is_file():q=b/f.relative_to(p);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,q)
 def place(f,relative):
  f=Path(f);q=p/relative;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,q);assert hashlib.sha256(f.read_bytes()).digest()==hashlib.sha256(q.read_bytes()).digest();return str(q)
 for trial in trials:
  n=trial['original_rank'];ident=Path(trial['input']).stem
  if n==33:
   assert ident not in set(t.source_product_id);td['decisions'][ident].update(status='skipped',notes='Excluded: selected-nod exposure 466.844 s <500 s.');continue
  status='good' if args.queried or n in (146,22) else 'bad';note='Human accepted sky-row recovery on 2026-12-02.' if status=='good' else 'diffraction spike';decision=dict(status=status,notes=note,masks=[]);td['decisions'][ident]=decision;doc['decisions'][ident]=decision;i=t.index[t.source_product_id==ident][0];old=next(r for r in rows if Path(r['input']).stem==ident)
  if status=='bad':t.loc[i,'human_review']='bad';t.loc[i,'human_notes']=note;continue
  assert trial['status']=='ok' and t.loc[i,'selected_nod_exposure_s']>=500
  r=copy.deepcopy(trial)
  for k in ['rank','original_rank','origin_batch','input','original_selection_input']:r[k]=old[k]
  r['recovered_from_skipped']=True;r['recovery_parent']=str(o)
  one=place(trial['extraction'],Path('1D_spectra/good')/Path(trial['extraction']).name);png=place(trial['png'],Path('PNGs/good/review')/Path(trial['png']).name);epng=place(trial['extraction_png'],Path('PNGs/good/extraction')/Path(trial['extraction_png']).name);two=place(trial['cal_preparation']['s2d'],Path('2D_spectra/good')/Path(trial['cal_preparation']['s2d']).name)
  for suffix in ['_background.json','_aperture.json','_morphology.json']:
   f=Path(trial['extraction']).with_name(Path(trial['extraction']).stem+suffix)
   if f.exists():place(f,Path('1D_spectra/good')/f.name)
  for suffix in ['.json','.csv']:
   f=Path(trial['png']).with_suffix(suffix)
   if f.exists():place(f,Path('PNGs/good/review')/f.name)
  r.update(extraction=one,png=png,extraction_png=epng);r['cal_preparation']['s2d']=two;rows[rows.index(old)]=r
  d=json.loads(Path(png).with_suffix('.json').read_text());d.update(input=one,s2d=two,cal_preparation=r['cal_preparation']);dump(Path(png).with_suffix('.json'),d)
  values=dict(human_review='good',human_notes=note,processing_status='ok',processing_reason='',corrected_trace_sig2=float(d['metadata']['trace_sig2']),best_family=r['assessment']['best_family'],galaxy_fit_z=r['galaxy_fit_z'],morphology=r['assessment']['morphology'],spectrum_1d=str(Path(one).relative_to(p)),spectrum_2d=str(Path(two).relative_to(p)),review_png=str(Path(png).relative_to(p)),extraction_png=str(Path(epng).relative_to(p)),background_png='')
  frame=pd.read_csv(one,comment='#');median,nv,nt=median_band_fnu(frame.wave.to_numpy(float),frame.fnu.to_numpy(float));m=dict(source=t.loc[i,'source'],input_csv=one,input_sha256=hashlib.sha256(Path(one).read_bytes()).hexdigest(),human_notes=note,median_fnu_2p5_3p5_ujy=median*1e6,median_band_valid_bins=nv,median_band_total_bins=nt,line_status='not_measured',line_quality_notes='Sky-row recovery: line measurements pending',ew_status='not_measured');values.update({k:v for k,v in m.items() if k in t})
  for k,v in values.items():t.loc[i,k]=v
  assert m['source'] not in set(metrics.source);metrics=pd.concat([metrics,pd.DataFrame([m])],ignore_index=True);overrides[ident]=dict(allow_partial_aperture=True,background_row_indices=r['background_guard']['background_rows'],reason=r['recovery_notes'])
 for name,v in [('run_summary.json',rows),('human_review_decisions.json',doc),('source_background_overrides.json',overrides)]:dump(p/name,v)
 dump(o/'human_review_decisions.json',td);write_html_review(o);write_html_review(p);t.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False)
 for status in ['good','bad','skipped','unreviewed','mask requested']:t[t.human_review==status].to_csv(p/'reports'/f'{status.replace(" ","_")}_sources.csv',index=False)
 metrics.to_csv(p/'reports/good_source_spectral_metrics.csv',index=False);stats=json.loads((p/'reports/statistics.json').read_text());stats.update(human_ratings=t.human_review.value_counts().to_dict(),processing=dict(collections.Counter(r['status'] for r in rows)),by_origin={b:x.human_review.value_counts().to_dict() for b,x in t.groupby('origin_batch')},sky_row_recoveries_approved=2,queried_partial_apertures_approved=2 if args.queried else 0);dump(p/'reports/statistics.json',stats)
 f=o/'ASSESSMENT.md';f.write_text(f.read_text()+'\n## Human decisions, 2026-12-02\n\nApproved trial extractions are merged into the main sample. See human_review_decisions.json for source-specific ratings; prior decisions are preserved in provenance.\n');print(stats['human_ratings'])
if __name__=='__main__':main()
