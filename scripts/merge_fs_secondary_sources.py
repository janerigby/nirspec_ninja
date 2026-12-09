#!/usr/bin/env python3
"""Merge reviewed secondary spectra and retain every candidate in the catalog audit.

Copy exact product bytes, preserve primary spectra and ratings, and hold changed
extractions out of Good until their revised products receive a fresh rating.
"""
from pathlib import Path
import collections,copy,csv,hashlib,json,shutil,sys
from datetime import datetime,timezone
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review
from nirspec_ninja.fixed_slit.experimental.spectral_metrics import median_band_fnu
from manage_fs_secondary_review import ROOT,DEFAULT,merge_plan
from build_fs_prism_catalog import label

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def main():
 p=ROOT;s=DEFAULT;rows=json.loads((p/'run_summary.json').read_text());original=copy.deepcopy(rows)
 if any(r.get('origin_batch')=='secondary_20261202' for r in rows):raise ValueError('Secondary batch already merged; use an explicit update for later ratings')
 secondary=json.loads((s/'run_summary.json').read_text());saved=json.loads((s/'human_review_decisions.json').read_text());decisions=saved['decisions'];plan=merge_plan(secondary,decisions);ready={e['source_id'] for e in plan['accepted_additions']}
 doc=json.loads((p/'human_review_decisions.json').read_text());selection=json.loads((p/'selected_inputs.json').read_text());table=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv');fields=list(table.columns);entries=table.to_dict('records');parents={e['source_product_id']:e for e in entries};metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');metricrows=[]
 backup=p/'provenance/secondary_merges'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');backup.mkdir(parents=True)
 for f in list(p.glob('*.json'))+list(p.glob('*.md'))+[p/'REVIEW.html']+list((p/'reports').glob('*')):
  if f.is_file():dest=backup/f.relative_to(p);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
 shutil.copytree(s/'provenance',backup/'staging_provenance');shutil.copy2(s/'human_review_decisions.json',backup/'staging_decisions.json');dump(backup/'staging_run_summary.json',secondary);dump(backup/'evaluated_merge_plan.json',plan);shutil.copy2(__file__,backup/Path(__file__).name)
 copies=[];audit=[]
 def place(source,relative):
  source=Path(source);target=p/relative;target.parent.mkdir(parents=True,exist_ok=True)
  if target.exists():assert sha(target)==sha(source),target
  else:shutil.copy2(source,target)
  assert sha(target)==sha(source);copies.append(dict(source=str(source),target=str(target.relative_to(p)),sha256=sha(target)));return str(target)
 for r in secondary:
  ident=r['source_id'];prior=copy.deepcopy(decisions.get(ident,dict(status='skipped' if not r['eligible'] else 'unreviewed',notes='',masks=[])))
  rating='good' if ident in ready else 'unreviewed' if prior['status']=='good' else prior['status']
  note=prior['notes']
  if r.get('requires_revision_review') and prior['status']=='good':note=(note+'; Earlier Good rating predates revised extraction; awaiting review.').strip('; ')
  decision={**prior,'status':rating,'notes':note};doc['decisions'][ident]=decision
  new=copy.deepcopy(r);new.update(rank=len(rows)+1,original_rank=r['rank'],origin_batch='secondary_20261202',extraction_mode='joint_spatial_profile',secondary_review_origin=str(s),previous_review=prior)
  one=place(r['extraction'],Path('1D_spectra')/rating/Path(r['extraction']).name);new.update(input=one,extraction=one)
  two=place(s/'2D_spectra'/(ident+'_s2d.fits'),Path('2D_spectra')/rating/(ident+'_s2d.fits'));new['cal_preparation']=dict(status='ok',s2d=two)
  png=place(r.get('png') or r['skip_png'],Path('PNGs')/rating/'review'/(ident+'_review.png'))
  new['png']=png if r['status']=='ok' else None;new['skip_png']=png if r['status']!='ok' else None;new['extraction_png']=png
  diag=Path(r.get('png') or r['skip_png']).with_suffix('.json')
  if diag.exists():place(diag,Path(png).with_suffix('.json').relative_to(p))
  rows.append(new);selection.append(dict(rank=new['rank'],input=one,trace_sig2=r['trace_sig2'],origin_batch=new['origin_batch'],original_rank=r['rank']))
  parent=parents[r['parent_source_id']];entry={f:None for f in fields};source=label(ident)+f"_T{r['component_index']:02d}"
  entry.update(source=source,source_product_id=ident,human_review=rating,origin_batch=new['origin_batch'],original_rank=r['rank'],original_trace_sig2=None,corrected_trace_sig2=r['trace_sig2'],selected_nod_exposure_s=r['selected_nod_exposure_s'],processing_status=r['status'],best_family=r['assessment'].get('best_family'),galaxy_fit_z=r.get('galaxy_fit_z'),morphology=r['assessment'].get('morphology'),human_notes=note,processing_reason=r['reason'],spectrum_1d=str(Path(one).relative_to(p)),spectrum_2d=str(Path(two).relative_to(p)),review_png=str(Path(png).relative_to(p)),extraction_png=str(Path(png).relative_to(p)),input_sha256=sha(one))
  # The parent pointing is not a measured position of the secondary.
  if rating=='good':
   frame=pd.read_csv(one,comment='#');median,n,total=median_band_fnu(frame.wave.to_numpy(float),frame.fnu.to_numpy(float));m=dict(source=source,input_csv=one,input_sha256=sha(one),human_notes=note,median_fnu_2p5_3p5_ujy=median*1e6,median_band_valid_bins=n,median_band_total_bins=total,line_status='not_measured',line_quality_notes='Secondary merge: line measurements pending',ew_status='not_measured')
   entry.update({k:v for k,v in m.items() if k in fields});metricrows.append(m)
  entries.append(entry);audit.append(dict(source_id=ident,parent_source_id=r['parent_source_id'],component_index=r['component_index'],previous_human_review=prior['status'],human_review=rating,requires_revision_review=bool(r.get('requires_revision_review')),eligible=r['eligible'],flux_convention='observed joint spatial-profile flux; no slit-loss correction',holds=next((e['holds'] for e in plan['held'] if e['source_id']==ident),[])))
 assert rows[:len(original)]==original
 assert len({Path(r['input']).stem for r in rows})==len(rows)
 doc['dataset']=hashlib.sha256(json.dumps([Path(r['input']).stem for r in sorted(selection,key=lambda r:r['rank'])]).encode()).hexdigest()
 for name,value in [('run_summary.json',rows),('selected_inputs.json',selection),('human_review_decisions.json',doc)]:dump(p/name,value)
 result=pd.DataFrame(entries,columns=fields);result.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False)
 for status in ['good','bad','skipped','unreviewed','mask requested']:result[result.human_review==status].to_csv(p/'reports'/f'{status.replace(" ","_")}_sources.csv',index=False)
 pd.concat([metrics,pd.DataFrame(metricrows)],ignore_index=True).to_csv(p/'reports/good_source_spectral_metrics.csv',index=False)
 pd.DataFrame(audit).to_csv(p/'reports/secondary_source_audit.csv',index=False)
 dump(backup/'copied_products.json',copies);dump(backup/'candidate_audit.json',audit)
 stats=json.loads((p/'reports/statistics.json').read_text());stats.update(total=len(rows),human_ratings=dict(collections.Counter(e['human_review'] for e in entries)),processing=dict(collections.Counter(r['status'] for r in rows)),by_origin={b:dict(collections.Counter(e['human_review'] for e in entries if e['origin_batch']==b)) for b in sorted({e['origin_batch'] for e in entries})},secondary_candidates=len(secondary),secondary_good_added=len(ready));dump(p/'reports/statistics.json',stats)
 write_html_review(p)
 summary=f"Merged {len(ready)} Good secondary spectra; retained all {len(secondary)} candidates. Counts: {stats['human_ratings']}."
 (backup/'MERGE.md').write_text(summary+'\n\nPrimary products and ratings unchanged. Secondary fluxes use joint spatial-profile extraction, with no slit-loss correction; parent pointing coordinates are not assigned to secondary positions. Secondary line fluxes/EWs are not yet measured. Prior Good ratings on revised extractions remain in the audit, pending review.\n')
 print(summary)
if __name__=='__main__':main()
