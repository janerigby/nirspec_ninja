#!/usr/bin/env python3
"""Refresh secondary review or intake ratings; prepare a validated merge plan without editing the release."""
from pathlib import Path
import argparse,json,hashlib,os,html,shutil,math
DEFAULT=Path('/Users/jrrigby1/AI_experiments/FS_prism_secondary_review_20261202')
ROOT=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0')
STATUSES={'unreviewed','mask requested','good','skipped','bad'}
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dataset_id(rows):return hashlib.sha256(json.dumps([Path(r['input']).stem for r in sorted(rows,key=lambda r:r['rank'])]).encode()).hexdigest()
def validate(doc,rows):
 if doc.get('schema_version')!=1 or doc.get('dataset')!=dataset_id(rows):raise ValueError('Review export does not match this additional-trace batch')
 if not isinstance(doc.get('decisions'),dict):raise ValueError('Missing decisions mapping')
 ids={r['source_id'] for r in rows}
 for key,d in doc['decisions'].items():
  if key not in ids or d.get('status') not in STATUSES or not isinstance(d.get('notes'),str) or not isinstance(d.get('masks'),list):raise ValueError(f'Invalid review decision: {key}')
  for m in d['masks']:
   if not isinstance(m,dict) or not isinstance(m.get('lo'),(int,float)) or not isinstance(m.get('hi'),(int,float)) or not 0<m['lo']<m['hi']<=5.3 or not isinstance(m.get('reason'),str):raise ValueError(f'Invalid mask interval: {key}')
 return doc

def passes_cuts(sig,exposure):
 return bool(sig is not None and exposure is not None and math.isfinite(sig) and math.isfinite(exposure) and sig>8 and exposure>=500)

def merge_plan(rows,decisions):
 accepted=[];held=[]
 for r in rows:
  d=decisions.get(r['source_id'],{'status':'unreviewed','notes':'','masks':[]});reason=[]
  if not r['eligible'] or not passes_cuts(r['trace_sig2'],r['selected_nod_exposure_s']):reason.append('Does not meet significance/exposure cuts')
  if r['status']!='ok':reason.append('Spectral assessment unavailable')
  if d['status']!='good':reason.append('Requires human Good rating')
  if d['masks']:reason.append('Mask requests must be applied and reviewed before merging')
  if r.get('requires_revision_review'):reason.append('Extraction changed; review the revised spectrum before merging')
  entry={'source_id':r['source_id'],'parent_source_id':r['parent_source_id'],'component_index':r['component_index'],'trace_sig2':r['trace_sig2'],'selected_nod_exposure_s':r['selected_nod_exposure_s'],'extraction':r['extraction'],'review_png':r.get('png') or r.get('skip_png'),'notes':d['notes']}
  if reason:entry['holds']=reason;held.append(entry)
  else:accepted.append(entry)
 return {'mode':'staged_only_release_unchanged','destination_catalog':str(ROOT),'accepted_additions':accepted,'held':held,'parent_followup':[{'parent_source_id':p,'action':'Inspect jointly refitted primary before replacing released extraction; neighbor may contaminate its source aperture or background. Joint covariance is staged.'} for p in sorted({r['parent_source_id'] for r in rows if r['source_id'] in {e['source_id'] for e in accepted}})],'flux_convention':'New spectra use observed fitted spatial-profile flux; keep extraction-method metadata explicit when merging. Released primaries use their existing aperture convention.'}

def refresh(out,incoming=None):
 rows=json.loads((out/'run_summary.json').read_text());dataset=dataset_id(rows);path=out/'human_review_decisions.json'
 saved=validate(json.loads(path.read_text()),rows) if path.exists() else {'schema_version':1,'dataset':dataset,'decisions':{r['source_id']:{'status':'unreviewed' if r['status']=='ok' else 'skipped','notes':'','masks':[]} for r in rows}}
 if incoming:
  raw=Path(incoming).read_bytes();doc=validate(json.loads(raw),rows);history=out/'provenance/review_imports';history.mkdir(exist_ok=True);(history/(hashlib.sha256(raw).hexdigest()+'.json')).write_bytes(raw);saved['decisions'].update(doc['decisions'])
  for r in rows:
   if r['source_id'] in doc['decisions']:r.pop('requires_revision_review',None)
  (out/'run_summary.json').write_text(json.dumps(rows,indent=2)+'\n')
 path.write_text(json.dumps(saved,indent=2)+'\n');decisions=saved['decisions'];sources=[]
 for r in rows:
  sig=f"{r['trace_sig2']:.2f}" if r['trace_sig2'] is not None else 'unavailable';texp=f"{r['selected_nod_exposure_s']/1000:.1f} ks" if r['selected_nod_exposure_s'] is not None else 'unavailable';z=r.get('galaxy_fit_z');family=r['assessment'].get('best_family');detail=f"Trace {r['component_index']} · row {r['center_row']:.2f} · trace_sig2 {sig} · {texp} · "+('passes cuts' if r['eligible'] else r['reason'])
  if r.get('requires_revision_review'):detail+=' · REVISED EXTRACTION: needs another look before merge'
  if z is not None:detail+=f' · {family or "Uncertain family"}; provisional galaxy z={z:.3f}'
  sources.append({'id':r['source_id'],'rank':r['rank'],'status':r['status'],'reason':r['reason'],'redshift':z,'family':family,'detail':detail,'png':os.path.relpath(r.get('png') or r['skip_png'],out),'extraction':f"2D_spectra/{r['source_id']}_s2d.fits",'csv':os.path.relpath(r['extraction'],out),'parent':os.path.relpath(ROOT/'PNGs/good/review'/(r['parent_source_id']+'_review.png'),out),'applied_masks':[]})
 payload={'dataset':dataset,'sources':sources,'decisions':decisions,'sample_policy':json.loads((out/'sample_policy.json').read_text())};template=(Path(__file__).resolve().parents[1]/'src/nirspec_ninja/fixed_slit/experimental/review_page.html').read_text();template=template.replace('Fixed-slit source review','Additional fixed-slit traces — review').replace("a.download='fs_review_decisions.json'","a.download='fs_secondary_review_decisions.json'")
 template=template.replace("$('metadata').textContent=s.status==='ok'?(s.family+' · z_gal = '+s.redshift.toFixed(3)):'Skipped / failed: '+s.reason;", "$('metadata').textContent=s.detail;")
 template=template.replace("[['Open full review',s.png],['Extraction',s.extraction]]", "[['Open full review',s.png],['1D spectrum',s.csv],['Isolated 2D FITS',s.extraction],['Parent review',s.parent]]")
 template=template.replace("$('source').textContent=s.rank+'. '+s.id;", "$('source').textContent=s.id;")
 template=template.replace('Selected-nod XPOSURE ≥ ', 'Corrected trace_sig2 >8; selected-nod XPOSURE ≥ ')
 template=template.replace('Offline review · mask requests can be exported for refitting.','Offline review · export JSON after rating. Skipped entries fail the cuts; their diagnostic plots remain available.');template=template.replace('__REVIEW_DATA__',json.dumps(payload,allow_nan=False).replace('<','\\u003c'));(out/'REVIEW.html').write_text(template)
 priority={'unreviewed':0,'mask requested':1,'good':2,'skipped':3,'bad':4};ordered=sorted(rows,key=lambda r:(priority[decisions.get(r['source_id'],{}).get('status','unreviewed')],r['rank']));eligible=sum(r['eligible'] for r in rows)
 lines=['# Additional discrete FS traces','','Joint extractions of additional spatial components. '+f'**{eligible}/{len(rows)} pass corrected trace_sig2 >8 and selected-nod exposure ≥500 s.** Human approval is required before merging.','', '[Review and export ratings](REVIEW.html) · [Merge plan](merge_plan.json) · [Reproduction context](CONTEXT.md)','','The original parent screening threshold was trace_sig2 ≥8; a secondary has no separate original-screening statistic. The corrected statistic is remeasured on neighbor-subtracted data with conservative neighbor-model uncertainty. It is not the earlier conditional joint-fit mean S/N.','','| Source / trace | Human review | trace_sig2 | Exposure (ks) | Galaxy z¹ | Eligibility |','|---|---|---:|---:|---:|---|']
 for r in ordered:
  ident=r['source_id'];label=r['parent_source_id'].split('_s000')[0].replace('VID','V').upper()+f" · T{r['component_index']}";png=os.path.relpath(r.get('png') or r['skip_png'],out);sig=f"{r['trace_sig2']:.2f}" if r['trace_sig2'] is not None else '—';exp=f"{r['selected_nod_exposure_s']/1000:.1f}" if r['selected_nod_exposure_s'] is not None else '—';z=f"{r['galaxy_fit_z']:.3f}" if r['galaxy_fit_z'] is not None else '—';status=decisions.get(ident,{}).get('status','unreviewed').title();elig='Pass' if r['eligible'] else 'A' if r['trace_sig2'] is not None else 'B';lines.append(f'| [{label}]({png}) | {status} | {sig} | {exp} | {z} | {elig} |')
 lines+=['','¹Provisional galaxy-fit suggestion, even if another family fits better. Unavailable for below-cut traces.','','| Code | Not eligible because |','|---|---|','| A | Corrected trace_sig2 ≤8 |','| B | Corrected trace_sig2 unavailable |','',f'All {len(rows)} candidates have known selected-nod exposure ≥500 s. Extra components in extended sources can represent morphology rather than a separate galaxy. Review the full slit and residuals before rating Good. Two observations of V01863009001_S200A2 are repeats; this is a source-observation list, not a unique-galaxy count.','','Fluxes are observed spatial-profile fluxes without slit-loss correction. Their convention differs from the existing sample’s aperture extraction. Full linear component covariance is saved; morphology uncertainty and resampling covariance are not included.']
 (out/'ASSESSMENT.md').write_text('\n'.join(lines)+'\n');plan=merge_plan(rows,decisions);(out/'merge_plan.json').write_text(json.dumps(plan,indent=2)+'\n')
 # Ready-to-merge machine table explicitly distinguishes eligibility and human rating.
 import csv
 with (out/'staging_catalog.csv').open('w',newline='') as f:
  fields=['source_id','parent_source_id','component_index','parent_catalog_rank','center_row','intrinsic_fwhm_arcsec','trace_sig2','selected_nod_exposure_s','eligible','human_review','ready_to_merge','galaxy_fit_z','extraction','review_png'];writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();ready={e['source_id'] for e in plan['accepted_additions']}
  for r in rows:writer.writerow({**{k:r.get(k) for k in fields if k not in ['human_review','ready_to_merge','review_png']},'human_review':decisions.get(r['source_id'],{}).get('status','unreviewed'),'ready_to_merge':r['source_id'] in ready,'review_png':r.get('png') or r['skip_png']})
 protected=json.loads((out/'provenance/protected_release_sha256.json').read_text());assert all(digest(p)==v for p,v in protected.items());checks={str(p.relative_to(out)):digest(p) for p in out.rglob('*') if p.is_file() and p.name!='checksums.json'};(out/'provenance/checksums.json').write_text(json.dumps(checks,indent=2)+'\n');print(f'{len(rows)} extracted; {eligible} pass cuts; {len(plan["accepted_additions"])} human-Good and merge-ready')

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=DEFAULT);p.add_argument('--decisions',type=Path);a=p.parse_args();refresh(a.output.resolve(),a.decisions)
if __name__=='__main__':main()
