#!/usr/bin/env python3
"""Build/import redshift confidence reviews independently of spectrum quality."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from pathlib import Path
import argparse,json,hashlib,shutil,os,re,collections
from datetime import datetime,timezone
import pandas as pd
from manage_fs_secondary_review import ROOT as P
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path

def dump(f,d):f.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
def explicit_doubt(note):
 low=note.lower()
 return bool(re.search(r"(?:don'?t|dont) (?:know that i )?(?:believe|see).*\b(?:z|redshift)\b|redshift is just plain wrong|redshift doubtful",low))
def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--import-decisions',type=Path);args=parser.parse_args();p=P;o=p/'redshift_review';o.mkdir(exist_ok=True)
 rows=json.loads((metadata_path(p,'run_summary.json')).read_text());doc=json.loads((metadata_path(p,'human_review_decisions.json')).read_text());t=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv');byid={Path(r['input']).stem:r for r in rows};ids=[e['source_product_id'] for e in t.to_dict('records') if byid[e['source_product_id']]['status']=='ok'];dataset=hashlib.sha256(json.dumps(sorted(ids)).encode()).hexdigest();path=metadata_path(p,'redshift_review_decisions.json')
 if path.exists():review=json.loads(path.read_text());assert review['dataset']==dataset
 else:
  b=p/'provenance/redshift_review_initialization_20261202';b.mkdir(exist_ok=False)
  for f in [metadata_path(p,'human_review_decisions.json'),p/'reports/FS_prism_sources_v1.0.csv',p/'reports/good_source_spectral_metrics.csv']:shutil.copy2(f,b/f.name)
  decisions={};cleaned={}
  for e in t.to_dict('records'):
   ident=e['source_product_id'];note=doc['decisions'][ident]['notes'];doubt=explicit_doubt(note)
   if ident in ids:decisions[ident]=dict(believable_redshift=False if doubt else None,notes=note if doubt else '',basis='Explicit redshift doubt in prior human comment' if doubt else 'Not reviewed')
   if doubt:
    fragments=[]
    for part in note.split(';'):
     if not explicit_doubt(part):fragments.append(part.strip());continue
     # Keep any independent description preceding the redshift judgment.
     part=re.split(r"(?:don'?t|dont|redshift is|redshift doubtful|but I don't)",part,flags=re.I)[0].strip(' ,.;')
     part=re.sub(r'\b(?:I|but|and)$','',part,flags=re.I).strip(' ,.;')
     if part:fragments.append(part)
    cleaned[ident]='; '.join(v for v in fragments if v)
  review=dict(schema_version=1,review_kind='redshift_confidence',dataset=dataset,decisions=decisions)
  for ident,note in cleaned.items():doc['decisions'][ident]['notes']=note;t.loc[t.source_product_id==ident,'human_notes']=note
  dump(metadata_path(p,'human_review_decisions.json'),doc);t.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False)
  for status in ['good','bad','skipped','unreviewed','mask requested']:t[t.human_review==status].to_csv(p/'reports'/f'{status.replace(" ","_")}_sources.csv',index=False)
  metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');labels=dict(zip(t.source_product_id,t.source))
  for ident,note in cleaned.items():metrics.loc[metrics.source==labels[ident],'human_notes']=note
  metrics.to_csv(p/'reports/good_source_spectral_metrics.csv',index=False);write_html_review(p)
 if args.import_decisions:
  incoming=json.loads(args.import_decisions.read_text());assert incoming.get('schema_version')==1 and incoming.get('review_kind')=='redshift_confidence' and incoming.get('dataset')==dataset,'Wrong review dataset or kind'
  for ident,d in incoming['decisions'].items():
   assert ident in ids and (d.get('believable_redshift') is None or type(d.get('believable_redshift')) is bool or d.get('believable_redshift')=='N/A') and isinstance(d.get('notes'),str),'Invalid decision'
  quality=incoming.get('spectrum_decisions',{})
  assert isinstance(quality,dict),'Invalid spectrum decisions'
  for ident,d in quality.items():
   assert ident in ids and d.get('status') in ('good','bad','skipped','unreviewed') and isinstance(d.get('notes'),str),'Invalid spectrum decision'
  if quality:
   b=p/'provenance/combined_review_imports'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');b.mkdir(parents=True)
   for f in [metadata_path(p,'human_review_decisions.json'),path,*list((p/'reports').glob('*.csv')),metadata_path(p,'statistics.json')]:
    q=b/f.relative_to(p);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,q)
   for ident,d in quality.items():
    doc['decisions'][ident].update(status=d['status'],notes=d['notes'])
    t.loc[t.source_product_id==ident,'human_review']=d['status'];t.loc[t.source_product_id==ident,'human_notes']=d['notes']
   dump(metadata_path(p,'human_review_decisions.json'),doc);t.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False)
   for status in ['good','bad','skipped','unreviewed','mask requested']:t[t.human_review==status].to_csv(p/'reports'/f'{status.replace(" ","_")}_sources.csv',index=False)
   metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');metrics=metrics[metrics.source.isin(t[t.human_review=='good'].source)].copy()
   from nirspec_ninja.fixed_slit.experimental.spectral_metrics import median_band_fnu
   for e in t[t.human_review=='good'].to_dict('records'):
    if e['source'] not in set(metrics.source):
     r=byid[e['source_product_id']];frame=pd.read_csv(r['extraction'],comment='#');median,n,total=median_band_fnu(frame.wave.to_numpy(float),frame.fnu.to_numpy(float));metrics=pd.concat([metrics,pd.DataFrame([dict(source=e['source'],input_csv=r['extraction'],input_sha256=hashlib.sha256(Path(r['extraction']).read_bytes()).hexdigest(),median_fnu_2p5_3p5_ujy=median*1e6,median_band_valid_bins=n,median_band_total_bins=total,line_status='not_measured',ew_status='not_measured')])],ignore_index=True)
    metrics.loc[metrics.source==e['source'],'human_notes']=doc['decisions'][e['source_product_id']]['notes']
   metrics.to_csv(p/'reports/good_source_spectral_metrics.csv',index=False)
   stats=json.loads((metadata_path(p,'statistics.json')).read_text());stats.update(human_ratings=t.human_review.value_counts().to_dict(),by_origin={k:v.human_review.value_counts().to_dict() for k,v in t.groupby('origin_batch')});dump(metadata_path(p,'statistics.json'),stats);write_html_review(p)
  history=o/'imports';history.mkdir(exist_ok=True);shutil.copy2(args.import_decisions,history/(hashlib.sha256(args.import_decisions.read_bytes()).hexdigest()+'.json'));review['decisions'].update(incoming['decisions'])
 for e in t.to_dict('records'):
  if e['source_product_id'] in ids and e['best_family'] in ('Star','Cool dwarf'):
   decision=review['decisions'][e['source_product_id']];decision.update(believable_redshift='N/A',basis='Not applicable to a stellar spectrum')
 dump(path,review);sources=[]
 for e in t.to_dict('records'):
  ident=e['source_product_id']
  if ident not in ids:continue
  sources.append(dict(id=ident,label=e['source'],quality=e['human_review'],family=e['best_family'] if pd.notna(e['best_family']) else '',z=float(e['galaxy_fit_z']) if pd.notna(e['galaxy_fit_z']) else None,png=os.path.relpath(p/e['review_png'],o),spectrum_notes=doc['decisions'][ident]['notes']))
 sources.sort(key=lambda s:(s['quality']!='good',s['z'] if s['z'] is not None else 99,s['id']))
 payload=dict(dataset=dataset,sources=sources,decisions=review['decisions'],spectrum_decisions={ident:dict(status=doc['decisions'][ident]['status'],notes=doc['decisions'][ident]['notes']) for ident in ids});payload['revision']=hashlib.sha256(json.dumps({'redshift':review['decisions'],'quality':payload['spectrum_decisions']},sort_keys=True).encode()).hexdigest();template=Path(__file__).with_name('fs_redshift_review.html').read_text();(o/'review.html').write_text(template.replace('__DATA__',json.dumps(payload,allow_nan=False).replace('<','\\u003c')))
 (o/'README.md').write_text('# Redshift review\n\nOpen [review.html](review.html). Review spectrum quality and the plotted galaxy redshift together, with separate rating and notes controls. Both sets of decisions are exported together. Blank means unreviewed; True means believable; False means not believable. Star and Cool dwarf spectra are N/A and do not take a redshift rating. Only explicit previous redshift doubts were seeded False. Spectrum Good/Bad ratings do not establish redshift confidence. The default queue shows Good spectra with unreviewed redshifts; change the filters to revisit rated or Bad spectra. Browser autosave is scoped to the imported review revision, so an older browser copy cannot overwrite a refreshed baseline. Existing uncertain comments remain visible for review.\n\nExport fs_combined_review_decisions.json for a durable copy. To import: run scripts/experimental/source_analysis/manage_fs_redshift_review.py --import-decisions /absolute/export.json, then scripts/write_fs_catalog_report.py CATALOG. Browser edits cannot change the assessment until exported and imported. Original comments are archived in provenance/redshift_review_initialization_20261202/.\n')
 print(f'{len(sources)} fitted spectra; {sum(d["believable_redshift"] is False for d in review["decisions"].values())} False redshift judgments; remaining entries are True, blank, or N/A. {o/"review.html"}')
if __name__=='__main__':main()
