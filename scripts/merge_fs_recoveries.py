#!/usr/bin/env python3
"""Merge human-approved recovered discrete spectra into an existing FS catalog.

Preserves previous catalog state and exact spectral bytes. New Good decisions
are matched by full source identity; original candidate ranks remain unchanged.
"""
from pathlib import Path
import argparse,collections,copy,hashlib,json,shutil,sys
from datetime import datetime,timezone
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import pandas as pd
from nirspec_ninja.fixed_slit.redshift import read_metadata
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review


def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('catalog',type=Path);parser.add_argument('--metrics',type=Path,required=True);args=parser.parse_args();p=args.catalog.resolve()
 backup=p/'provenance'/'recovery_merges'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');backup.mkdir(parents=True)
 for f in list(p.glob('*.json'))+list(p.glob('*.md'))+list((p/'reports').glob('*.csv'))+list((p/'reports').glob('*.md'))+list((p/'reports').glob('*.json')):
  dest=backup/f.relative_to(p);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
 rows=json.loads((p/'run_summary.json').read_text());byid={Path(r['input']).stem:r for r in rows};doc=json.loads((p/'human_review_decisions.json').read_text());catalog=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv').to_dict('records');metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');extra=pd.read_csv(args.metrics/'good_source_spectral_metrics.csv').set_index('source').to_dict('index');added=[];relocations=[]
 def place(source,relative,relocate=False):
  source=Path(source);target=p/relative;target.parent.mkdir(parents=True,exist_ok=True);digest=sha(source)
  if target.exists():assert sha(target)==digest,(source,target)
  else:shutil.copy2(source,target)
  assert sha(target)==digest
  if relocate:
   resolved=source.resolve()
   if resolved!=target:
    tmp=resolved.with_name(resolved.name+'.recovery-merge-link');assert not tmp.exists() and not tmp.is_symlink();tmp.symlink_to(target);tmp.replace(resolved)
    relocations.append(dict(original=str(resolved),target=str(target),sha256=digest))
  return target
 overrides=json.loads((p/'source_background_overrides.json').read_text())
 for folder in ['slit_edge_review_20261201','source_147_20261201','source_197_20261201']:
  root=p/'recovery_attempts'/folder;recovered=json.loads((root/'run_summary.json').read_text());dec=json.loads((root/'human_review_decisions.json').read_text())
  shutil.copy2(root/'human_review_decisions.json',backup/(folder+'_decisions.json'))
  for new in recovered:
   stem=Path(new['input']).stem;old=byid[stem];assert old['status']=='skipped' and doc['decisions'][stem]['status']=='skipped',stem;assert new['status']=='ok'
   decision=copy.deepcopy(dec['decisions'][stem])
   if folder!='slit_edge_review_20261201':decision['status']='good';decision['notes']='Human explicitly reviewed as Good.';dec['decisions'][stem]=decision
   assert decision['status']=='good'
   # Preserve the human redshift caution and exact current geometry separately.
   note=decision.get('notes','');current=new.get('recovery_notes','')
   if current and current not in note:note=(note+'; '+current).strip('; ')
   decision['notes']=note;doc['decisions'][stem]=decision
   merged=copy.deepcopy(new)
   for k in ['rank','original_rank','origin_batch','input','original_selection_input']:
    if k in old:merged[k]=old[k]
   merged.pop('reason',None);merged.pop('skip_png',None);merged['recovered_from_skipped']=True;merged['recovery_parent']=str(root)
   s2d=place(new['cal_preparation']['s2d'],Path('2D_spectra/good')/Path(new['cal_preparation']['s2d']).name,True);merged['cal_preparation']['s2d']=str(s2d)
   source=Path(new['extraction']);out1d=place(source,Path('1D_spectra/good')/source.name,True)
   for suffix in ['_background.json','_aperture.json','_morphology.json']:
    side=source.with_name(source.stem+suffix)
    if side.exists():place(side,Path('1D_spectra/good')/side.name,True)
   extract_png=place(source.with_suffix('.png'),Path('PNGs/good/extraction')/source.with_suffix('.png').name,True)
   original_png=Path(new['png']);outpng=place(original_png,Path('PNGs/good/review')/original_png.name,True);place(original_png.with_suffix('.csv'),outpng.with_suffix('.csv').relative_to(p))
   diag=json.loads(original_png.with_suffix('.json').read_text());place(original_png.with_suffix('.json'),backup.relative_to(p)/'original_recovery_diagnostics'/original_png.with_suffix('.json').name)
   assert sha(out1d)==diag['input_sha256']
   diag.update(input=str(out1d),s2d=str(s2d),cal_preparation=merged['cal_preparation']);outpng.with_suffix('.json').write_text(json.dumps(diag,indent=2,allow_nan=False)+'\n')
   merged.update(extraction=str(out1d),extraction_png=str(extract_png),png=str(outpng));rows[rows.index(old)]=merged;byid[stem]=merged
   entry=next(x for x in catalog if x['source_product_id']==stem);label=entry['source'];m=extra[label];m.update(source=label,input_csv=str(out1d),human_notes=note)
   line_png=args.metrics/'line_checks'/(label+'.png')
   if line_png.exists():m['line_diagnostic_png']=str(place(line_png,Path('PNGs/good/line_checks')/line_png.name,True))
   entry.update(human_review='good',corrected_trace_sig2=float(diag['metadata']['trace_sig2']),selected_nod_exposure_s=float(diag['xposure']),processing_status='ok',best_family=merged['assessment']['best_family'],galaxy_fit_z=merged['galaxy_fit_z'],morphology=merged['assessment']['morphology'],human_notes=note,processing_reason='',spectrum_2d=str(s2d.relative_to(p)),spectrum_1d=str(out1d.relative_to(p)),review_png=str(outpng.relative_to(p)),extraction_png=str(extract_png.relative_to(p)),background_png='')
   for k,v in m.items():
    if k not in ['source','input_csv','line_diagnostic_png','human_notes']:entry[k]=v
   metrics=pd.concat([metrics,pd.DataFrame([m])],ignore_index=True)
   override=dict(allow_partial_aperture=True,background_row_indices=new['background_guard']['background_rows'],reason=current or note);overrides[stem]=override
   added.append(dict(source=stem,merged_rank=merged['rank'],original_rank=merged['original_rank'],origin_batch=merged['origin_batch'],previous_reason=old.get('reason'),background_rows=new['background_guard']['background_rows'],extraction_sha256=diag['input_sha256']))
  if folder!='slit_edge_review_20261201':(root/'human_review_decisions.json').write_text(json.dumps(dec,indent=2)+'\n');write_html_review(root)
 assert len(added)==11 and collections.Counter(x['status'] for x in doc['decisions'].values())=={'good':145,'bad':30,'skipped':37}
 assert len(metrics)==145 and metrics.source.is_unique
 table=pd.DataFrame(catalog);table['_order']=table.human_review.map({'good':0,'bad':1,'skipped':2});table=table.sort_values(['_order','galaxy_fit_z','source'],na_position='last').drop(columns='_order')
 table.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False)
 for status in ['good','bad','skipped']:table[table.human_review==status].to_csv(p/'reports'/f'{status}_sources.csv',index=False)
 metrics.to_csv(p/'reports/good_source_spectral_metrics.csv',index=False)
 for filename,value in [('run_summary.json',rows),('human_review_decisions.json',doc),('source_background_overrides.json',overrides)]:
  (p/filename).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
 # Retain the measured records, prior catalog and move audit for reproducibility.
 shutil.copytree(args.metrics,backup/'recovery_metrics',ignore=shutil.ignore_patterns('line_checks'))
 (backup/'merged_sources.json').write_text(json.dumps(added,indent=2)+'\n');(backup/'relocations.json').write_text(json.dumps(relocations,indent=2)+'\n');shutil.copy2(__file__,backup/Path(__file__).name)
 stats=dict(total=212,human_ratings={'good':145,'bad':30,'skipped':37},processing=dict(collections.Counter(r['status'] for r in rows)),by_origin={b:dict(collections.Counter(doc['decisions'][Path(r['input']).stem]['status'] for r in rows if r['origin_batch']==b)) for b in ['main','pilot']},recovered_and_approved=11,unknown_selected_nod_exposure=28)
 (p/'reports/statistics.json').write_text(json.dumps(stats,indent=2)+'\n');write_html_review(p);print(json.dumps(stats,indent=2),flush=True)

if __name__=='__main__':main()
