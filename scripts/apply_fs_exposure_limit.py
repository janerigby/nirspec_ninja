#!/usr/bin/env python3
"""Apply a 500 s selected-nod exposure cut, preserving removed records in an audit."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,shutil,collections
import pandas as pd
from manage_fs_secondary_review import ROOT
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

def dump(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def main():
 p=ROOT;o=p/'excluded_exposure';o.mkdir(exist_ok=False);backup=p/'provenance/exposure_cuts'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');backup.mkdir(parents=True)
 for f in [*p.glob('*.json'),*p.glob('*.md'),p/'REVIEW.html',*list((p/'reports').glob('*')),*list((p/'excluded_significance').glob('*'))]:
  if f.is_file():q=backup/f.relative_to(p);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,q)
 tables=[pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv'),pd.read_csv(p/'excluded_significance/sources.csv')];removed=[];ids=set()
 for t in tables:
  x=t[t.selected_nod_exposure_s<500];removed.append(x);ids.update(x.source_product_id)
 allremoved=pd.concat(removed,ignore_index=True);assert len(allremoved)==19;allremoved.to_csv(o/'sources.csv',index=False)
 key=lambda r:Path(r['input']).stem
 removedrows=[];removedsel=[];removeddec={}
 for root in [p,p/'excluded_significance']:
  rows=json.loads((root/'run_summary.json').read_text());sel=json.loads((root/'selected_inputs.json').read_text());doc=json.loads((root/'human_review_decisions.json').read_text());removedrows.extend(r for r in rows if key(r) in ids);removedsel.extend(r for r in sel if key(r) in ids);removeddec.update({k:v for k,v in doc['decisions'].items() if k in ids});rows=[r for r in rows if key(r) not in ids];sel=[r for r in sel if key(r) not in ids];doc['decisions']={k:v for k,v in doc['decisions'].items() if k not in ids};doc['dataset']=hashlib.sha256(json.dumps([key(r) for r in sorted(sel,key=lambda r:r['rank'])]).encode()).hexdigest()
  dump(root/'run_summary.json',rows);dump(root/'selected_inputs.json',sel);dump(root/'human_review_decisions.json',doc)
 dump(o/'run_summary.json',removedrows);dump(o/'selected_inputs.json',removedsel);dump(o/'human_review_decisions.json',dict(schema_version=1,decisions=removeddec));dump(o/'policy.json',dict(minimum_selected_nod_exposure_s=500,comparison='>=',units='s',keyword='SCI.XPOSURE',removed=len(ids),missing_exposure_policy='Unknown values remain audit-only, never Good; not inferred to be below threshold'))
 main=tables[0][~tables[0].source_product_id.isin(ids)];ex=tables[1][~tables[1].source_product_id.isin(ids)];main.to_csv(p/'reports/FS_prism_sources_v1.0.csv',index=False);ex.to_csv(p/'excluded_significance/sources.csv',index=False)
 for status in ['good','bad','skipped','unreviewed','mask requested']:main[main.human_review==status].to_csv(p/'reports'/f'{status.replace(" ","_")}_sources.csv',index=False)
 for f in [p/'excluded_significance/reason_codes.csv',p/'reports/secondary_source_audit.csv']:
  t=pd.read_csv(f);col='source_product_id' if 'source_product_id' in t else 'source_id';t[~t[col].isin(ids)].to_csv(f,index=False)
 metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv');metrics[~metrics.source.isin(allremoved.source)].to_csv(p/'reports/good_source_spectral_metrics.csv',index=False)
 text=(p/'Skipped.md').read_text();lines=[l for l in text.splitlines() if not any(l.startswith('| '+str(source)+' |') for source in allremoved.source)];text='\n'.join(lines)+'\n';text=text.replace('**48 source observations excluded from FS_prism_sources_v1.0:** 23 code A, two code F, and 23 code J.','**47 source observations excluded from FS_prism_sources_v1.0:** 22 code A, two code F, and 23 code J.');text=text.replace('These entries are outside the main sample and its review queue.','These entries are outside the main sample and its review queue. Known selected-nod exposures below 500 s are omitted from this report and retained separately in excluded_exposure/.');(p/'Skipped.md').write_text(text)
 policy=json.loads((p/'sample_policy.json').read_text());policy['minimum_selected_nod_exposure_s']=500;policy['significance_exclusions']['count']=47;policy['exposure_exclusions']=dict(count=19,records='excluded_exposure/sources.csv');dump(p/'sample_policy.json',policy)
 stats=json.loads((p/'reports/statistics.json').read_text());rows=json.loads((p/'run_summary.json').read_text());stats.update(total=len(main),human_ratings=main.human_review.value_counts().to_dict(),processing=dict(collections.Counter(r['status'] for r in rows)),by_origin={b:t.human_review.value_counts().to_dict() for b,t in main.groupby('origin_batch')},excluded_significance=len(ex),excluded_exposure=19,minimum_selected_nod_exposure_s=500);dump(p/'reports/statistics.json',stats);write_html_review(p)
 (o/'README.md').write_text('# Exposure exclusions\n\n19 observations have selected in-nod SCI.XPOSURE <500 s: 18 removed from the main catalog and one from the significance-exclusion list. The cut is inclusive at 500 s and uses unrounded exposure values. These are no longer in ASSESSMENT.md or Skipped.md. Products and previous ratings are preserved. Unknown exposure remains an unavailable audit entry; it does not qualify for Good.\n')
 dump(backup/'removed_ids.json',sorted(ids));print(stats['human_ratings'])
if __name__=='__main__':main()
