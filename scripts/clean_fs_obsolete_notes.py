#!/usr/bin/env python3
"""Remove completed review/extraction bookkeeping from current FS notes.

Keep original notes in provenance and retain scientific cautions. Background
recipes remain in extraction sidecars, overrides, and reports/background_rows.csv.
"""
from pathlib import Path
from datetime import datetime,timezone
import json,shutil
import pandas as pd
from manage_fs_secondary_review import ROOT as p
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

def clean(note):
 if not note:return note
 if note.startswith('Rating corrected from Bad to Skipped:'):return ''
 parts=[]
 for fragment in note.split(';'):
  v=fragment.strip();lower=v.lower()
  if not v:continue
  if lower.startswith(('human explicitly reviewed as good','human corrected source #','human confirmed png #','human accepted sky-row recovery','human reviewed revised extraction and explicitly rated good','human requested','human approved the green background region','human approved moving background','human explicitly reviewed','extract usable flux despite slit edge','extract despite slit edge','retain automatic green background rows','zero-based background rows','use top three usable rows','use six','move source-facing edge')):continue
  if lower.startswith('human identified source emission lines in background'):continue
  if lower=='human doubts galaxy redshift':v='Redshift doubtful'
  if v not in parts:parts.append(v)
 return '; '.join(parts)

def main():
 b=p/'provenance/note_cleanup'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');b.mkdir(parents=True)
 files=[p/'human_review_decisions.json',p/'ASSESSMENT.md',p/'REVIEW.html',*list((p/'reports').glob('*.csv'))]
 for f in files:
  q=b/f.relative_to(p);q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,q)
 doc=json.loads((p/'human_review_decisions.json').read_text());changes=[]
 for ident,d in doc['decisions'].items():
  old=d['notes'];new=clean(old)
  if new!=old:d['notes']=new;changes.append(dict(source_product_id=ident,previous=old,current=new))
 (p/'human_review_decisions.json').write_text(json.dumps(doc,indent=2)+'\n')
 for name in ['FS_prism_sources_v1.0.csv','good_sources.csv','bad_sources.csv','skipped_sources.csv','unreviewed_sources.csv','mask_requested_sources.csv','good_source_spectral_metrics.csv']:
  f=p/'reports'/name
  if not f.exists():continue
  t=pd.read_csv(f)
  if 'human_notes' in t:
   if 'source_product_id' in t:
    t['human_notes']=[doc['decisions'][ident]['notes'] for ident in t.source_product_id]
   else:t['human_notes']=t.human_notes.map(lambda v:clean(v) if isinstance(v,str) else v)
   t.to_csv(f,index=False)
 (b/'changed_notes.json').write_text(json.dumps(changes,indent=2)+'\n');write_html_review(p);print(f'Cleaned {len(changes)} obsolete notes; originals archived in {b}')
if __name__=='__main__':main()
