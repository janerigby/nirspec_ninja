#!/usr/bin/env python3
"""Retry the two queried edge-aperture failures without changing human ratings."""
import json,hashlib,shutil
from pathlib import Path
import recover_fs_edge_sources as m
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

def main():
 o=m.P/'recovery_attempts/queried_apertures_20261202';o.mkdir(parents=True,exist_ok=False);(o/'selection_inputs').mkdir();m.O=o
 selected=[r for r in json.loads((m.P/'run_summary.json').read_text()) if r['origin_batch']=='main' and r['original_rank'] in (16,31)];selection=[]
 for r in selected:
  shutil.copy2(r['input'],o/'selection_inputs'/Path(r['input']).name);selection.append(dict(rank=r['original_rank'],input=str(o/'selection_inputs'/Path(r['input']).name)))
 (o/'selected_inputs.json').write_text(json.dumps(selection,indent=2)+'\n');m.initialize();results=[]
 for r in selected:
  result=m.process((r,dict(note='User queried failure to extract: retry fixed partial aperture, retaining automatic sky rows')));results.append(result);(o/'run_summary.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
 d=dict(schema_version=1,dataset=hashlib.sha256(json.dumps([Path(r['input']).stem for r in sorted(selection,key=lambda r:r['rank'])]).encode()).hexdigest(),decisions={Path(r['input']).stem:dict(status='unreviewed' if r['status']=='ok' else 'skipped',notes='New trial only; prior main-catalog Bad rating is preserved pending explicit review.',masks=[]) for r in results});(o/'human_review_decisions.json').write_text(json.dumps(d,indent=2)+'\n');write_html_review(o)
 lines=['# Queried aperture failures','','The standard extraction failed on aperture support, despite significant traces and usable sky rows. These trials allow partial apertures and retain the automatic background selection. Flux measures the covered aperture; missing spatial light is not recovered. Prior human Bad ratings remain in the main catalog. New template fits/redshifts are provisional.','','[Review both](REVIEW.html)','','| Source | Result | Review |','|---|---|---|']
 for r in results:
  link=f"[Review]({Path(r['png']).relative_to(o)})" if r.get('png') else 'Unavailable';lines.append(f"| {Path(r['input']).stem} | {r['status']}: {r.get('reason','partial-aperture extraction available')} | {link} |")
 (o/'ASSESSMENT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
