#!/usr/bin/env python3
"""Retry four human-selected skipped spectra with explicit edge sky rows."""
import json,hashlib,shutil
from pathlib import Path
import numpy as np
from astropy.io import fits
import recover_fs_edge_sources as recovery
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

def main():
 p=recovery.P;o=p/'recovery_attempts/sky_rows_20261202';o.mkdir(parents=True,exist_ok=False);(o/'selection_inputs').mkdir();recovery.O=o
 requests={'2024-10-21_VID04530003001_s1600a1':(2,0),'2024-11-25_VID06642007001_s1600a1':(2,0),'2024-07-31_VID02561006001_s400a1':(2,1),'2023-08-19_VID01215013001_s200a1':(2,2)}
 rows=json.loads((p/'run_summary.json').read_text());selected=[];recipes={}
 for prefix,(top,bottom) in requests.items():
  r=next(r for r in rows if Path(r['input']).name.startswith(prefix));selected.append(r);shutil.copy2(r['input'],o/'selection_inputs'/Path(r['input']).name)
  with fits.open(r['cal_preparation']['s2d']) as h:
   data=np.array(h['SCI'].data,float);err=np.array(h['ERR'].data,float);wave=np.array(h['WAVELENGTH'].data,float);dq=np.array(h['DQ'].data) if 'DQ' in h else None
   if 'WHT' in h:data[np.asarray(h['WHT'].data)<=0]=np.nan
  valid,excluded=spatial_pixel_mask(SlitPixels('',data,wave,err,dq),5);available=np.flatnonzero(~excluded&valid.any(axis=1));sky=sorted(set(available[-top:].tolist()+(available[:bottom].tolist() if bottom else [])))
  recipes[r['original_rank']]=dict(rows=sky,note=f'Human requested top {top} and bottom {bottom} usable sky rows (plot origin lower); partial aperture permitted')
  print(prefix,'sky rows',sky,flush=True)
 selection=[dict(rank=r['original_rank'],input=str(o/'selection_inputs'/Path(r['input']).name)) for r in selected];(o/'selected_inputs.json').write_text(json.dumps(selection,indent=2)+'\n');recovery.initialize();results=[]
 for r in selected:
  result=recovery.process((r,recipes[r['original_rank']]));results.append(result);(o/'run_summary.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
 decisions={Path(r['input']).stem:dict(status='unreviewed' if r['status']=='ok' else 'skipped',notes=r['recovery_notes'],masks=[]) for r in results};doc=dict(schema_version=1,dataset=hashlib.sha256(json.dumps([Path(r['input']).stem for r in sorted(selection,key=lambda r:r['rank'])]).encode()).hexdigest(),decisions=decisions);(o/'human_review_decisions.json').write_text(json.dumps(doc,indent=2)+'\n');write_html_review(o)
 lines=['# Requested sky-row recovery trials','','Top/bottom refer to the highest/lowest usable rows after the existing five-row edge exclusion and validity mask. Sky rows replace the automatic wing guard; partial apertures are allowed, as in previous edge trials. Source wings can contaminate these narrow sky regions. Input S2Ds and main-catalog ratings are unchanged. Successful trials await human review.','','[Review](REVIEW.html)','','| Source | Result | Sky rows (zero based) | Review |','|---|---|---|---|']
 for r in results:
  stem=Path(r['input']).stem;png=r.get('png');link=f'[Review]({Path(png).relative_to(o)})' if png else 'Unavailable';lines.append(f"| {stem} | {r['status']}: {r.get('reason','extracted; awaiting review')} | {recipes[r['original_rank']]['rows']} | {link} |")
 (o/'ASSESSMENT.md').write_text('\n'.join(lines)+'\n');print(o,flush=True)
if __name__=='__main__':main()
