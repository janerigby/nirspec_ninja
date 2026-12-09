#!/usr/bin/env python3
"""Diagnostic sheets for the experimental two-trace scan; no sample edits."""
from pathlib import Path
import sys,json,warnings
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'));sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np,pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.double_traces import linear_fit,bin_spectrum


def diagnostic(row):
 slit,_=extraction_slit(row['s2d']);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
 with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0)
 good &= np.isfinite(wave)[None,:]&(wave>=.65)[None,:]&(wave<=5.3)[None,:]
 geom=row.get('double_geometry');geom=json.loads(geom) if isinstance(geom,str) else None
 if geom is not None:
  valid=np.isfinite(wave);fit=linear_fit(slit.brightness[:,valid],slit.error[:,valid],good[:,valid],wave[valid],geom)
  rr=np.arange(len(excluded));background=fit['coef'][:,0][None,:]+((rr-rr.mean())/max(1,len(rr)-1))[:,None]*fit['coef'][:,1][None,:]
  signal=np.full(slit.brightness.shape,np.nan);signal[:,valid]=slit.brightness[:,valid]-background
 else:
  with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);signal=slit.brightness-np.nanmedian(np.where(good,slit.brightness,np.nan),axis=0)[None,:]
 signal=np.where(good,signal,np.nan)
 with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);profile=np.nanmedian(signal,axis=1)
 image=np.arcsinh(np.where(good,signal/slit.error,np.nan)/2.)
 return image,profile,geom,excluded,wave


def draw(ax,pax,row,values):
 image,profile,geom,excluded,wave=values;ax.imshow(image,origin='lower',aspect='auto',cmap='gray_r',vmin=-1.,vmax=2.3,interpolation='nearest')
 ax.set_ylim(-.5,len(profile)-.5);ax.tick_params(labelsize=7)
 ax.set_ylabel('S2D row',fontsize=8);ax.set_xlabel('Spectral column',fontsize=8)
 pax.plot(profile,np.arange(len(profile)),c='black',lw=.8);pax.axvline(0,c='.7',lw=.6);pax.set_ylim(ax.get_ylim());pax.tick_params(labelsize=6);pax.set_xlabel('Median sky-subtracted',fontsize=7)
 if geom:
  for i,color in [(0,'#c47616'),(2,'#286caa')]:
   ax.axhline(geom[i],c=color,ls='--',lw=.7);pax.axhline(geom[i],c=color,ls='--',lw=.7)
 n=row['catalog_rank'];score=row.get('scaled_delta_bic');score=f'{score:.0f}' if isinstance(score,float) and np.isfinite(score) else 'NA'
 ax.set_title(f"#{n} {row['source'][:10]} {row['source'].split('_')[1]}\nΔBICscaled={score}; candidate={row.get('candidate')}",fontsize=8,loc='left')


def main():
 o=Path(sys.argv[1]);t=pd.read_csv(o/'scan.csv');(o/'diagnostics').mkdir(exist_ok=True);(o/'contact_sheets').mkdir(exist_ok=True)
 # Candidate-first pages include all 145 sources, including negative/noncandidate fits.
 t['_order']=np.where(t.candidate.eq(True),0,1);t=t.sort_values(['_order','scaled_delta_bic'],ascending=[True,False]);records=t.to_dict('records');cache=[]
 for i,row in enumerate(records):
  vals=diagnostic(row);cache.append(vals)
  fig=Figure(figsize=(11,3.7),layout='constrained');FigureCanvasAgg(fig);gs=fig.add_gridspec(1,2,width_ratios=[4,1]);draw(fig.add_subplot(gs[0]),fig.add_subplot(gs[1]),row,vals);fig.savefig(o/'diagnostics'/(row['source']+'.png'),dpi=130)
 for page,start in enumerate(range(0,len(records),8),1):
  fig=Figure(figsize=(16,16),layout='constrained');FigureCanvasAgg(fig);outer=fig.add_gridspec(4,2)
  for j in range(8):
   i=start+j
   if i>=len(records):break
   sub=outer[j//2,j%2].subgridspec(1,2,width_ratios=[4,1]);draw(fig.add_subplot(sub[0]),fig.add_subplot(sub[1]),records[i],cache[i])
  fig.suptitle(f'Double-trace search · page {page} · positive candidates first; then all remaining sources',fontsize=13)
  fig.savefig(o/'contact_sheets'/f'page_{page:02d}.png',dpi=130)
 (o/'visual_review_order.json').write_text(json.dumps([dict(catalog_rank=r['catalog_rank'],source=r['source'],page=i//8+1,panel=i%8+1) for i,r in enumerate(records)],indent=2)+'\n')
 print('Wrote',len(records),'diagnostics and',page,'contact sheets',flush=True)

if __name__=='__main__':main()
