#!/usr/bin/env python3
"""Redraw the two January 12 secondary plots from saved fits; do not refit."""
import json,hashlib,shutil,warnings
from pathlib import Path
import numpy as np,pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.double_traces import linear_fit
from fs_secondary_line_labels import annotate_lines
from manage_fs_secondary_review import ROOT,DEFAULT
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=ROOT;s=DEFAULT if DEFAULT.exists() else p/'provenance/secondary_extraction';src='2024-01-12_VID01287001003_s200a2_s000000002_s2d_source_extract';b=p/'provenance/secondary_line_labels_20261203';b.mkdir(exist_ok=False)
 protected={str(f):sha(f) for f in [p/'redshift_review/review.html',p/'REVIEW.html',metadata_path(p,'human_review_decisions.json'),metadata_path(p,'redshift_review_decisions.json'),metadata_path(p,'run_summary.json'),Path('/Users/jrrigby1/AI_experiments/Temp/fs_combined_review_decisions (1).json')]}
 rows=json.loads((metadata_path(p,'run_summary.json')).read_text());audit=[]
 for number in (2,3):
  ident=src+f'_trace{number:02d}';r=next(r for r in rows if r.get('source_id')==ident);cache=json.loads((s/'fits'/(ident+'.json')).read_text());rec=cache['record'];models=pd.read_csv(s/'fits'/(ident+'_models.csv'));fits_serial=cache['fits'];protected[r['extraction']]=sha(r['extraction']);protected[str(s/'fits'/(ident+'.json'))]=sha(s/'fits'/(ident+'.json'));protected[str(s/'fits'/(ident+'_models.csv'))]=sha(s/'fits'/(ident+'_models.csv'))
  slit,_=extraction_slit(r['parent_s2d']);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
  with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0)
  selected=np.isfinite(wave)&(wave>=.65)&(wave<=5.3);wv=wave[selected];data=slit.brightness[:,selected];err=slit.error[:,selected];g=good[:,selected];geo=r['geometry'];ncomp=len(geo)//2;k=number-1;rr=np.arange(len(g));fit=linear_fit(data,err,g,wv,geo);sky=fit['coef'][:,0][None,:]+((rr-rr.mean())/max(1,len(rr)-1))[:,None]*fit['coef'][:,1][None,:];other=[i for i in range(ncomp) if i!=k];isolated=data-sum(fit['templates'][i]*fit['coef'][:,2+i][None,:] for i in other)
  fig=Figure(figsize=(13,13),layout='constrained');FigureCanvasAgg(fig);gs=fig.add_gridspec(4,2,height_ratios=[1.1,1.1,1.5,.8]);axes=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1]),fig.add_subplot(gs[2,:]),fig.add_subplot(gs[3,:])]
  for ax,img,title in [(axes[0],data-sky,'Observed slit; selected additional trace in green'),(axes[1],isolated-sky,'Other fitted sources removed'),(axes[2],data-fit['model'],'Full joint-fit residual')]:
   ax.imshow(np.arcsinh(np.where(g,img/err,np.nan)/2),origin='lower',aspect='auto',cmap='gray_r',vmin=-1,vmax=2.3,extent=(wv.min(),wv.max(),-.5,len(rr)-.5));ax.set(title=title,xlabel='Observed wavelength (µm)',ylabel='S2D row')
   for i in range(ncomp):ax.axhline(geo[2*i],color='#20854d' if i==k else '#b77518',lw=1 if i==k else .6,ls='--')
  ax=axes[3];u=models.usable.to_numpy(bool);ww=models.wave.to_numpy();ff=models.fnu.to_numpy()*1e6;ee=models.fnu_err.to_numpy()*1e6;ax.plot(ww,np.where(u,ff,np.nan),color='black',lw=.8);ax.plot(ww,np.where(~u,ff,np.nan),color='.75',lw=.8);ax.fill_between(ww,ff-ee,ff+ee,color='.85',alpha=.7)
  for name,col in [('Galaxy','#286caa'),('Star','#b77518'),('Cool dwarf','#883fad')]:
   if name+'_model' in models:ax.plot(ww,models[name+'_model']*1e6,lw=.9,color=col,label=name)
  vals=np.r_[(ff-ee)[u],(ff+ee)[u]];vals=vals[np.isfinite(vals)]
  if len(vals):lo,hi=np.percentile(vals,[1,99]);pad=.1*max(hi-lo,1e-6);ax.set_ylim(lo-pad,hi+pad)
  ax.set(xlabel='Observed wavelength (µm)',ylabel='fν (µJy)',xlim=(ww.min(),ww.max()));ax.axhline(0,color='.7',lw=.6);guides=annotate_lines(ax,axes[:3],r['galaxy_fit_z'],float(ww.min()),float(ww.max()))
  ax=axes[4]
  for name,col in [('Galaxy','#286caa'),('Star','#b77518'),('Cool dwarf','#883fad')]:
   result=fits_serial[name]
   if name=='Galaxy':ax.plot(result['z'],[np.nan if x is None else x for x in result['score']],color=col,label=name)
   elif result['best']:ax.axhline(result['best']['score'],color=col,label=name)
  ax.set(xlabel='Galaxy redshift',ylabel='χ² / fitted bin');ax.set_yscale('symlog',linthresh=1);ax.legend(loc='upper right',fontsize=8);fig.suptitle(src.split('_s000')[0].replace('VID','V')+f' · trace {number}\ntrace_sig2={r["trace_sig2"]:.2f}; selected-nod exposure {r["selected_nod_exposure_s"]/1000:.1f} ks',fontsize=12)
  targets=list(dict.fromkeys([Path(r['png']),Path(r['extraction_png']),*( [s/'PNGs'/(ident+'_review.png')] if (s/'PNGs'/(ident+'_review.png')).exists() else [] )]))
  for i,target in enumerate(targets):shutil.copy2(target,b/(str(i)+'_'+target.name))
  fig.savefig(targets[0],dpi=130)
  for target in targets[1:]:shutil.copy2(targets[0],target)
  audit.append(dict(source=ident,z=r['galaxy_fit_z'],labels=guides,plots=[str(x) for x in targets]))
 assert all(sha(f)==h for f,h in protected.items())
 (b/'validation.json').write_text(json.dumps(dict(updated=audit,protected_files_unchanged=protected),indent=2)+'\n');print('Added expected-line labels to both plots; spectra, fit caches, HTML and review decisions unchanged.')
if __name__=='__main__':main()
