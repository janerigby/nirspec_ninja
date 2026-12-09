#!/usr/bin/env python3
"""Experimental third-ridge search conditional on previously fitted two-trace profiles."""
from pathlib import Path
import sys,json,warnings,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'));sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np,pandas as pd
from scipy.optimize import minimize
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.double_traces import linear_fit,bin_spectrum
ROOT=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0');OLD=ROOT/'analysis/double_traces_20261201';OUT=ROOT/'analysis/third_traces_20261202'

def stats(f,base,g,index):
 u=f['available']&base['available'];n=int(u.sum());pix=int(g[:,u].sum());scale=max(1.,float(f['chi2'][u].sum())/max(1,pix-f['coef'].shape[1]*n-6))
 a=f['coef'][u,index];v=f['cov'][u,index,index]*scale;ok=np.isfinite(a)&(v>0);a=a[ok];v=v[ok];sn=a/np.sqrt(v)
 return dict(mean_snr=float(np.sum(a/v)/np.sqrt(np.sum(1/v))) if len(a) else 0.,channels_gt3=int((sn>3).sum()),positive_channels=int((a>0).sum()),channels=len(a),noise_scale=scale,scaled_delta_bic=float((base['chi2'][u].sum()-f['chi2'][u].sum())/scale-(n+2)*np.log(max(2,pix))))

def main():
 OUT.mkdir(exist_ok=True);(OUT/'diagnostics').mkdir(exist_ok=True);(OUT/'fits').mkdir(exist_ok=True)
 scan=pd.read_csv(OLD/'scan.csv');refs={r['source']:r for r in json.loads((OLD/'visual_candidate_refits.json').read_text())};tri={r['source']:r for r in json.loads((OLD/'visual_triage.json').read_text())};results=[];hashes={}
 for j,r in enumerate(scan.to_dict('records')):
  slit,_=extraction_slit(r['s2d']);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
  with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0);b,e,w,g=bin_spectrum(slit.brightness,slit.error,wave,good)
  hashes[r['s2d']]=hashlib.sha256(Path(r['s2d']).read_bytes()).hexdigest()
  geo=refs[r['source']]['geometry'] if r['source'] in refs else json.loads(r['double_geometry']) if isinstance(r['double_geometry'],str) else None
  if geo is None or len(w)<8:continue
  base=linear_fit(b,e,g,w,geo);validrows=np.flatnonzero(g.any(axis=1));trials=[]
  for c in validrows:
   if min(abs(c-geo[0]),abs(c-geo[2]))<3:continue
   for width in [.0,.15,.35]:
    fit=linear_fit(b,e,g,w,[*geo,float(c),width]);s=stats(fit,base,g,4);trials.append((s['mean_snr'],float(c),width,s))
  if not trials:continue
  best=max(trials,key=lambda a:a[0]);target=12. if r['source'].startswith('2023-12-09_VID01214003001') else 13. if r['source'].startswith('2024-10-18_VID05997001001') else None
  seeds=[best]
  if target is not None:seeds.append(max((t for t in trials if abs(t[1]-target)<=1),key=lambda a:a[0]))
  solutions=[]
  for _,c,width,s in seeds:
   def obj(x):
    if min(abs(x[0]-geo[0]),abs(x[0]-geo[2]))<2.5:return 1e30
    f=linear_fit(b,e,g,w,[*geo,*x]);return float(f['chi2'][f['available']].sum())
   opt=minimize(obj,[c,width],method='Nelder-Mead',bounds=[(max(validrows.min(),c-1),min(validrows.max(),c+1)),(0,.7)],options=dict(maxiter=100,xatol=.02,fatol=.03));full=[*geo,*opt.x];f=linear_fit(b,e,g,w,full);s=stats(f,base,g,4);solutions.append((s['mean_snr'],full,s))
  _,full,s=max(solutions,key=lambda a:a[0]);record=dict(source=r['source'],catalog_rank=r['catalog_rank'],previous_visual_class=tri[r['source']]['visual_class'],geometry=full,target_row=target,**s)
  if target is not None:
   targetsol=min(solutions,key=lambda a:abs(a[1][4]-target));record['target_fit']={'geometry':targetsol[1],**targetsol[2]}
  results.append(record)
  # Every source gets a diagnostic, independent of significance selection.
  selected=np.isfinite(wave)&(wave>=.65)&(wave<=5.3);wv=wave[selected];data=slit.brightness[:,selected];err=slit.error[:,selected];gd=good[:,selected]
  two=linear_fit(data,err,gd,wv,geo);three=linear_fit(data,err,gd,wv,full);rr=np.arange(data.shape[0]);sky=three['coef'][:,0][None,:]+((rr-rr.mean())/max(1,len(rr)-1))[:,None]*three['coef'][:,1][None,:]
  fig=Figure(figsize=(12,6),layout='constrained');FigureCanvasAgg(fig);axs=fig.subplots(2,2)
  for ax,im,title in zip(axs.flat,[data-sky,data-two['model'],data-three['model'],three['templates'][2]*three['coef'][:,4][None,:]],['Data minus three-source sky','Residual after two-source fit','Residual after three-source fit','Third-component model']):
   ax.imshow(np.arcsinh(np.where(gd,im/err,np.nan)/2),origin='lower',aspect='auto',cmap='gray_r',vmin=-1,vmax=2.3,extent=(wv.min(),wv.max(),-.5,len(rr)-.5));ax.set(title=title,xlabel='Observed wavelength (µm)',ylabel='S2D row')
   for k,c in [(0,'#b77518'),(2,'#286caa'),(4,'#20854d')]:ax.axhline(full[k],c=c,lw=.7,ls='--')
  fig.suptitle(f"{r['source'].split('_s000')[0]} · third row {full[4]:.1f} · formal S/N {s['mean_snr']:.1f} · {s['channels_gt3']} channels >3σ",fontsize=11);fig.savefig(OUT/'diagnostics'/(r['source']+'.png'),dpi=100)
  if target is not None or (s['mean_snr']>5 and s['channels_gt3']>=3):
   path=OUT/'fits'/r['source'];path.mkdir(exist_ok=True)
   with fits.open(r['s2d']) as hd:factor=1e6*float(hd['SCI'].header.get('PIXAR_SR',hd[0].header.get('PIXAR_SR')))
   frac=np.array([np.sum(np.where(gd,t,0),axis=0) for t in three['templates']]);infl=np.maximum(1,three['chi2']/np.maximum(1,gd.sum(axis=0)-5));cov=three['cov'][:,2:,2:]*infl[:,None,None]*factor**2*frac.T[:,:,None]*frac.T[:,None,:];flux=three['coef'][:,2:].T*frac*factor;error=np.sqrt(np.diagonal(cov,axis1=1,axis2=2)).T
   for k in range(3):pd.DataFrame(dict(wave=wv,fnu=flux[k],fnu_err=error[k],model_fraction_observed=frac[k])).to_csv(path/f'component_{k+1}.csv',index=False)
   np.savez_compressed(path/'joint_fit.npz',wave=wv,flux_jy=flux,covariance_jy2=cov,geometry=full,residual=data-three['model'],good=gd)
   band=(wv>=2.5)&(wv<=3.5);record['median_fnu_ujy']=[float(np.nanmedian(a[band])*1e6) for a in flux]
  if (j+1)%10==0:print(j+1,'/',len(scan),flush=True)
 (OUT/'scan.json').write_text(json.dumps(results,indent=2)+'\n');pd.DataFrame(results).to_csv(OUT/'scan.csv',index=False);(OUT/'input_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
 print(pd.DataFrame(results).sort_values('mean_snr',ascending=False)[['catalog_rank','mean_snr','channels_gt3','geometry','previous_visual_class']].head(30).to_string(index=False),flush=True)
if __name__=='__main__':main()
