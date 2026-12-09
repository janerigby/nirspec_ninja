#!/usr/bin/env python3
"""Trial joint and sequential extraction of the two human-annotated double traces."""
from pathlib import Path
import sys,json,warnings,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'));sys.path.insert(0,str(Path(__file__).resolve().parent));sys.path.insert(0,'/Users/jrrigby1/AI_experiments/References_and_Tools/grizli')
import numpy as np,pandas as pd
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from eazy.igm import Inoue14
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.double_traces import linear_fit
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum,scan_family,galaxy_line_guides,grizli_compat
from grizli import utils
from nirspec_ninja.fixed_slit.redshift import spectral_response,PRISM_R,load_grizli_templates


def galaxy_fit(frame,slitname,templates):
 wave,flux,error,edges,usable=prepare_spectrum(frame)
 r=np.polynomial.polynomial.polyval(wave,PRISM_R['point'][slitname]);response=spectral_response(wave,edges,r);zgrid=np.expm1(np.r_[np.arange(0,np.log1p(12),.002),np.log1p(12)])
 result=scan_family(wave,flux,error,edges,usable,response,templates,zgrid,Inoue14())
 return wave,flux,error,usable,result


def main():
 p=Path(sys.argv[1]);o=p/'analysis/double_traces_20261201';(o/'annotated_fits').mkdir(exist_ok=True)
 with grizli_compat(utils):templates,_=load_grizli_templates()
 rows=json.loads((p/'run_summary.json').read_text());summary=[]
 for match in ['2023-10-08_VID01180136001_s400a1','2023-12-09_VID01214003001_s400a1']:
  row=next(r for r in rows if match in r['input']);stem=Path(row['input']).stem;out=o/'annotated_fits'/stem;out.mkdir(exist_ok=True);saved=json.loads((o/'geometry'/(stem+'.json')).read_text());geo=saved['double_geometry']
  slit,_=extraction_slit(row['cal_preparation']['s2d']);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
  with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0)
  selected=np.isfinite(wave)&(wave>=.65)&(wave<=5.3);wave=wave[selected];data=slit.brightness[:,selected];error=slit.error[:,selected];good=good[:,selected];joint=linear_fit(data,error,good,wave,geo)
  with fits.open(row['cal_preparation']['s2d']) as h:scale=1e6*float(h['SCI'].header.get('PIXAR_SR',h[0].header.get('PIXAR_SR')));unit=h['SCI'].header.get('BUNIT','')
  assert unit.upper().replace(' ','')=='MJY/SR',unit
  # Keep observed model light on valid rows; do not extrapolate to absent slit pixels.
  fractions=np.array([np.sum(np.where(good,t,0.),axis=0) for t in joint['templates']]);dof=np.maximum(1,good.sum(axis=0)-4);inflation=np.maximum(1.,joint['chi2']/dof)
  fluxes=joint['coef'][:,2:].T*fractions*scale
  cov=joint['cov'][:,2:4,2:4]*inflation[:,None,None]*scale**2;cov*=fractions.T[:,:,None]*fractions.T[:,None,:]
  uncertainties=np.sqrt(np.diagonal(cov,axis1=1,axis2=2)).T
  correlation=cov[:,0,1]/(uncertainties[0]*uncertainties[1]);valid=joint['available']
  sequences={}
  for first in [0,1]:
   second=1-first;primary=linear_fit(data,error,good,wave,geo[first*2:first*2+2]);residual=data-primary['model'];secondary=linear_fit(residual,error,good,wave,geo[second*2:second*2+2]);values=np.full_like(fluxes,np.nan);values[first]=primary['coef'][:,2]*fractions[first]*scale;values[second]=secondary['coef'][:,2]*fractions[second]*scale;sequences[f'{first+1}_then_{second+1}']=values
  component_fits=[]
  for i in [0,1]:
   frame=pd.DataFrame(dict(wave=wave,fnu=fluxes[i],fnu_err=uncertainties[i],other_component_covariance_jy2=cov[:,0,1],source_pixels=good.sum(axis=0),model_fraction_observed=fractions[i]));file=out/f'component_{i+1}.csv'
   with file.open('w') as handle:
    handle.write('# EXPERIMENTAL simultaneous two-trace spatial-profile extraction; not the released catalog extraction\n##BUNIT  Jy\n##SLTNAME  '+slit.name+'\n##flux_kind  observed fitted spatial-profile flux; no slit-loss correction\n');frame.to_csv(handle,index=False)
   for name,values in sequences.items():frame[f'sequential_{name}_fnu_jy']=values[i]
   frame.to_csv(out/f'component_{i+1}_method_comparison.csv',index=False)
   w,f,e,u,result=galaxy_fit(frame,slit.name,templates);component_fits.append((w,f,e,u,result));best=result['best'];record=dict(component=i+1,center_row=geo[2*i],intrinsic_fwhm_arcsec=geo[2*i+1],provisional_galaxy_redshift=best['z'] if best else None,chi2_per_bin=best['score'] if best else None,fit_bins=best['bins'] if best else None)
   (out/f'component_{i+1}_galaxy_fit.json').write_text(json.dumps(record,indent=2)+'\n');summary.append(dict(source=stem,**record))
   if best:pd.DataFrame(dict(wave=w,model_fnu_jy=best['model'],used=best['used'])).to_csv(out/f'component_{i+1}_galaxy_model.csv',index=False)
  band=(wave>=2.5)&(wave<=3.5)&valid;ratios={}
  for name,values in sequences.items():ratios[name]=[float(np.nanmedian(values[i,band])/np.nanmedian(fluxes[i,band])) if abs(np.nanmedian(fluxes[i,band]))>1e-15 else None for i in [0,1]]
  record=dict(source=stem,geometry=geo,separation_rows=saved['separation_rows'],median_amplitude_correlation=float(np.nanmedian(correlation[valid])),sequential_to_joint_median_fnu_ratio_2p5_3p5=ratios,median_joint_fnu_ujy=[float(np.nanmedian(v[band])*1e6) for v in fluxes],fit_assumptions='Fixed Gaussian PSF-plus-intrinsic spatial profiles; independent pixel ERR; free linear sky in each wavelength column; signed amplitudes; geometry uncertainty and resampling covariance not propagated',source_s2d=row['cal_preparation']['s2d'],input_sha256=hashlib.sha256(Path(row['cal_preparation']['s2d']).read_bytes()).hexdigest())
  (out/'method_comparison.json').write_text(json.dumps(record,indent=2)+'\n')
  figure=Figure(figsize=(13,13),layout='constrained');FigureCanvasAgg(figure);axes=figure.subplots(4,2);rr=np.arange(len(excluded));sky=joint['coef'][:,0][None,:]+((rr-rr.mean())/max(1,len(rr)-1))[:,None]*joint['coef'][:,1][None,:]
  images=[data-sky,joint['model']-sky,joint['templates'][0]*joint['coef'][:,2][None,:],joint['templates'][1]*joint['coef'][:,3][None,:]]
  for ax,img,title in zip(axes[:2].flat,images,['Observed, fitted sky removed','Joint two-trace model','Component 1 model','Component 2 model']):
   ax.imshow(np.arcsinh(np.where(good,img/error,np.nan)/2),origin='lower',aspect='auto',cmap='gray_r',vmin=-1,vmax=2.3,extent=(wave.min(),wave.max(),-.5,len(rr)-.5));ax.set(title=title,ylabel='S2D row',xlabel='Observed wavelength (µm)')
   for j,c in [(0,'#bd7024'),(2,'#286caa')]:ax.axhline(geo[j],c=c,ls='--',lw=.7)
  for i,ax in enumerate(axes[2]):
   w,f,e,u,result=component_fits[i];ax.plot(w,f*1e6,c='black',lw=.8);ax.fill_between(w,(f-e)*1e6,(f+e)*1e6,color='.8',alpha=.6)
   best=result['best']
   if best:ax.plot(w,best['model']*1e6,c='#286caa',lw=1);title=f"Component {i+1}: joint extraction; provisional z={best['z']:.3f}"
   else:title=f'Component {i+1}: no galaxy-fit minimum'
   ax.set(title=title,xlabel='Observed wavelength (µm)',ylabel='fν (µJy)');finite=u&np.isfinite(f)&np.isfinite(e);lo,hi=np.nanpercentile(np.r_[((f-e)*1e6)[finite],((f+e)*1e6)[finite]],[1,99]);ax.set_ylim(lo-.1*(hi-lo),hi+.1*(hi-lo))
  for i,ax in enumerate(axes[3]):
   ax.plot(wave,fluxes[i]*1e6,c='black',lw=1,label='Joint')
   for name,values in sequences.items():ax.plot(wave,values[i]*1e6,lw=.7,alpha=.7,label='Sequential '+name.replace('_',' '))
   ax.set(title=f'Component {i+1}: extraction order matters',xlabel='Observed wavelength (µm)',ylabel='fν (µJy)');ax.legend(fontsize=7)
  figure.suptitle(stem+'\nExperimental deblending; geometry/model systematics remain',fontsize=13);figure.savefig(out/'joint_vs_sequential.png',dpi=150)
  # Store residual pixels and full source covariance for independent diagnostics.
  np.savez_compressed(out/'joint_fit_arrays.npz',wave_um=wave,data=data,error=error,good=good,model=joint['model'],residual=data-joint['model'],flux_jy=fluxes,covariance_jy2=cov)
  print(stem,json.dumps(record),flush=True)
 pd.DataFrame(summary).to_csv(o/'annotated_component_fits.csv',index=False)

if __name__=='__main__':main()
