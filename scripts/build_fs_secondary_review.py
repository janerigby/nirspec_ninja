#!/usr/bin/env python3
"""Stage jointly extracted additional FS traces for human review; never edit the release."""
from pathlib import Path
import sys,json,warnings,hashlib,argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'));sys.path.insert(0,str(Path(__file__).resolve().parent));sys.path.insert(0,'/Users/jrrigby1/AI_experiments/References_and_Tools/grizli')
import numpy as np,pandas as pd
from scipy.optimize import minimize
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask,SlitPixels
from nirspec_ninja.fixed_slit.experimental.double_traces import linear_fit,bin_spectrum
from nirspec_ninja.fixed_slit.spatial_diagnostics import diagnostic_trace
from nirspec_ninja.fixed_slit.source_review import load_review_templates,prepare_spectrum,scan_family,initial_assessment
from nirspec_ninja.fixed_slit.redshift import PRISM_R,spectral_response
from nirspec_ninja.fixed_slit.fit_masks import FIT_EXCLUSIONS_UM
from eazy.igm import Inoue14
from manage_fs_secondary_review import passes_cuts
from fs_secondary_line_labels import annotate_lines

ROOT=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0')
DEFAULT=Path('/Users/jrrigby1/AI_experiments/FS_prism_secondary_review_20261202')

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def fit_spectrum(frame,slitname,families):
 w,f,e,edges,u=prepare_spectrum(frame);r=np.polynomial.polynomial.polyval(w,PRISM_R['point'][slitname]);response=spectral_response(w,edges,r);zgrid=np.expm1(np.r_[np.arange(0,np.log1p(12),.002),np.log1p(12)]);results={}
 for name,templates in families.items():results[name]=scan_family(w,f,e,edges,u,response,templates,[0.] if name!='Galaxy' else zgrid,Inoue14(),individual=name!='Galaxy')
 assessment=initial_assessment(f,e,u,results,None);models=pd.DataFrame(dict(wave=w,fnu=f,fnu_err=e,usable=u));serial={}
 for name,result in results.items():
  best=result['best']
  if best:models[name+'_model']=best['model'];models[name+'_used']=best['used']
  serial[name]={'z':result['z'].tolist(),'score':[float(v) if np.isfinite(v) else None for v in result['score']],'best':{k:v for k,v in best.items() if k not in ['model','used']} if best else None}
 return models,serial,assessment

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=DEFAULT);parser.add_argument('--fit-below-cut',action='store_true',help='Fit spectra for diagnostics even if excluded from sample');parser.add_argument('--parent',help='Re-extract only this parent source ID');parser.add_argument('--geometry-file',type=Path);args=parser.parse_args();out=args.output.resolve();out.mkdir(exist_ok=True)
 for name in ['1D_spectra','2D_spectra','PNGs','fits','provenance','joint_fits']:(out/name).mkdir(exist_ok=True)
 old=ROOT/'analysis/double_traces_20261201';third=ROOT/'analysis/third_traces_20261202';selection=json.loads((old/'selection.json').read_text());parents={Path(r['input']).stem:r for r in selection};scan=pd.read_csv(old/'scan.csv');scans={r['source']:r for r in scan.to_dict('records')};tri=json.loads((old/'visual_triage.json').read_text());refs={r['source']:r['geometry'] for r in json.loads((old/'visual_candidate_refits.json').read_text())};rob={r['source']:r['flexible_geometry'] for r in json.loads((third/'robustness.json').read_text())};target={r['source']:r['geometry'] for r in json.loads((third/'targeted_results.json').read_text())}
 weak={131:17,77:13,195:18,122:18,126:19,147:16,132:12};requests={}
 for t in tri:
  if t['visual_class'] not in ['clear_two_ridge_candidate','possible_weak_secondary']:continue
  src=t['source'];requests[src]={'secondary_class':t['visual_class'],'notes':t['notes'],'weak_hint':weak.get(t['catalog_rank'])}
 protected={str(ROOT/n):digest(ROOT/n) for n in ['run_summary.json','human_review_decisions.json','reports/FS_prism_sources_v1.0.csv','sample_policy.json']};(out/'provenance/protected_release_sha256.json').write_text(json.dumps(protected,indent=2)+'\n')
 policy={'minimum_corrected_trace_sig2_exclusive':8,'minimum_selected_nod_exposure_s':500,'exposure_keyword':'SCI.XPOSURE','exposure_comparison':'>=','missing_exposure_policy':'Not eligible','measurement':'Existing trace_sig2 detector on neighbor-subtracted data, including conservative fitted-neighbor variance','screening_population':'23 previously identified secondary candidates plus 4 proposed third components; parent original-screening selection inherited, not assigned as a secondary measurement','flux_kind':'Observed fitted spatial-profile flux; no slit-loss correction; differs from release 84-percent-aperture convention'};(out/'sample_policy.json').write_text(json.dumps(policy,indent=2)+'\n')
 overrides=json.loads(args.geometry_file.read_text()) if args.geometry_file else {}
 if args.parent:requests={k:v for k,v in requests.items() if k==args.parent}
 if not requests:raise ValueError('No matching parent source')
 previous=json.loads((out/'run_summary.json').read_text()) if (out/'run_summary.json').exists() else []
 ranks={r['source_id']:r['rank'] for r in previous};next_rank=max(ranks.values(),default=0)+1
 families,template_prov=load_review_templates();(out/'provenance/templates.json').write_text(json.dumps(template_prov,indent=2)+'\n');records=[r for r in previous if r['parent_source_id'] not in requests] if args.parent else [];inputhash=json.loads((out/'provenance/input_sha256.json').read_text()) if args.parent and (out/'provenance/input_sha256.json').exists() else {}
 for src,request in requests.items():
  parent=parents[src];s2d=parent['cal_preparation']['s2d'];slit,texp=extraction_slit(s2d);inputhash[s2d]=digest(s2d);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
  with warnings.catch_warnings():warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0)
  geo=refs.get(src)
  if request['weak_hint'] is not None:
   primary=json.loads(scans[src]['single_geometry']);b,e,w,g=bin_spectrum(slit.brightness,slit.error,wave,good);trials=[];hint=request['weak_hint']
   for center in np.arange(hint-1,hint+1.01,.25):
    for width in [0,.15,.4]:
     params=[*primary,float(center),width];fit=linear_fit(b,e,g,w,params);u=fit['available'];v=fit['cov'][u,3,3];a=fit['coef'][u,3];sn=np.sum(a/v)/np.sqrt(np.sum(1/v));trials.append((sn,params))
   geo=max(trials,key=lambda r:r[0])[1]
  components=[1]
  if src in rob and parent['rank'] in [34,78]:geo=rob[src];components.append(2)
  elif src in target:geo=target[src];components.append(2)
  if src in overrides:geo=overrides[src];components=list(range(1,len(geo)//2))
  selected=np.isfinite(wave)&(wave>=.65)&(wave<=5.3);wv=wave[selected];data=slit.brightness[:,selected];err=slit.error[:,selected];g=good[:,selected];fit=linear_fit(data,err,g,wv,geo);ncomp=len(geo)//2;rr=np.arange(len(g));sky=fit['coef'][:,0][None,:]+((rr-rr.mean())/max(1,len(rr)-1))[:,None]*fit['coef'][:,1][None,:];infl=np.maximum(1,fit['chi2']/np.maximum(1,g.sum(axis=0)-ncomp-2));fractions=np.array([np.sum(np.where(g,t,0),axis=0) for t in fit['templates']])
  with fits.open(s2d) as hd:factor=1e6*float(hd['SCI'].header.get('PIXAR_SR',hd[0].header.get('PIXAR_SR')))
  flux=fit['coef'][:,2:].T*fractions*factor;cov=fit['cov'][:,2:,2:]*infl[:,None,None]*factor**2*fractions.T[:,:,None]*fractions.T[:,None,:];unc=np.sqrt(np.diagonal(cov,axis1=1,axis2=2)).T
  np.savez_compressed(out/'joint_fits'/(src+'.npz'),wave_um=wv,flux_jy=flux,covariance_jy2=cov,geometry=geo,good=g,residual=data-fit['model'])
  for k in components:
   ident=src+f'_trace{k+1:02d}';dest=out/'1D_spectra'/(ident+'.csv');png=out/'PNGs'/(ident+'_review.png');other=[i for i in range(ncomp) if i!=k];subtract=sum(fit['templates'][i]*fit['coef'][:,2+i][None,:] for i in other);isolated=data-subtract
   # Conservative variance of the subtracted neighbor model, conditional on geometry.
   pp=np.stack([fit['templates'][i] for i in other],axis=-1);ci=np.array(other)+2;vc=fit['cov'][:,ci[:,None],ci[None,:]]*infl[:,None,None];nv=np.einsum('rca,cab,rcb->rc',pp,vc,pp);isoerr=np.sqrt(err**2+np.maximum(0,nv))
   # Restore original column grid before applying the identical spatial validity rule.
   isoall=np.full_like(slit.brightness,np.nan);erall=np.array(slit.error,copy=True);isoall[:,selected]=isolated;erall[:,selected]=isoerr
   detector=diagnostic_trace(SlitPixels(slit.name,isoall,slit.wavelength,erall,slit.dq),threshold=8,clip_nan=5,center_hint=geo[2*k]);sig=detector.get('significance');eligible=passes_cuts(sig,texp)
   reasons=[]
   if sig is None:reasons.append('trace_sig2 unavailable')
   elif sig<=8:reasons.append(f'trace_sig2 {sig:.2f} ≤8')
   if texp is None or not np.isfinite(texp):reasons.append('Selected-nod exposure unavailable')
   elif texp<500:reasons.append(f'Selected-nod exposure {texp:.1f} s <500 s')
   frame=pd.DataFrame(dict(wave=wv,fnu=flux[k],fnu_err=unc[k],source_pixels=g.sum(axis=0),model_fraction_observed=fractions[k]));meta=[]
   for line in Path(parent['extraction']).read_text().splitlines():
    if line.startswith('##trace_sig2'):break
    if line.startswith('##'):meta.append(line)
   meta += ['##BUNIT  Jy',f'##trace_sig2  {sig if sig is not None else "nan"}',f'##trace_center  {geo[2*k]}',f'##XPOSURE  {texp}',f'##component_index  {k+1}','##extraction_mode  simultaneous_spatial_profile','##flux_kind  observed fitted spatial-profile flux; no slit-loss correction']
   dest.write_text('# Additional discrete FS trace; experimental joint extraction\n'+'\n'.join(meta)+'\n'+frame.to_csv(index=False))
   # Preserve original FITS wavelength grid and metadata, with isolated sky-subtracted SCI.
   with fits.open(s2d) as hd:
    sci=np.full_like(hd['SCI'].data,np.nan,dtype=float);sci[:,selected]=np.where(g,isolated-sky,np.nan);ee=np.full_like(sci,np.nan);ee[:,selected]=np.where(g,isoerr,np.nan);hd['SCI'].data=sci;hd['ERR'].data=ee;hd[0].header['DEBLEND']=(True,'Other jointly fitted source profiles removed');hd[0].header['TRACENUM']=k+1;hd[0].header['BGSUB']=(True,'Fitted linear spatial sky removed');hd[0].header.add_history('Experimental additional trace; parent '+src);hd.writeto(out/'2D_spectra'/(ident+'_s2d.fits'),overwrite=True)
   rank=ranks.get(ident)
   if rank is None:rank=next_rank;next_rank+=1
   rec={'rank':rank,'input':str(dest),'extraction':str(dest),'source_id':ident,'parent_source_id':src,'parent_catalog_rank':parent['rank'],'component_index':k+1,'center_row':float(geo[2*k]),'intrinsic_fwhm_arcsec':float(geo[2*k+1]),'geometry':geo,'trace_sig2':sig,'selected_nod_exposure_s':texp,'eligible':eligible,'status':'ok' if eligible else 'skipped','reason':'; '.join(reasons),'candidate_origin':request['secondary_class'] if k==1 else 'possible_third_component','parent_note':request['notes'],'parent_s2d':s2d,'parent_s2d_sha256':inputhash[s2d],'detector':detector,'png':str(png) if eligible else None,'skip_png':str(png) if not eligible else None,'extraction_png':str(png),'galaxy_fit_z':None,'assessment':{}}
   rec['extraction_sha256']=digest(dest)
   models=None;fits_serial={}
   if eligible or args.fit_below_cut:
    try:
     cache=out/'fits'/(ident+'.json');modelpath=out/'fits'/(ident+'_models.csv')
     if cache.exists() and modelpath.exists() and json.loads(cache.read_text())['record'].get('extraction_sha256')==digest(dest):
      cached=json.loads(cache.read_text());models=pd.read_csv(modelpath);fits_serial=cached['fits'];assessment=cached['record']['assessment']
     else:models,fits_serial,assessment=fit_spectrum(frame,slit.name,families)
     rec['assessment']=assessment;gal=fits_serial['Galaxy']['best'];rec['galaxy_fit_z']=float(gal['z']) if gal else None;models.to_csv(out/'fits'/(ident+'_models.csv'),index=False)
    except Exception as exc:rec['status']='failed';rec['reason']=f'Spectral assessment failed: {type(exc).__name__}: {exc}';rec['png']=None;rec['skip_png']=str(png)
   (out/'fits'/(ident+'.json')).write_text(json.dumps({'record':rec,'fits':fits_serial,'fit_exclusions_um':FIT_EXCLUSIONS_UM,'flux_units':'Jy','uncertainty':'Full linear source covariance and per-column residual inflation; geometry and resampling covariance omitted'},indent=2,allow_nan=False)+'\n')
   fig=Figure(figsize=(13,12),layout='constrained');FigureCanvasAgg(fig);gs=fig.add_gridspec(4,2,height_ratios=[1.1,1.1,1.3,.8]);axes=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1]),fig.add_subplot(gs[2,:]),fig.add_subplot(gs[3,:])]
   for ax,img,title in [(axes[0],data-sky,'Observed slit; selected additional trace in green'),(axes[1],isolated-sky,'Other fitted sources removed'),(axes[2],data-fit['model'],'Full joint-fit residual')]:
    ax.imshow(np.arcsinh(np.where(g,img/err,np.nan)/2),origin='lower',aspect='auto',cmap='gray_r',vmin=-1,vmax=2.3,extent=(wv.min(),wv.max(),-.5,len(rr)-.5));ax.set(title=title,xlabel='Observed wavelength (µm)',ylabel='S2D row')
    for i in range(ncomp):ax.axhline(geo[2*i],color='#20854d' if i==k else '#b77518',lw=1 if i==k else .6,ls='--')
   ax=axes[3]
   if models is not None:
    u=models.usable.to_numpy(bool);ww=models.wave.to_numpy();ff=models.fnu.to_numpy()*1e6;ee=models.fnu_err.to_numpy()*1e6
   else:ww=wv;ff=flux[k]*1e6;ee=unc[k]*1e6;u=np.isfinite(ff)&np.isfinite(ee)
   ax.plot(ww,np.where(u,ff,np.nan),color='black',lw=.8);ax.plot(ww,np.where(~u,ff,np.nan),color='.75',lw=.8);ax.fill_between(ww,ff-ee,ff+ee,color='.85',alpha=.7)
   for name,col in [('Galaxy','#286caa'),('Star','#b77518'),('Cool dwarf','#883fad')]:
    if models is not None and name+'_model' in models:ax.plot(ww,models[name+'_model']*1e6,lw=.9,color=col,label=name)
   if models is not None:ax.legend(loc='upper center',bbox_to_anchor=(.5,1.25),ncol=3,fontsize=8,frameon=False)
   vals=np.r_[(ff-ee)[u],(ff+ee)[u]];vals=vals[np.isfinite(vals)]
   if len(vals):lo,hi=np.percentile(vals,[1,99]);pad=.1*max(hi-lo,1e-6);ax.set_ylim(lo-pad,hi+pad)
   z=rec['galaxy_fit_z'];ax.set(xlabel='Observed wavelength (µm)',ylabel='fν (µJy)',title=f'Joint extraction · galaxy z={z:.3f} (provisional)' if z is not None else 'Joint extraction · no accepted redshift fit');ax.axhline(0,color='.7',lw=.6)
   annotate_lines(ax,axes[:3],z,float(ww.min()),float(ww.max()))
   ax=axes[4]
   if fits_serial:
    for name,col in [('Galaxy','#286caa'),('Star','#b77518'),('Cool dwarf','#883fad')]:
     result=fits_serial[name]
     if name=='Galaxy':ax.plot(result['z'],[np.nan if x is None else x for x in result['score']],color=col,label=name)
     elif result['best']:ax.axhline(result['best']['score'],color=col,label=name)
    ax.set(xlabel='Galaxy redshift',ylabel='χ² / fitted bin');ax.set_yscale('symlog',linthresh=1);ax.legend(loc='upper right',fontsize=8)
   else:ax.axis('off');ax.text(.02,.7,'Not eligible: '+rec['reason'],transform=ax.transAxes)
   label=src.split('_s000')[0].replace('VID','V')+f' · trace {k+1}';sigtext=f'{sig:.2f}' if sig is not None else 'unavailable';exptext=f'{texp/1000:.1f} ks' if texp is not None else 'unavailable';fig.suptitle(label+f'\ntrace_sig2={sigtext}; selected-nod exposure {exptext}; '+('eligible for human review' if eligible else 'below selection cuts'),fontsize=12);fig.savefig(png,dpi=130)
   if args.parent:rec['requires_revision_review']=True
   records.append(rec);(out/'run_summary.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n');print(ident,rec['status'],'sig2',sig,'texp',texp,flush=True)
 records.sort(key=lambda r:r['rank']);(out/'run_summary.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n')
 (out/'provenance/input_sha256.json').write_text(json.dumps(inputhash,indent=2)+'\n');assert all(digest(p)==h for p,h in protected.items());print('DONE',len(records),'eligible',sum(r['eligible'] for r in records),flush=True)
if __name__=='__main__':main()
