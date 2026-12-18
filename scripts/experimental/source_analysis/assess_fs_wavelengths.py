#!/usr/bin/env python3
"""Empirical relative wavelength audit from independent local FS line fits.

Screen the full current Good galaxy catalog; no spectra, historical fits or
human selections are modified. No global redshift/group-shift prior is used
for local centroid estimation. Absolute wavelength zero point is unidentifiable.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[key]='1'
import sys,json,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from scipy.optimize import least_squares,minimize_scalar
from scipy.linalg import solve_triangular,cholesky
from nirspec_ninja.line_fitting import Spectrum,load_lines
from nirspec_ninja.line_fitting.profiles import gaussian_probability,probability_to_ujy
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse

ROOT=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0')
OUT=ROOT/'reports/wavelength_empirical_20261207/refined'
# Fixed-ratio [O III] is one complex. Variable-ratio blends are excluded.
TARGETS=[('Hepsilon',[.3971195],[1]),('Hdelta',[.4102892],[1]),('Hgamma',[.4341684],[1]),
 ('HeII_4687',[.4687],[1]),('Hbeta',[.4862683],[1]),('OIII_total',[.4960295,.500824],[.33189,1]),
 ('HeI_5877',[.587759],[1]),('ArIII7138',[.713777],[1]),('SIII9071',[.90711],[1]),('SIII9533',[.953321],[1]),
 ('Padelta',[1.00522],[1]),('HeI_10833',[1.08333],[1]),('Pagamma',[1.094116],[1]),
 ('Pabeta',[1.282157],[1]),('Paalpha',[1.87561],[1]),('Br12',[1.641168],[1]),('Br11',[1.681113],[1]),('Br10',[1.736685],[1])]
# Case-sensitive vacuum wavelengths from the project line catalog take priority.
CAT={l.name:l for l in load_lines()}
for i,(name,rest,w) in enumerate(TARGETS):
 if name in CAT and len(CAT[name].wavelengths_um)==len(rest):TARGETS[i]=(name,list(CAT[name].wavelengths_um),w)
MAP={'ArIII7138':'ArIII_total','SIII9071':'SIII_total','SIII9533':'SIII_total'}

def local_fit(spec,response,name,rest,weights,zseed,centroid_seed=None,rho=.6,degree=1,old=None):
 rest=np.array(rest);weights=np.array(weights)/np.sum(weights);ref=rest[-1]
 expected=ref*(1+zseed);width=np.interp(expected,spec.wavelength_um,np.diff(spec.edges_um,axis=1).ravel())
 sigma=response.kernel(expected,1.)[0];fwhm=2.35482*sigma
 if expected<.68 or expected>5.22:return None
 half=max(3.5*fwhm,8*width)+np.ptp(rest)*(1+zseed)
 use=spec.usable&(np.abs(spec.wavelength_um-expected)<half)
 # Exclude clearly separated neighboring line cores from the continuum fit.
 parent=MAP.get(name,name)
 for neighbor in CAT.values():
  if neighbor.name==parent:continue
  if old and neighbor.name in old:
   info=old[neighbor.name]
   if info['flux_cgs']<2*info['bootstrap_sd_cgs']:continue
  elif old:continue
  for wave in neighbor.wavelengths_um:
   c=wave*(1+zseed)
   separation=np.min(abs(centers0_for_mask-c)) if False else np.min(abs(rest*(1+zseed)-c))
   if separation>1.6*fwhm:
    use &= np.abs(spec.wavelength_um-c)>1.3*fwhm
 loc=np.flatnonzero(use)
 if len(loc)<12:return None
 x=spec.wavelength_um[loc];edges=spec.edges_um[loc];f=spec.flux_ujy[loc];e=spec.error_ujy[loc]
 # AR1 accounts for correlation on the native index grid, including gaps.
 corr=rho**np.abs(loc[:,None]-loc[None,:]);L=cholesky(corr*e[:,None]*e[None,:],lower=True)
 whiten=lambda v:solve_triangular(L,v,lower=True,check_finite=False)
 span=max(3*width,.025*ref)
 span=min(span,.8*half)
 centers0=rest*(1+zseed)
 def template(center,scale):
  centers=rest/ref*center
  return sum(w*probability_to_ujy(edges,gaussian_probability(edges,c,response.kernel(c,scale))) for c,w in zip(centers,weights))
 u=(x-expected)/half
 def predict(p):return np.polynomial.polynomial.polyval(u,p[3:])+p[0]*template(expected+p[1]*width,p[2])
 def fun(p):return whiten(predict(p)-f)
 cont=float(np.median(f));amp=max(float((f-cont).max()/max(template(expected,1.).max(),1e-5)),.001)
 lo=np.r_[0.,-span/width,.5,np.full(degree+1,-np.inf)];hi=np.r_[np.inf,span/width,2.5,np.full(degree+1,np.inf)]
 seeds=[0.,-min(1.5,span/width*.7),min(1.5,span/width*.7)]
 if centroid_seed is not None:seeds.append(float(np.clip((centroid_seed-expected)/width,lo[1]+.01,hi[1]-.01)))
 fits=[]
 for shift in seeds:
  q=np.r_[amp,shift,1.,cont,np.zeros(degree)]
  res=least_squares(fun,q,bounds=(lo,hi),max_nfev=180,ftol=1e-7,xtol=1e-7,gtol=1e-7)
  if res.success:fits.append(res)
 if not fits:return None
 fit=min(fits,key=lambda a:a.cost);p=fit.x
 cov=np.linalg.pinv(fit.jac.T@fit.jac,rcond=1e-12);dof=len(f)-len(p);redchi=2*fit.cost/max(dof,1)
 cov*=max(redchi,1.);err=np.sqrt(np.maximum(np.diag(cov),0))
 center=expected+p[1]*width;center_sd=err[1]*width
 prob=sum(w*gaussian_probability(spec.edges_um,c,response.kernel(c,p[2])) for c,w in zip(rest/ref*center,weights))
 coverage=float(prob[spec.usable].sum())
 alternatives=[a for a in fits if abs(a.x[1]-p[1])>.5 and 2*(a.cost-fit.cost)<9]
 record=dict(feature=name,reference_rest_um=ref,center_um=center,center_sd_um=center_sd,center_sd_bins=err[1],
  seed_expected_um=expected,shift_from_seed_bins=p[1],search_bound_bins=span/width,flux_cgs=p[0]*1e-17,flux_sd_cgs=err[0]*1e-17,
  snr=p[0]/max(err[0],1e-30),width_scale=p[2],coverage=coverage,chi2=2*fit.cost,dof=dof,reduced_chi2=redchi,
  rms_residual_sigma=float(np.sqrt(np.mean(((predict(p)-f)/e)**2))),n_bins=len(loc),native_bin_um=width,
  fwhm_um=fwhm*p[2],rho=rho,degree=degree,ambiguous_minimum=bool(alternatives),
  center_at_search_bound=bool(abs(p[1])>span/width-.1),width_at_bound=bool(p[2]<.52 or p[2]>2.48))
 return record,(loc,p,predict(p),template(expected+p[1]*width,p[2])*p[0])


def measure():
 OUT.mkdir(parents=True,exist_ok=True);(OUT/'per_source').mkdir(exist_ok=True)
 good=pd.read_csv(ROOT/'reports/good_sources.csv')
 decisions=json.loads((ROOT/'metadata/redshift_review_decisions.json').read_text())['decisions']
 override=json.loads((ROOT/'metadata/line_measurement_overrides.json').read_text())
 sources=good.loc[good.best_family.eq('Galaxy')].copy();sources.to_csv(OUT/'screened_catalog.csv',index=False)
 allrows=[];screen=[]
 for i,row in enumerate(sources.to_dict('records'),1):
  source=row['source'];checkpoint=OUT/'per_source'/f'{source}.csv'
  if checkpoint.exists():allrows.extend(pd.read_csv(checkpoint).to_dict('records'));continue
  believable=decisions.get(row['source_product_id'],{}).get('believable_redshift') is True
  mask=ROOT/'metadata/fit_masks'/(row['source_product_id']+'_fit_masks.json')
  exclusions=json.loads(mask.read_text())['exclusions_um'] if mask.exists() else []
  spec=Spectrum.from_csv(ROOT/row['spectrum_1d'],wavelength_range=(.65,5.3),exclusions=[v[:2] for v in exclusions])
  previous=ROOT/'reports/paschen_selected_pp04'/source
  zseed=row['galaxy_fit_z'];old={};savedparams=None
  if (previous/'fit_summary.json').exists():
   saved=json.loads((previous/'fit_summary.json').read_text());zseed=saved['redshift']
   old=pd.read_csv(previous/'line_measurements.csv').set_index('feature').to_dict('index')
  response=NIRSpecPrismResponse(source.split('_')[2]);records=[]
  reject=override.get(source,{}).get('reject_line_measurement',False)
  for name,rest,w in TARGETS:
   seed=None;parent=MAP.get(name,name)
   if parent in old:
    wavelengths=[float(v) for v in str(old[parent]['modeled_observed_um']).split(';')]
    if len(wavelengths)==len(rest):seed=wavelengths[-1]
    elif name=='SIII9071':seed=wavelengths[0]
    elif name=='SIII9533':seed=wavelengths[-1]
    elif name=='ArIII7138':seed=wavelengths[0]
   try:result=local_fit(spec,response,name,rest,w,zseed,seed,old=old)
   except (ValueError,np.linalg.LinAlgError):result=None
   if result is None:continue
   rec,detail=result
   # Test continuum choice independently; instability inflates the centroid error.
   if rec['snr']>4 and rec['coverage']>.8 and not rec['center_at_search_bound']:
    alt=local_fit(spec,response,name,rest,w,zseed,rec['center_um'],degree=2,old=old)
    if alt:
     a=alt[0];rec['quadratic_center_um']=a['center_um'];rec['continuum_shift_bins']=(a['center_um']-rec['center_um'])/rec['native_bin_um']
     rec['center_sd_effective_um']=np.hypot(rec['center_sd_um'],a['center_um']-rec['center_um'])
   if 'center_sd_effective_um' not in rec:rec['center_sd_effective_um']=rec['center_sd_um'];rec['continuum_shift_bins']=np.nan
   # Blending flag uses a generous fixed line list; mask outer neighbor lines is not silently applied.
   own=np.array(rest)*(rec['center_um']/rest[-1]);neighbors=[]
   for line in CAT.values():
    if line.name==parent:continue
    if line.name=='SIII_total' and name.startswith('SIII'):continue
    # Ignore numerically negligible neighbors when an existing full-spectrum fit supplies their flux.
    if line.name in old and old[line.name]['flux_cgs']<.1*rec['flux_cgs']:continue
    for wave in line.wavelengths_um:
     c=wave*(rec['center_um']/rest[-1])
     if np.min(abs(own-c))<1.2*rec['fwhm_um']:neighbors.append(line.name)
   rec.update(source=source,believable_redshift=believable,slit=source.split('_')[2],ra_deg=row['ra_deg'],dec_deg=row['dec_deg'],seed_redshift=zseed,
     blend_neighbors=';'.join(sorted(set(neighbors))),human_line_rejection=reject)
   flags=[]
   if rec['snr']<=5:flags.append('snr<=5')
   if rec['coverage']<.9:flags.append('coverage<.9')
   if rec['center_sd_effective_um']/rec['native_bin_um']>.35:flags.append('centroid_error>.35bin')
   if rec['rms_residual_sigma']>2:flags.append('local_residual_rms>2')
   if rec['center_at_search_bound']:flags.append('search_bound')
   if rec['width_at_bound']:flags.append('width_bound')
   if rec['ambiguous_minimum']:flags.append('multiple_centroid_minima')
   if abs(rec.get('continuum_shift_bins',0))>.25:flags.append('continuum_sensitivity')
   if neighbors:flags.append('blend_risk')
   if reject:flags.append('human_rejected_lines')
   if not believable:flags.append('redshift_not_human_accepted')
   rec['flags']=';'.join(flags);rec['accepted']=not flags
   records.append(rec)
   if rec['snr']>5:
    loc,pars,pred,component=detail
    np.savez_compressed(OUT/'per_source'/f'{source}__{name}.npz',wave=spec.wavelength_um[loc],edges=spec.edges_um[loc],flux=spec.flux_ujy[loc],error=spec.error_ujy[loc],model=pred,component=component,continuum=pred-component)
  table=pd.DataFrame(records)
  if len(table):table.to_csv(checkpoint,index=False);allrows.extend(records)
  print(f'[{i}/{len(sources)}] {source}: {len(records)} measured; {sum(v["accepted"] for v in records)} clean',flush=True)
 data=pd.DataFrame(allrows);data.to_csv(OUT/'independent_centroids.csv',index=False)
 print('Measured',len(data),'clean',data.accepted.sum(),flush=True)

if __name__=='__main__':measure()
