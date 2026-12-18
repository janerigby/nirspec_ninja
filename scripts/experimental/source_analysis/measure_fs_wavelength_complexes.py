#!/usr/bin/env python3
"""Independent local centroids for resolved/modeled optical complexes.

Hbeta and [O III] share a local wavelength shift with independent amplitudes;
Halpha/[N II]/[S II] share a local shift with four independent amplitudes.
No NII/Halpha or SII ratio prior is imposed. Each complex counts once.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import sys,json,os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[key]='1'
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import cholesky,solve_triangular
from nirspec_ninja.line_fitting import Spectrum
from nirspec_ninja.line_fitting.profiles import gaussian_probability,probability_to_ujy
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse
from assess_fs_wavelengths import ROOT,OUT
COMPLEXES=[('Hbeta_OIII',.500824,[([.4862683],[1]),([.4960295,.500824],[.33189,1])]),
 ('Halpha_NII_SII',.656461,[([.656461],[1]),([.654985,.658528],[1,3.071]),([.671829],[1]),([.673267],[1])])]

def fit(spec,response,name,ref,groups,z,degree=1,rho=.6):
 exp=ref*(1+z)
 if exp<.68 or exp>5.22:return
 binwidth=np.interp(exp,spec.wavelength_um,np.diff(spec.edges_um,axis=1).ravel());fwhm=2.35482*response.kernel(exp,1)[0]
 allrest=np.concatenate([g[0] for g in groups]);lo=allrest.min()*(1+z)-3*fwhm;hi=allrest.max()*(1+z)+3*fwhm
 if exp<.68 or exp>5.22:return
 idx=np.flatnonzero(spec.usable&(spec.wavelength_um>=lo)&(spec.wavelength_um<=hi))
 if len(idx)<len(groups)+degree+6:return
 x=spec.wavelength_um[idx];edges=spec.edges_um[idx];y=spec.flux_ujy[idx];e=spec.error_ujy[idx];u=(x-exp)/(hi-lo)
 L=cholesky(rho**abs(idx[:,None]-idx[None,:])*e[:,None]*e[None,:],lower=True)
 ng=len(groups)
 def design(shift,width):
  center=exp+shift*binwidth
  cols=[]
  for rest,w in groups:
   w=np.array(w)/sum(w)
   cols.append(sum(a*probability_to_ujy(edges,gaussian_probability(edges,b/ref*center,response.kernel(b/ref*center,width))) for b,a in zip(rest,w)))
  return np.column_stack(cols)
 def predict(p):return design(p[ng],p[ng+1])@p[:ng]+np.polynomial.polynomial.polyval(u,p[ng+2:])
 def fun(p):return solve_triangular(L,predict(p)-y,lower=True,check_finite=False)
 bound=max(3,.025*ref/binwidth);npar=ng+2+degree+1
 lower=np.r_[np.zeros(ng),-bound,.5,np.full(degree+1,-np.inf)];upper=np.r_[np.full(ng,np.inf),bound,2.5,np.full(degree+1,np.inf)]
 amp=max((y.max()-np.median(y))/max(design(0,1).max(),1e-5),.001)
 fits=[]
 for seed in [0,-1.5,1.5]:
  p=np.r_[np.full(ng,amp),seed,1,np.median(y),np.zeros(degree)]
  opt=least_squares(fun,p,bounds=(lower,upper),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
  if opt.success:fits.append(opt)
 if not fits:return
 opt=min(fits,key=lambda f:f.cost);p=opt.x;chi=2*opt.cost;dof=len(y)-npar
 cov=np.linalg.pinv(opt.jac.T@opt.jac,rcond=1e-12)*max(chi/max(dof,1),1);sd=np.sqrt(np.maximum(np.diag(cov),0))
 covamp=cov[:ng,:ng];flux=p[:ng].sum();sigma=np.sqrt(covamp.sum());center=exp+p[ng]*binwidth
 coverage=min(sum(wi*gaussian_probability(spec.edges_um,rr/ref*center,response.kernel(rr/ref*center,p[ng+1]))[spec.usable].sum() for rr,wi in zip(rest,np.array(w)/sum(w))) for rest,w in groups)
 record=dict(feature=name,reference_rest_um=ref,center_um=center,center_sd_um=sd[ng]*binwidth,native_bin_um=binwidth,
  center_sd_bins=sd[ng],seed_expected_um=exp,shift_from_seed_bins=p[ng],search_bound_bins=bound,flux_cgs=flux*1e-17,flux_sd_cgs=sigma*1e-17,
  snr=flux/max(sigma,1e-30),width_scale=p[ng+1],coverage=coverage,chi2=chi,dof=dof,reduced_chi2=chi/max(dof,1),
  rms_residual_sigma=np.sqrt(np.mean(((predict(p)-y)/e)**2)),n_bins=len(idx),fwhm_um=fwhm*p[ng+1],rho=rho,degree=degree,
  ambiguous_minimum=any(abs(f.x[ng]-p[ng])>.5 and 2*(f.cost-opt.cost)<9 for f in fits),center_at_search_bound=abs(p[ng])>bound-.1,width_at_bound=p[ng+1]<.52 or p[ng+1]>2.48)
 line=design(p[ng],p[ng+1])@p[:ng];data=dict(wave=x,edges=edges,flux=y,error=e,model=predict(p),component=line,continuum=predict(p)-line)
 return record,data

def main():
 catalog=pd.read_csv(OUT/'screened_catalog.csv');dec=json.loads((ROOT/'metadata/redshift_review_decisions.json').read_text())['decisions'];records=[]
 for row in catalog.to_dict('records'):
  s=row['source'];previous=ROOT/'reports/paschen_selected_pp04'/s
  if not (previous/'fit_summary.json').exists():continue
  saved=json.loads((previous/'fit_summary.json').read_text());z=saved['redshift']
  spec=Spectrum.from_csv(ROOT/row['spectrum_1d'],wavelength_range=(.65,5.3),exclusions=[v[:2] for v in saved['metadata'].get('exclusions_um',[])])
  response=NIRSpecPrismResponse(s.split('_')[2]);believable=dec.get(row['source_product_id'],{}).get('believable_redshift') is True
  for name,ref,groups in COMPLEXES:
   a=fit(spec,response,name,ref,groups,z)
   if not a:continue
   rec,detail=a
   alt=fit(spec,response,name,ref,groups,z,degree=2) if rec['snr']>4 else None
   delta=alt[0]['center_um']-rec['center_um'] if alt else 0.
   rec['center_sd_effective_um']=np.hypot(rec['center_sd_um'],delta);rec['continuum_shift_bins']=delta/rec['native_bin_um']
   rec.update(source=s,believable_redshift=believable,slit=s.split('_')[2],ra_deg=row['ra_deg'],dec_deg=row['dec_deg'],seed_redshift=z,blend_neighbors='explicitly modeled complex',human_line_rejection=False)
   flags=[]
   if rec['snr']<=5:flags.append('snr<=5')
   if rec['coverage']<.9:flags.append('coverage<.9')
   if rec['center_sd_effective_um']/rec['native_bin_um']>.35:flags.append('centroid_error>.35bin')
   if rec['rms_residual_sigma']>2:flags.append('local_residual_rms>2')
   for key in ['center_at_search_bound','width_at_bound','ambiguous_minimum']:
    if rec[key]:flags.append(key)
   if abs(rec['continuum_shift_bins'])>.25:flags.append('continuum_sensitivity')
   if not believable:flags.append('redshift_not_human_accepted')
   rec['flags']=';'.join(flags);rec['accepted']=not flags;records.append(rec)
   if rec['snr']>5:np.savez_compressed(OUT/'per_source'/f'{s}__{name}.npz',**detail)
 pd.DataFrame(records).to_csv(OUT/'complex_centroids.csv',index=False)
 print('Complexes',len(records),'accepted',sum(r['accepted'] for r in records),flush=True)

if __name__=='__main__':main()
