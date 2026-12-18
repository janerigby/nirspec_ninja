#!/usr/bin/env python3
"""Render unchanged saved source-17 solutions and audit wavelength parameters."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import copy,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from extend_hydrogen_limits import restore_model
root=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/reports/paschen_selected_pp04')
s='2024-01-12_V01287001003_S200A2';r=root/'halpha_endpoint_refits'
out=r/'balmer_vs_balmer_paschen/source17_paalpha';out.mkdir(parents=True,exist_ok=True)
record=next(a for a in json.loads((root/'manifest.json').read_text())['sources'] if a['source']==s)
saved=json.loads((root/s/'fit_summary.json').read_text());cache=np.load(root/s/'fit_parameters.npz')
m,_=restore_model(root,s,record,saved,cache);ep=np.load(r/s/'endpoint_parameters.npz')
models=[('Original best',ep['original_best'],'#222222'),('Hα_low refit',ep['Halpha_low_parameters'],'#2479b3'),('Hα_high refit',ep['Halpha_high_parameters'],'#d56617')]
bands=[(.65,1.45),(1.45,3.0),(3.0,5.3)]
native={'wavelength_um':m.x,'flux_ujy':m.f,'error_ujy':m.e,'used':m.good};audit=[];centers=[];costs=[];fine_models={}
edges=np.linspace(.65,5.3,26001);fine=copy.copy(m);fine.edges=np.column_stack([edges[:-1],edges[1:]]);fine.x=fine.edges.mean(axis=1);fine.profile_cache={};fine.pah_cache={}
for label,p,color in models:
 n=p[m.off:];z=m.config.redshift+n[0];shape=m.shape_values(n);offset=m.group_offsets(n)
 cont=CubicSpline(m.knots,p[:m.nc],bc_type='natural')(fine.x);full=cont.copy()
 for feature,amp in zip(m.lines,p[m.nc:m.off]):
  for j,(rest,w) in enumerate(zip(feature.wavelengths_um,m.component_weights(feature,shape))):
   unshifted=rest*(1+z) if feature.frame=='rest' else rest
   center=shape.get(feature.center_parameter,unshifted)
   if feature.frame=='rest':center+=offset[feature.group]*np.interp(center,m.x,m.edges[:,1]-m.edges[:,0])
   centers.append(dict(solution=label,feature=feature.name,component=j,group=feature.group,rest_um=rest,unshifted_observed_um=unshifted,center_um=center,offset_um=center-unshifted,flux_cgs=amp*w*1e-17))
   if feature.profile=='gaussian':pr,_=fine.profile(center,n[m.width_index],feature.illumination)
   else:
    options=m.profile_options.get(feature.name,{})
    pr,_=fine.drude_profile(center,shape.get(feature.width_parameter,feature.width_um),n[m.width_index],feature.illumination,options.get('asymmetry',feature.asymmetry))
   full+=amp*w*pr
 prediction=m.predict(p);native[label+'_model_ujy']=prediction;native[label+'_residual_sigma']=(m.f-prediction)/m.e
 fine_models[label]=(full,cont)
 a=dict(solution=label,catalog_redshift=m.config.redshift,fitted_redshift=z,delta_z=n[0],redshift_lower=m.config.redshift-m.config.redshift_half_range,redshift_upper=m.config.redshift+m.config.redshift_half_range,LSF_scale=n[m.width_index])
 a.update({f'shift_{g}_bins':v for g,v in offset.items()});audit.append(a)
 residual=m.residual(p,m.f);scale=m.config.robust_scale;rho=m.loss_function()((residual/scale)**2)[0]*scale**2
 for lo,hi in bands:
  use=(m.x[m.good]>=lo)&(m.x[m.good]<(hi if hi<5.3 else hi+1e-9))
  costs.append(dict(solution=label,range_um=f'{lo}-{hi}',robust_deviance=float(rho[:m.good.sum()][use].sum())))
 costs.append(dict(solution=label,range_um='priors',robust_deviance=float(rho[m.good.sum():].sum())))
 pd.DataFrame({'wavelength_um':fine.x,'model_ujy':full,'continuum_ujy':cont}).to_csv(out/(label.replace(' ','_').replace('α','alpha')+'_oversampled.csv'),index=False)
pd.DataFrame(native).to_csv(out/'full_native_models.csv',index=False);pd.DataFrame(audit).to_csv(out/'wavelength_parameters.csv',index=False)
pd.DataFrame(centers).to_csv(out/'line_centers.csv',index=False);pd.DataFrame(costs).to_csv(out/'objective_by_band.csv',index=False)
plt.rcParams.update({'font.size':10})
step=m.edges.ravel();observed=np.repeat(np.where(m.good,m.f,np.nan),2);err=np.repeat(np.where(m.good,m.e,np.nan),2)
fig,axes=plt.subplots(3,1,figsize=(17,10),sharex=True,sharey=True)
for ax,(label,p,color),a in zip(axes,models,audit):
 full,cont=fine_models[label]
 ax.plot(step,observed,c='.65',lw=.7,label='Spectrum');ax.fill_between(step,observed-err,observed+err,color='.8',alpha=.3)
 ax.plot(fine.x,full,c=color,lw=1.2,label='Saved full model');ax.plot(fine.x,cont,c=color,ls=':',lw=1,label='Continuum')
 ax.set_title(f"{label}: z = {a['fitted_redshift']:.6f}",loc='left');ax.set_ylabel('fν [µJy]');ax.grid(alpha=.15)
axes[0].legend(loc='upper left',ncol=3);axes[-1].set(xlim=(.65,5.3),xlabel='Observed wavelength [µm]')
fig.suptitle('Source 17: full spectral range — three unchanged saved fits\n'+s,fontsize=15)
fig.tight_layout(rect=(0,0,1,.95))
for ext in ['png','pdf']:fig.savefig(out/f'full_spectrum_overview.{ext}',dpi=170)
plt.close(fig)
fig,axes=plt.subplots(6,3,figsize=(18,15),gridspec_kw={'height_ratios':[3,1.3]*3})
for i,(lo,hi) in enumerate(bands):
 loc=m.good&(m.x>=lo)&(m.x<=hi)
 allvals=[m.f[loc]-m.e[loc],m.f[loc]+m.e[loc]]+[v[0][(fine.x>=lo)&(fine.x<=hi)] for v in fine_models.values()]
 ymin=min(np.min(v) for v in allvals);ymax=max(np.max(v) for v in allvals);pad=.08*(ymax-ymin)
 residual_vals=[native[label+'_residual_sigma'][loc] for label,_,_ in models];rlo=min(np.min(v) for v in residual_vals);rhi=max(np.max(v) for v in residual_vals)
 for j,(label,p,color) in enumerate(models):
  ax,rx=axes[2*i,j],axes[2*i+1,j];full,cont=fine_models[label]
  ax.plot(step,observed,c='.6',lw=.8,label='Spectrum');ax.fill_between(step,observed-err,observed+err,color='.8',alpha=.3)
  ax.plot(fine.x,full,c=color,lw=1.3,label='Total model');ax.plot(fine.x,cont,c=color,ls=':',lw=1,label='Continuum')
  for feature,lab in [('Hepsilon','Hε'),('Hdelta','Hδ'),('Hbeta','Hβ'),('Halpha_NII_total','Hα+[N II]'),('Padelta','Paδ'),('Pabeta','Paβ'),('Paalpha','Paα')]:
   selected=[v for v in centers if v['solution']==label and v['feature']==feature]
   if not selected:continue
   center=selected[1 if feature=='Halpha_NII_total' else 0]['center_um']
   if lo<center<hi:
    ax.axvline(center,c=color,lw=.6,alpha=.35)
    ax.text(center,ymax+pad*.25,lab,rotation=90,va='top',ha='right',fontsize=8,color=color)
  ax.set(ylim=(ymin-pad,ymax+pad));ax.tick_params(labelbottom=False)
  if i==0:ax.set_title(label,fontsize=13)
  rx.plot(step,np.repeat(np.where(m.good,native[label+'_residual_sigma'],np.nan),2),c=color,lw=.8);rx.axhline(0,c='.4',lw=.7)
  rx.set(ylim=(rlo-1,rhi+1),xlabel='Observed wavelength [µm]')
  for axis in [ax,rx]:axis.set_xlim(lo,hi);axis.grid(alpha=.15)
  if j==0:ax.set_ylabel('fν [µJy]');rx.set_ylabel('(data−model)/σ')
fig.suptitle('Source 17: full coverage in three consecutive wavelength intervals\nVertical guides mark each solution’s predicted hydrogen-line positions',fontsize=15)
fig.tight_layout(rect=(0,0,1,.95))
for ext in ['png','pdf']:fig.savefig(out/f'full_spectrum_details.{ext}',dpi=170)
plt.close(fig)
settings=dict(catalog_redshift=m.config.redshift,redshift_half_range=m.config.redshift_half_range,anchor_group=m.anchor_group,wavelength_prior_bins=m.config.wavelength_prior_bins,wavelength_bound_bins=m.config.wavelength_bound_bins,loss=m.loss,robust_scale=m.config.robust_scale,formula='center = rest_wave * (1 + catalog_z + delta_z) + shift_group_bins * native_bin_width_at_unshifted_center',redshift_prior='Hard bounds only; no Gaussian redshift prior in residual',offset_prior='Independent zero-centered Gaussian per free line group, sigma=0.25 native bin',note='Saved spectral parameter vectors were not changed; this is a diagnostic render, not a refit.')
(out/'wavelength_assumptions.json').write_text(json.dumps(settings,indent=2)+'\n')
print(pd.DataFrame(audit).to_string(index=False));print(pd.DataFrame(costs).to_string(index=False));print(json.dumps(settings,indent=2));print('metadata keys:',list(saved['metadata']))
