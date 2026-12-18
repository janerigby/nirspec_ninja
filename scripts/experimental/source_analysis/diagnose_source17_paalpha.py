#!/usr/bin/env python3
"""Show why saved full endpoint refits change source 17 Paalpha."""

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
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from extend_hydrogen_limits import restore_model

root=Path('/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/reports/paschen_selected_pp04')
s='2024-01-12_V01287001003_S200A2';export=root/'halpha_endpoint_refits'
out=export/'balmer_vs_balmer_paschen/source17_paalpha';out.mkdir(parents=True,exist_ok=True)
record=next(r for r in json.loads((root/'manifest.json').read_text())['sources'] if r['source']==s)
saved=json.loads((root/s/'fit_summary.json').read_text());cache=np.load(root/s/'fit_parameters.npz')
m,_=restore_model(root,s,record,saved,cache)
ep=np.load(export/s/'endpoint_parameters.npz');names=m.parameter_names
line=next(l for l in m.lines if l.name=='Paalpha')
models=[('Original best',ep['original_best'],'#222222'),('Hα_low refit',ep['Halpha_low_parameters'],'#2479b3'),('Hα_high refit',ep['Halpha_high_parameters'],'#d56617')]
left,right=3.04,3.34
edges=np.linspace(left,right,2001);fine=copy.copy(m);fine.edges=np.column_stack([edges[:-1],edges[1:]]);fine.x=fine.edges.mean(axis=1);fine.profile_cache={};fine.pah_cache={}
fig,axes=plt.subplots(3,3,figsize=(16,10),sharex=True,sharey='row',gridspec_kw={'height_ratios':[3,2,1.4]})
step=m.edges.ravel();good=m.good;d=np.where(good,m.f,np.nan);error=np.where(good,m.e,np.nan)
summary=[]
for col,(label,p,c) in enumerate(models):
 n=p[m.off:];shape=m.shape_values(n);z=m.config.redshift+n[0];offset=m.group_offsets(n)
 continuum=CubicSpline(m.knots,p[:m.nc],bc_type='natural')(fine.x)
 full=continuum.copy();pa=np.zeros_like(continuum);other=np.zeros_like(continuum);near=[]
 for feature,amplitude in zip(m.lines,p[m.nc:m.off]):
  for rest,w in zip(feature.wavelengths_um,m.component_weights(feature,shape)):
   center=shape.get(feature.center_parameter,rest*(1+z) if feature.frame=='rest' else rest)
   if feature.frame=='rest':center+=offset[feature.group]*np.interp(center,m.x,m.edges[:,1]-m.edges[:,0])
   if feature.profile=='gaussian':profile,_=fine.profile(center,n[m.width_index],feature.illumination)
   else:
    options=m.profile_options.get(feature.name,{})
    profile,_=fine.drude_profile(center,shape.get(feature.width_parameter,feature.width_um),n[m.width_index],feature.illumination,options.get('asymmetry',feature.asymmetry))
   contribution=amplitude*w*profile;full+=contribution
   if feature.name=='Paalpha':pa+=contribution;pa_center=center
   else:other+=contribution
   if left<center<right:near.append(dict(feature=feature.name,center_um=float(center),flux_1e17=float(amplitude*w)))
 prediction=m.predict(p);native_cont=m.B@p[:m.nc]
 ax=axes[0,col];ax.plot(step,np.repeat(d,2),color='.6',lw=1,label='Observed spectrum')
 ax.fill_between(step,np.repeat(d-error,2),np.repeat(d+error,2),color='.8',alpha=.4,label='±1σ per bin')
 ax.plot(fine.x,full,color=c,lw=2,label='Total model')
 ax.plot(fine.x,continuum,color=c,ls=':',lw=1.5,label='Continuum')
 ax.plot(fine.x,continuum+pa,color='#b62c4b',ls='--',lw=1.7,label='Paα + continuum')
 ax.plot(fine.x,continuum+other,color='#26834a',ls='-.',lw=1,label='Other lines + continuum')
 flux=p[names.index('Paalpha')]
 ax.set_title(f'{label}\nF(Paα) = {flux:.4f} × 10⁻¹⁷ erg s⁻¹ cm⁻²',fontsize=12)
 ax=axes[1,col];ax.plot(step,np.repeat(d-native_cont,2),color='.6',lw=1)
 ax.fill_between(step,np.repeat(d-native_cont-error,2),np.repeat(d-native_cont+error,2),color='.8',alpha=.4)
 ax.plot(fine.x,full-continuum,color=c,lw=2);ax.plot(fine.x,pa,color='#b62c4b',ls='--',lw=1.7);ax.plot(fine.x,other,color='#26834a',ls='-.');ax.axhline(0,c='.4',lw=.7)
 ax=axes[2,col];ax.plot(step,np.repeat(np.where(good,(m.f-prediction)/m.e,np.nan),2),color=c,lw=1)
 ax.axhline(0,c='.4',lw=.7);ax.set_xlabel('Observed wavelength [µm]')
 r=m.residual(p,m.f);rho=m.loss_function();cost=.5*np.sum(rho((r/m.config.robust_scale)**2)[0])*m.config.robust_scale**2
 loc=good&(m.x>=left)&(m.x<=right)
 local_r=(prediction[loc]-m.f[loc])/m.e[loc];scale=m.config.robust_scale
 local_cost=np.sum(2*scale**2*(np.sqrt(1+(local_r/scale)**2)-1))
 info=dict(label=label,flux_Paalpha_cgs=float(flux*1e-17),global_robust_cost=float(cost),
  local_robust_deviance=float(local_cost),redshift=float(z),Paalpha_center_um=float(pa_center),
  group=line.group,group_shift_bins=float(offset[line.group]),LSF_scale=float(n[m.width_index]),
  continuum_at_Paalpha_ujy=float(np.interp(pa_center,fine.x,continuum)),nearby_lines=near)
 summary.append(info)
 for ax in axes[:,col]:ax.set_xlim(left,right);ax.grid(alpha=.15)
axes[0,0].set_ylabel('fν [µJy]');axes[1,0].set_ylabel('fν − continuum [µJy]');axes[2,0].set_ylabel('(data − model) / σ')
axes[0,0].set_ylim(.575,.755)
axes[1,0].set_ylim(-.035,.145)
handles,labels=axes[0,0].get_legend_handles_labels()
fig.legend(handles,labels,fontsize=9,loc='lower center',ncol=3,frameon=False)
fig.suptitle(f'Source 17: Paα in three saved spectral solutions\n{s}',fontsize=15)
fig.tight_layout(rect=(0,.08,1,.94))
for ext in ['png','pdf']:fig.savefig(out/f'paalpha_spectral_solutions.{ext}',dpi=180)
(out/'diagnostics.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2));print(out)
