#!/usr/bin/env python3
"""Render saved Halpha+[NII] fits with individual line contributions; no refit."""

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
from scipy.interpolate import CubicSpline
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from extend_hydrogen_limits import restore_model


def render(root,record):
    folder=root/record['source'];saved=json.loads((folder/'fit_summary.json').read_text())
    cache=np.load(folder/'fit_parameters.npz');model,_=restore_model(root,record['source'],record,saved,cache)
    diagnostic=np.load(folder/'nii_diagnostic_parameters.npz');p=diagnostic['constrained']
    np.testing.assert_allclose(p,cache['best'])
    native=pd.read_csv(folder/'nii_diagnostic_models.csv')
    np.testing.assert_allclose(model.predict(p),native.constrained_model_ujy,rtol=1e-7,atol=1e-10)
    line=next(l for l in model.lines if l.name=='Halpha_NII_total');n=p[model.off:]
    centers=np.array(line.wavelengths_um)*(1+model.config.redshift+n[0])
    centers+=model.group_offsets(n)[line.group]*np.interp(centers,model.x,np.diff(model.edges,axis=1).ravel())
    sigmas=[model.response.kernel(c,n[model.width_index])[0] for c in centers]
    padding=3*max(sigmas)+np.max(np.interp(centers,model.x,np.diff(model.edges,axis=1).ravel()))
    sii=next(l for l in model.lines if l.name=='SII_total')
    sii_centers=np.array(sii.wavelengths_um)*(1+model.config.redshift+n[0])
    sii_centers+=model.group_offsets(n)[sii.group]*np.interp(sii_centers,model.x,np.diff(model.edges,axis=1).ravel())
    left,right=centers.min()-padding,max(centers.max(),sii_centers.max())+padding
    edges=np.linspace(left,right,1601);fine=copy.copy(model)
    fine.edges=np.column_stack([edges[:-1],edges[1:]]);fine.x=fine.edges.mean(axis=1);fine.profile_cache={};fine.pah_cache={}
    continuum=CubicSpline(model.knots,p[:model.nc],bc_type='natural')(fine.x)
    flux=p[model.parameter_names.index(line.name)];weights=model.component_weights(line,model.shape_values(n))
    components=[flux*w*fine.profile(c,n[model.width_index],line.illumination)[0] for c,w in zip(centers,weights)]
    summed=np.sum(components,axis=0)
    # Evaluate every saved feature, with shifts still expressed in native bins.
    full=continuum.copy();display_components=[];other_wings=np.zeros_like(continuum)
    for feature,amplitude in zip(model.lines,p[model.nc:model.off]):
        for rest,w in zip(feature.wavelengths_um,model.component_weights(feature,model.shape_values(n))):
            shape=model.shape_values(n)
            c=shape.get(feature.center_parameter,rest*(1+model.config.redshift+n[0]) if feature.frame=='rest' else rest)
            if feature.frame=='rest':c+=model.group_offsets(n)[feature.group]*np.interp(c,model.x,np.diff(model.edges,axis=1).ravel())
            if feature.profile=='gaussian':profile,_=fine.profile(c,n[model.width_index],feature.illumination)
            else:profile,_=fine.drude_profile(c,shape.get(feature.width_parameter,feature.width_um),n[model.width_index],feature.illumination,feature.asymmetry)
            contribution=amplitude*w*profile
            full+=contribution
            if left<=c<=right:
                if feature.name=='Halpha_NII_total':label='Hα' if abs(rest-.656461)<1e-6 else ('[N II] λ6548' if rest<.656461 else '[N II] λ6583')
                elif feature.name=='SII_total':label='[S II] λ6716' if rest<.672 else '[S II] λ6731'
                else:label=f'{feature.label or feature.name} ({rest*1e4:.0f} Å)'
                display_components.append((label,contribution))
            else:other_wings+=contribution
    fig=Figure(figsize=(11,8));FigureCanvasAgg(fig)
    ax,rx=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[4,1]})
    step=model.edges.ravel();data=np.repeat(np.where(model.good,model.f,np.nan),2)
    ax.plot(step,data,color='.3',lw=1,label='Spectrum')
    ax.fill_between(step,data-np.repeat(model.e,2),data+np.repeat(model.e,2),color='.7',alpha=.25)
    ax.plot(fine.x,full,color='black',lw=2,label='Total best fit (PP04 range)',zorder=5)
    ax.plot(step,np.repeat(native.unrestricted_model_ujy,2),color='#2469a3',ls='--',label='Broader diagnostic (bin averages)')
    ax.plot(fine.x,continuum,color='.45',ls=':',label='Continuum')
    ax.set_title(record['source']+'\n'+f"Global linewidth scale s={n[model.width_index]:.3f}",fontsize=14)
    for i,(label,component) in enumerate(display_components):
        color=('#008000' if label.startswith('[N II]') else
               '#0000ff' if label.startswith('[S II]') else
               '#ff0000' if label=='Hα' else
               '#e69f00' if label.startswith('[O I]') else '#7f7f7f')
        ax.plot(fine.x,continuum+component,label=label+' + continuum',lw=1.4,color=color)
    if np.any(other_wings):ax.plot(fine.x,continuum+other_wings,label='Other wings + continuum',ls=':',color='.5')
    np.testing.assert_allclose(sum((v for _,v in display_components),other_wings.copy()),full-continuum,atol=1e-12)
    ax.legend(fontsize=10,loc='upper left',bbox_to_anchor=(1.01,1))
    ax.tick_params(labelsize=12)
    ax.set_ylabel('fν (µJy)',fontsize=13)
    for prediction,color,style in [(native.constrained_model_ujy,'#b63235','-'),(native.unrestricted_model_ujy,'#2469a3','--')]:
        rx.plot(step,np.repeat(np.where(model.good,(model.f-prediction)/model.e,np.nan),2),color=color,ls=style)
    rx.axhline(0,color='.4',lw=.6);rx.set(xlabel='Observed wavelength (µm)',ylabel='Δf / ERR',xlim=(left,right))
    rx.tick_params(labelsize=12);rx.xaxis.label.set_size(13)
    local=model.good&(model.x>=left)&(model.x<=right)
    low,high=np.nanpercentile(model.f[local],[0,100]);span=max(high-low,.01)
    ax.set_ylim(low-.15*span,max(high,np.max(full))+.35*span)
    fig.tight_layout();fig.savefig(folder/'nii_profile_check.png',dpi=160,bbox_inches='tight')

if __name__=='__main__':
    root=Path(sys.argv[1]);manifest=json.loads((root/'manifest.json').read_text())
    for record in manifest['sources']:render(root,record)
