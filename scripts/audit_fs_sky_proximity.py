#!/usr/bin/env python3
"""Read-only audit of fixed-slit sky proximity; writes diagnostics to a NEW directory.

Compare each existing sky with a trial excluding its five source-facing rows
on each side. This screens for spatially extended line emission, without
changing extraction, human decisions, masks, or protected sky overrides.
Formal significances ignore resampling covariance and are screening statistics.
"""
import argparse
import hashlib
import html
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.signal import find_peaks
from nirspec_ninja.fixed_slit.source_extraction import smooth_source_background
from nirspec_ninja.subtract_background.fs_background import SlitPixels, spatial_pixel_mask


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def mean(data, err, good, rows):
    mask = good & np.isin(np.arange(len(data)), rows)[:, None]
    wt = np.where(mask, 1 / np.maximum(err, 1e-100)**2, 0)
    sw = wt.sum(axis=0)
    valid = (mask.sum(axis=0) >= 2) & (sw > 0)
    value = np.divide((np.where(mask, data, 0)*wt).sum(axis=0), sw,
                      out=np.full(data.shape[1], np.nan), where=valid)
    var = np.divide(1., sw, out=np.full_like(sw, np.nan), where=valid)
    return value, var


def line_measure(y, var, wave, k):
    """Five-bin line sum minus local linear continuum; include continuum variance."""
    n = len(y)
    line = np.arange(max(0,k-2), min(n,k+3))
    side = np.r_[np.arange(max(0,k-10),max(0,k-4)),np.arange(min(n,k+5),min(n,k+11))]
    line = line[np.isfinite(y[line]) & np.isfinite(var[line]) & (var[line]>0)]
    side = side[np.isfinite(y[side]) & np.isfinite(var[side]) & (var[side]>0)]
    if len(line)!=5 or len(side)<8 or not np.any(side<k) or not np.any(side>k):
        return np.nan,np.nan
    x = wave-wave[k]
    a = np.column_stack([np.ones(len(side)),x[side]])
    cov = np.linalg.pinv(a.T @ (a/var[side,None]))
    beta = cov @ (a.T @ (y[side]/var[side]))
    v = np.array([len(line),x[line].sum()])
    flux = y[line].sum()-v@beta
    error = np.sqrt(var[line].sum()+v@cov@v)
    return float(flux),float(flux/error)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('release',type=Path)
    ap.add_argument('--output',required=True,type=Path)
    args=ap.parse_args(); p=args.release; out=args.output
    out.mkdir(parents=True,exist_ok=False); (out/'plots').mkdir()
    watched = sorted(set([*p.glob('*.json'),*p.glob('*fit_masks.json'),*p.glob('reports/*'),
                           *p.glob('1D_spectra/*/*.csv'),*p.glob('1D_spectra/*/*.json'),
                           p/'REVIEW.html']))
    watched=[f for f in watched if f.is_file()]
    before={str(f):digest(f) for f in watched}
    overrides=json.loads((p/'source_background_overrides.json').read_text())
    catalog=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv').set_index('source_product_id')
    rows=json.loads((p/'run_summary.json').read_text()); results=[]; features=[]
    for r in rows:
        ident=Path(r['input']).stem
        meta=catalog.loc[ident]
        item=dict(source_product_id=ident,source=meta.source,human_review=meta.human_review,
                  protected=ident in overrides,rank=r['rank'])
        guard=r.get('background_guard',{}); sky=np.array(guard.get('background_rows',[]),int)
        f=p/str(meta.get('spectrum_2d',''))
        if not len(sky) or not f.is_file():
            item['audit_status']='joint_spatial_fit_no_sky_window' if r.get('component_index') else 'no_extracted_sky_or_s2d';results.append(item);continue
        center=guard.get('final_center_row',guard.get('initial_center_row'))
        far=[];near=[]
        for side in (sky[sky<center],sky[sky>center]):
            side=side[np.argsort(abs(side-center))]
            near.extend(side[:5]);far.extend(side[5:])
        item.update(sky_rows=','.join(map(str,sky)),trial_far_rows=','.join(map(str,sorted(far))),
                    n_sky=len(sky),n_far=len(far),nearest_sky_edge_rows=float(np.min(abs(sky-center))-.5),
                    guard_radius_rows=guard.get('final_radius_rows'))
        if len(far)<2 or len(near)<2:
            item['audit_status']='insufficient_far_sky';results.append(item);continue
        with fits.open(f) as h:
            sci=next(x for x in h if x.name=='SCI'); v=sci.header.get('EXTVER',1)
            d=np.array(sci.data,float);e=np.array(h['ERR',v].data,float);w=np.array(h['WAVELENGTH',v].data,float)
            dq=h['DQ',v].data if ('DQ',v) in h else None
            if ('WHT',v) in h: d[np.asarray(h['WHT',v].data)<=0]=np.nan
        good,excluded=spatial_pixel_mask(SlitPixels('',d,w,e,dq),5);good&=~excluded[:,None]
        wave=np.nanmedian(np.where(good,w,np.nan),axis=0)
        old,ov=mean(d,e,good,sky); distant,fv=mean(d,e,good,far);close,nv=mean(d,e,good,near)
        # Three central rows select line wavelengths independently of near sky.
        srcrows=np.arange(len(d))[abs(np.arange(len(d))-center)<=1.5]
        src,sv=mean(d,e,good,srcrows)
        source=src-distant; sourcevar=sv+fv
        diff=close-distant; diffvar=nv+fv
        high=source-median_filter(np.nan_to_num(source,nan=0),size=21,mode='nearest')
        sn=np.divide(high,np.sqrt(sourcevar),out=np.zeros_like(high),where=np.isfinite(sourcevar)&(sourcevar>0))
        peaks=find_peaks(sn,height=5,distance=5)[0]
        peaks=sorted(peaks,key=lambda k:sn[k],reverse=True)[:8]
        trials=[]
        for k in peaks:
            amp,ss=line_measure(source,sourcevar,wave,k)
            delta,ds=line_measure(diff,diffvar,wave,k)
            oldamp,os=line_measure(old,ov,wave,k)
            if not np.isfinite(ds) or not np.isfinite(ss):continue
            feature=dict(source_product_id=ident,wavelength_um=float(wave[k]),source_line_snr=ss,
                         near_minus_far_line_snr=ds,near_minus_far_line_sum=delta,
                         old_sky_line_snr=os,protected=item['protected'])
            features.append(feature);trials.append(feature)
        best=max(trials,key=lambda x:x['near_minus_far_line_snr'],default={})
        item.update(audit_status='compared',n_source_features=len(trials),
                    max_near_minus_far_snr=best.get('near_minus_far_line_snr'),
                    feature_um=best.get('wavelength_um'),source_line_snr=best.get('source_line_snr'))
        item['screen_flag']=bool(best and best['near_minus_far_line_snr']>=3 and best['source_line_snr']>=5)
        smoothold=smooth_source_background(wave,old,'PRISM',r.get('background_smoothing_um',.5))
        smoothfar=smooth_source_background(wave,distant,'PRISM',r.get('background_smoothing_um',.5))
        # Surface-brightness comparison only: never substitute for extracted flux.
        delta=smoothold-smoothfar
        if best:
            k=int(np.nanargmin(abs(wave-best['wavelength_um'])))
            effect,_=line_measure(delta,np.ones_like(delta),wave,k)
            srcamp,_=line_measure(source,sourcevar,wave,k)
            item['smoothed_sky_line_difference_over_central_source_line']=float(effect/srcamp) if srcamp>0 else np.nan
        band=(wave>=2.5)&(wave<=3.5)
        item['median_old_minus_far_sky_2p5_3p5_MJy_sr']=float(np.nanmedian(delta[band]))
        item['median_background_error_ratio_far_to_old']=float(np.nanmedian(np.sqrt(fv/ov)))
        fig,ax=plt.subplots(2,2,figsize=(13,8),gridspec_kw={'width_ratios':[2,1]})
        finite=d[np.isfinite(d)]; low,highlim=np.percentile(finite,[10,99])
        ax[0,0].imshow(d,origin='lower',aspect='auto',vmin=low,vmax=highlim,cmap='gray_r')
        for y in sky: ax[0,0].axhspan(y-.5,y+.5,color='limegreen',alpha=.16)
        for y in far: ax[0,0].axhspan(y-.5,y+.5,color='dodgerblue',alpha=.25)
        ax[0,0].axhline(center,color='red',ls='--');ax[0,0].set(xlabel='Dispersion pixel',ylabel='Spatial row',title='Existing sky: green; distant subset: blue')
        ax[1,0].plot(wave,close,label='Source-facing sky',lw=.8);ax[1,0].plot(wave,distant,label='Distant sky',lw=.8)
        ax[1,0].plot(wave,delta,label='Smoothed old − distant',lw=1)
        ax[1,0].set(xlabel='Wavelength [µm]',ylabel='MJy/sr');ax[1,0].legend(fontsize=8)
        if best:
            k=int(np.nanargmin(abs(wave-best['wavelength_um'])));cols=np.arange(max(0,k-2),min(len(wave),k+3))
            sides=np.r_[np.arange(max(0,k-10),max(0,k-4)),np.arange(min(len(wave),k+5),min(len(wave),k+11))]
            profile=np.nanmean(np.where(good[:,cols],d[:,cols],np.nan),axis=1)-np.nanmedian(np.where(good[:,sides],d[:,sides],np.nan),axis=1)
            ax[0,1].plot(profile,np.arange(len(d)),'.-');ax[0,1].axhline(center,color='red',ls='--')
            for y in sky:ax[0,1].axhspan(y-.5,y+.5,color='limegreen',alpha=.15)
            ax[0,1].set(title=f"Line profile: {wave[k]:.3f} µm",xlabel='Line − local continuum [MJy/sr]',ylabel='Spatial row')
            sel=(np.arange(len(wave))>=k-12)&(np.arange(len(wave))<=k+12)
            ax[1,1].errorbar(wave[sel],diff[sel],yerr=np.sqrt(diffvar[sel]),fmt='.-',ms=3)
            ax[1,1].set(title=f"Near − far: {best['near_minus_far_line_snr']:.1f}σ",xlabel='Wavelength [µm]',ylabel='MJy/sr')
        else:
            ax[0,1].text(.1,.5,'No qualifying source line');ax[1,1].axis('off')
        fig.suptitle(f"{meta.source} | {meta.human_review} | {'PROTECTED' if item['protected'] else 'automatic sky'}",fontsize=11)
        fig.tight_layout();fig.savefig(out/'plots'/f'{ident}.png',dpi=110);plt.close(fig)
        results.append(item)
    df=pd.DataFrame(results);df.to_csv(out/'sources.csv',index=False);pd.DataFrame(features).to_csv(out/'features.csv',index=False)
    missing=[f for f in before if not Path(f).exists()]
    changed=[f for f,h in before.items() if Path(f).exists() and digest(Path(f))!=h]
    manifest=dict(release=str(p),protected_overrides=list(overrides),input_sha256=before,
                  changed_inputs=changed,missing_inputs=missing,script_sha256=digest(Path(__file__)))
    (out/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    assert not changed,changed
    compared=df[df.audit_status=='compared'].sort_values('max_near_minus_far_snr',ascending=False)
    body=['<!doctype html><meta charset="utf-8"><title>Sky proximity audit</title><style>body{font:16px sans-serif;max-width:1450px;margin:auto}img{width:100%}</style>',
          '<h1>Sky proximity audit — diagnostic trials only</h1>',
          '<p>All released spectra, ratings, masks, and override windows are unchanged. Blue rows show a hypothetical subset after removing five source-facing sky rows per side. A line-coincident near–far excess can also arise from another source or detector structure. Formal σ ignores pixel covariance and multiple trials. Distant sky is not established as clean.</p>']
    for _,x in compared.iterrows():
        body.append(f'<h2>{html.escape(x.source)} — {"SCREEN FLAG" if x.screen_flag else "screen negative"}{"; protected" if x.protected else ""}</h2><img loading="lazy" src="plots/{x.source_product_id}.png">')
    (out/'REVIEW.html').write_text('\n'.join(body))
    print(df.groupby(['audit_status','protected']).size().to_string());print('\nFLAGS');print(df[df.screen_flag==True][['source','human_review','protected','max_near_minus_far_snr','feature_um']].to_string(index=False))


if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        main()
