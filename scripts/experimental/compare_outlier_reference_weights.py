"""Controlled outlier-reference tests; final science resampling always uses IVM.

Real sources use frozen apertures/background rows from the CAL source sample.
Sky-line injections are noise-free additions with original ERR held fixed; they
measure rejection induced by a source, not absolute photometric calibration.
No production defaults or original inputs are changed.
"""
import argparse
from contextlib import ExitStack
import copy
import gc
import hashlib
import json
import logging
from pathlib import Path
import warnings
import numpy as np
from astropy.io import fits
from stdatamodels.jwst import datamodels as dm
from stdatamodels.jwst.datamodels import dqflags
from jwst.datamodels import ModelContainer, ModelLibrary, SourceModelContainer
from jwst.resample.resample_spec import ResampleSpec
from jwst.lib.wcs_utils import get_wavelengths
from jwst.outlier_detection.utils import median_with_resampling, flag_crs_in_models_with_resampling
from nirspec_ninja.fixed_slit.cal_artifacts import apply_cal_artifacts, json_safe
from nirspec_ninja.fixed_slit.source_cal import _load_cal_models
from nirspec_ninja.fixed_slit.source_extraction import smooth_source_background
from nirspec_ninja.subtract_background.fs_background import SlitPixels, spatial_pixel_mask

POLICIES={'default_ivm':('ivm',.7),'ivm_no_cutoff':('ivm',0.),'exptime':('exptime',.7)}
GOOD='~DO_NOT_USE+NON_SCIENCE+UNRELIABLE_FLAT+SATURATED+DEAD+HOT'
BAD=sum(dqflags.pixel[name] for name in ['DO_NOT_USE','NON_SCIENCE','UNRELIABLE_FLAT','SATURATED','DEAD','HOT'])


def clone(models):
    return ModelContainer([m.copy() for m in models])


def resample(models):
    r=ResampleSpec(models,good_bits=GOOD,blendheaders=False,weight_type='ivm',pixfrac=1.,
        kernel='square',fillval='NAN',enable_ctx=True,enable_var=True,compute_err='from_var').resample_many_to_one()
    r.wavelength=get_wavelengths(r)
    return r


def reject(models,policy):
    weight,maskpt=POLICIES[policy]
    r=ResampleSpec(models,good_bits=GOOD,blendheaders=False,weight_type=weight,pixfrac=1.,
        kernel='square',fillval='NAN',enable_ctx=False,enable_var=False,compute_err='driz_err')
    median,wcs,error=median_with_resampling(ModelLibrary(models,on_disk=False),r,maskpt,return_error=True)
    before=[m.dq.copy() for m in models]
    flag_crs_in_models_with_resampling(models,median,wcs,5.,4.,1.2,.7,0.,median_err=error)
    new=[((m.dq&1)!=0)&((b&1)==0) for m,b in zip(models,before)]
    return median,wcs,error,new


def frozen_spectrum(model,geometry,excluded,smoothing):
    data,err=np.asarray(model.data,float),np.asarray(model.err,float)
    low=np.asarray(geometry['lower_rows'],float);high=np.asarray(geometry['upper_rows'],float)
    rows=np.arange(data.shape[0])[:,None]
    aperture=np.maximum(0.,np.minimum(rows+.5,high)-np.maximum(rows-.5,low))
    aperture=np.nan_to_num(aperture,nan=0.)
    source=aperture>0
    good=np.isfinite(data)&np.isfinite(model.wavelength)&np.isfinite(err)&(err>0)&(model.wht>0)&~excluded[:,None]
    background=np.zeros(data.shape[0],bool);background[geometry['background_rows']]=True
    bg=good&background[:,None];n=bg.sum(axis=0)
    ivar=np.divide(1.,err**2,out=np.zeros_like(err),where=bg)
    weights=ivar.sum(axis=0)
    raw=np.divide((np.where(bg,data,0.)*ivar).sum(axis=0),weights,out=np.full(data.shape[1],np.nan),where=(n>=2)&(weights>0))
    wave=np.nanmedian(np.where(good&source,np.asarray(model.wavelength,float),np.nan),axis=0)
    smooth=smooth_source_background(wave,raw,'PRISM',smoothing)
    sw=aperture*good;area=sw.sum(axis=0)
    flux=(sw*np.where(good,data,0.)).sum(axis=0)-area*smooth
    variance=(sw**2*np.where(good,err**2,0.)).sum(axis=0)+np.divide(area**2,weights,out=np.full_like(area,np.nan),where=weights>0)
    complete=(source.sum(axis=0)>0)&((source&good).sum(axis=0)==source.sum(axis=0))&(n>=2)&np.isfinite(flux)
    return wave,np.where(complete,flux,np.nan),np.where(complete,np.sqrt(variance),np.nan)


def coverage(median,wcs,baseline):
    yy,xx=np.indices(median.shape);wave=np.asarray(wcs(xx,yy)[2])
    if median.shape!=baseline.data.shape:raise ValueError('Reference and baseline grids differ')
    valid=np.isfinite(baseline.data)&(baseline.wht>0)
    answer={}
    for name,lo,hi in [('blue',.6,3.),('red',4.,5.3)]:
        eligible=valid&(wave>=lo)&(wave<=hi);n=int(eligible.sum())
        finite=int((eligible&np.isfinite(median)).sum())
        answer[name]=dict(eligible=n,finite=finite,fraction=finite/n if n else None)
    return answer


def load_group(cal,group,stack):
    all_models,_=_load_cal_models([Path(cal)],stack,None)
    lookup={m.meta.filename:m for m in all_models}
    names=[m['exposure'] for m in group['members']]
    models=ModelContainer([lookup[name].copy() for name in names])
    assert len(models)==len(names)
    stack.callback(models.close)
    return models


def save_json(path,value):path.write_text(json.dumps(json_safe(value),indent=2,allow_nan=False)+'\n')


def run_real(args,results):
    rows=json.loads((args.sample/'cal_run_summary.json').read_text())
    for row in rows:
        rank=row['rank']
        if args.ranks and rank not in args.ranks:continue
        if not row.get('manifest'):continue
        d=json.loads(Path(row['manifest']).read_text());group=next((g for g in d['groups'] if g['selected']),None)
        if group is None or len(group['members'])<3:continue
        with ExitStack() as stack:
            base=load_group(row['cal'],group,stack);artifacts=apply_cal_artifacts(list(base))
            baseline=resample(base);stack.callback(baseline.close)
            with dm.open(group['fits']) as saved:
                np.testing.assert_array_equal(baseline.data,saved.data)
            geometry=None
            if group['extraction']['status']=='ok':
                csv=Path(group['extraction']['output']);geometry=json.loads(csv.with_name(csv.stem+'_aperture.json').read_text())
                slit=SlitPixels(base[0].name,baseline.data,baseline.wavelength,baseline.err,None)
                _,excluded=spatial_pixel_mask(slit,d['settings']['clip_nan'])
                wave,bflux,berr=frozen_spectrum(baseline,geometry,excluded,d['settings']['prism_smoothing_um'])
            for policy in POLICIES:
                key=f'real_{rank}_{policy}'
                if key in results:continue
                models=clone(base)
                median,wcs,referr,new=reject(models,policy)
                final=resample(models)
                record=dict(kind='real',rank=rank,policy=policy,exposures=len(models),
                    cal_detector_added=artifacts.get('newly_flagged_samples',0),
                    added_rejections=sum(int(f.sum()) for f in new),coverage=coverage(median,wcs,baseline))
                np.savez_compressed(args.output/(key+'_reference.npz'),median=median,error=referr,
                                    wavelength=np.asarray(wcs(*np.indices(median.shape)[::-1])[2]))
                if geometry:
                    x,flux,error=frozen_spectrum(final,geometry,excluded,d['settings']['prism_smoothing_um'])
                    both=np.isfinite(wave)&np.isfinite(x)
                    assert np.allclose(wave[both],x[both])
                    common=np.isfinite(bflux)&np.isfinite(flux)&np.isfinite(berr)&(berr>0)
                    lost=np.isfinite(bflux)&~np.isfinite(flux)
                    delta=np.divide(flux-bflux,berr,out=np.full_like(flux,np.nan),where=common)
                    record['spectrum']=dict(common_bins=int(common.sum()),lost_bins=int(lost.sum()),
                        changed_over_3_formal_errors=int((abs(delta[common])>3).sum()),
                        median_fractional_change=float(np.nanmedian((flux[common]-bflux[common])/np.maximum(abs(bflux[common]),1e-12))),
                        error_increases_over_10_percent=int((error[common]>1.1*berr[common]).sum()))
                    np.savez_compressed(args.output/(key+'_spectra.npz'),wave=wave,baseline=bflux,baseline_error=berr,
                        flux=flux,error=error,common=common,lost=lost,delta_in_formal_errors=delta)
                # Native masks permit direct policy-to-policy comparison.
                np.savez_compressed(args.output/(key+'_flags.npz'),**{f'e{i}':f for i,f in enumerate(new)})
                results[key]=record;save_json(args.output/'results.json',results)
                print(key,record['coverage']['red'],record.get('spectrum'),flush=True)
                final.close();models.close();gc.collect()


def run_known(args,results):
    cases=[(48,'2026-01-12_VID06368040001_s200a1_s000000001_cal.fits',[(1464,1075)]),
           (19,'2026-04-06_VID08018003001_s200a2_s000000002_cal.fits',[(1137,1030),(1290,1051),(1184,1052)])]
    for rank,name,coords in cases:
        with dm.open(args.cal_dir/name) as parent:
            base=SourceModelContainer(parent)
            baseline=resample(base)
            for policy in POLICIES:
                key=f'known_{rank}_{policy}'
                if key in results:continue
                models=clone(base);median,wcs,referr,new=reject(models,policy)
                targets=[]
                for model,flag in zip(models,new):
                    for xd,yd in coords:
                        x,y=xd-model.xstart,yd-model.ystart
                        if 0<=x<model.data.shape[1] and 0<=y<model.data.shape[0]:
                            targets.append(dict(exposure=model.meta.filename,detector=[xd,yd],rejected=bool(flag[y,x])))
                results[key]=dict(kind='known',rank=rank,policy=policy,coverage=coverage(median,wcs,baseline),
                    targets=targets,rejected=sum(t['rejected'] for t in targets),tested=len(targets))
                save_json(args.output/'results.json',results);print(key,results[key]['rejected'],'/',len(targets),flush=True)
                models.close()
            baseline.close()


def run_injections(args,results):
    # Rank16 supplies three independent along-slit nods without transverse moves.
    rows=json.loads((args.sample/'cal_run_summary.json').read_text());row=next(r for r in rows if r['rank']==16)
    d=json.loads(Path(row['manifest']).read_text());group=next(g for g in d['groups'] if g['selected'])
    with ExitStack() as stack:
        base=load_group(row['cal'],group,stack);apply_cal_artifacts(list(base))
        base_flags={}
        with dm.open(group['fits']) as out:
            center=group['source_center_row'];wave=np.asarray(out.meta.wcs(np.arange(out.data.shape[1]),np.full(out.data.shape[1],center))[2])
            for wavelength in [1.25,4.2,5.]:
                col=int(np.nanargmin(abs(wave-wavelength)));world=out.meta.wcs(col,center)
                positions=[m.meta.wcs.invert(*world) for m in base]
                errors=[m.err[int(round(float(y))),int(round(float(x)))] for m,(x,y) in zip(base,positions)]
                sigma=float(np.median(errors))
                for width in [2.,8.]:
                    for strength in [5.,20.,100.]:
                        injected=[]
                        for m,(cx,cy) in zip(base,positions):
                            yy,xx=np.indices(m.data.shape)
                            signal=strength*sigma*np.exp(-.5*((xx-cx)/(2/2.35482))**2-.5*((yy-cy)/(width/2.35482))**2)
                            usable=np.isfinite(m.data)&((m.dq&BAD)==0)
                            injected.append(np.where(usable,signal,0.))
                        for policy in ['ivm_no_cutoff','exptime']:
                            key=f'inject_{wavelength}_{width}_{strength}_{policy}'
                            if key in results:continue
                            if policy not in base_flags:
                                control=clone(base);_,_,_,base_flags[policy]=reject(control,policy);control.close()
                            original_flags=base_flags[policy]
                            models=clone(base)
                            for m,signal in zip(models,injected):m.data+=signal
                            _,_,_,flags=reject(models,policy)
                            total=sum(float(signal.sum()) for signal in injected)
                            extra=sum(float(signal[f&~bf].sum()) for signal,f,bf in zip(injected,flags,original_flags))
                            removed=sum(float(signal[f].sum()) for signal,f in zip(injected,flags))
                            record=dict(kind='injection',policy=policy,wavelength_um=wavelength,
                                spatial_fwhm_pixels=width,spectral_fwhm_pixels=2.,peak_original_err=strength,
                                additional_rejected_signal_fraction=extra/total,total_rejected_signal_fraction=removed/total,
                                additional_flags=sum(int((f&~bf).sum()) for f,bf in zip(flags,original_flags)))
                            results[key]=record;save_json(args.output/'results.json',results)
                            print(key,'additional lost fraction',record['additional_rejected_signal_fraction'],flush=True)
                            models.close();gc.collect()


def run_phase_tests(args,results):
    """Stress strong unresolved sky lines at different detector-pixel phases."""
    rows=json.loads((args.sample/'cal_run_summary.json').read_text())
    row=next(r for r in rows if r['rank']==16)
    d=json.loads(Path(row['manifest']).read_text());group=next(g for g in d['groups'] if g['selected'])
    with ExitStack() as stack:
        base=load_group(row['cal'],group,stack);apply_cal_artifacts(list(base))
        controls={}
        for policy in ['ivm_no_cutoff','exptime']:
            control=clone(base);_,_,_,controls[policy]=reject(control,policy);control.close()
        with dm.open(group['fits']) as out:
            center=group['source_center_row']
            wave=np.asarray(out.meta.wcs(np.arange(out.data.shape[1]),np.full(out.data.shape[1],center))[2])
            for wavelength in [4.2,5.]:
                column=int(np.nanargmin(abs(wave-wavelength)))
                for spectral_phase in [0.,.25,.5,.75]:
                    for spatial_phase in [0.,.5]:
                        world=out.meta.wcs(column+spectral_phase,center+spatial_phase)
                        positions=[m.meta.wcs.invert(*world) for m in base]
                        sigma=float(np.median([m.err[int(round(float(y))),int(round(float(x)))] for m,(x,y) in zip(base,positions)]))
                        injected=[]
                        for m,(cx,cy) in zip(base,positions):
                            yy,xx=np.indices(m.data.shape)
                            signal=100*sigma*np.exp(-.5*((xx-cx)/(2/2.35482))**2-.5*((yy-cy)/(2/2.35482))**2)
                            injected.append(np.where(np.isfinite(m.data)&((m.dq&BAD)==0),signal,0.))
                        for policy in ['ivm_no_cutoff','exptime']:
                            key=f'phase_{wavelength}_{spectral_phase}_{spatial_phase}_{policy}'
                            if key in results:continue
                            models=clone(base)
                            for m,signal in zip(models,injected):m.data+=signal
                            _,_,_,flags=reject(models,policy)
                            total=sum(float(signal.sum()) for signal in injected)
                            extra=sum(float(signal[f&~bf].sum()) for signal,f,bf in zip(injected,flags,controls[policy]))
                            details=[]
                            for model,signal,flag,bf in zip(models,injected,flags,controls[policy]):
                                for y,x in zip(*np.where(flag&~bf&(signal>signal.max()*.001))):
                                    details.append(dict(exposure=model.meta.filename,native_xy=[int(x),int(y)],injected_signal=float(signal[y,x])))
                            results[key]=dict(kind='phase',policy=policy,wavelength_um=wavelength,
                                spectral_phase=spectral_phase,spatial_phase=spatial_phase,
                                peak_original_err=100.,spatial_fwhm_pixels=2.,spectral_fwhm_pixels=2.,
                                additional_rejected_signal_fraction=extra/total,affected_line_pixels=details)
                            save_json(args.output/'results.json',results)
                            print(key,'additional lost fraction',extra/total,flush=True)
                            models.close();gc.collect()


def run_recovery_tests(args,results):
    """Measure final frozen-aperture line recovery, not just flagged native signal."""
    rows=json.loads((args.sample/'cal_run_summary.json').read_text());row=next(r for r in rows if r['rank']==16)
    d=json.loads(Path(row['manifest']).read_text());group=next(g for g in d['groups'] if g['selected'])
    csv=Path(group['extraction']['output']);geometry=json.loads(csv.with_name(csv.stem+'_aperture.json').read_text())
    with ExitStack() as stack:
        base=load_group(row['cal'],group,stack);apply_cal_artifacts(list(base))
        original=resample(base);stack.callback(original.close)
        slit=SlitPixels(base[0].name,original.data,original.wavelength,original.err,None)
        _,excluded=spatial_pixel_mask(slit,d['settings']['clip_nan'])
        wave,original_flux,_=frozen_spectrum(original,geometry,excluded,d['settings']['prism_smoothing_um'])
        center=group['source_center_row'];output_wave=np.nanmedian(original.wavelength,axis=0)
        controls={}
        for policy in ['ivm_no_cutoff','exptime']:
            c=clone(base);reject(c,policy);r=resample(c)
            controls[policy]=frozen_spectrum(r,geometry,excluded,d['settings']['prism_smoothing_um'])[1]
            r.close();c.close()
        for wavelength,spectral_phase,spatial_phase in [(4.2,.5,0.),(5.,0.,0.),(5.,.25,0.),(5.,.5,0.),(5.,.75,.5)]:
            column=int(np.nanargmin(abs(output_wave-wavelength)))
            world=original.meta.wcs(column+spectral_phase,center+spatial_phase)
            positions=[m.meta.wcs.invert(*world) for m in base]
            sigma=float(np.median([m.err[int(round(float(y))),int(round(float(x)))] for m,(x,y) in zip(base,positions)]))
            injected=clone(base)
            for model,(cx,cy) in zip(injected,positions):
                yy,xx=np.indices(model.data.shape)
                signal=100*sigma*np.exp(-.5*((xx-cx)/(2/2.35482))**2-.5*((yy-cy)/(2/2.35482))**2)
                model.data+=np.where(np.isfinite(model.data)&((model.dq&BAD)==0),signal,0.)
            expected=resample(injected)
            expected_flux=frozen_spectrum(expected,geometry,excluded,d['settings']['prism_smoothing_um'])[1]-original_flux
            expected.close()
            bins=np.arange(max(0,column-5),min(len(wave),column+6))
            # Common differential dnu factor; normalization cancels in recovery ratio.
            integration_weight=np.gradient(output_wave)[bins]/output_wave[bins]**2
            for policy in ['ivm_no_cutoff','exptime']:
                key=f'recovery_{wavelength}_{spectral_phase}_{spatial_phase}_{policy}'
                if key in results:continue
                c=clone(injected);reject(c,policy);r=resample(c)
                flux=frozen_spectrum(r,geometry,excluded,d['settings']['prism_smoothing_um'])[1]-controls[policy]
                valid=np.isfinite(expected_flux[bins])&np.isfinite(flux[bins])
                missing=int((np.isfinite(expected_flux[bins])&~np.isfinite(flux[bins])).sum())
                denominator=float(np.sum(expected_flux[bins][valid]*integration_weight[valid]))
                recovery=float(np.sum(flux[bins][valid]*integration_weight[valid])/denominator)
                results[key]=dict(kind='recovery',policy=policy,wavelength_um=wavelength,
                    spectral_phase=spectral_phase,spatial_phase=spatial_phase,
                    recovered_1d_line_fraction=recovery,new_missing_line_bins=missing,compared_bins=int(valid.sum()))
                save_json(args.output/'results.json',results);print(key,recovery,'missing',missing,flush=True)
                np.savez_compressed(args.output/(key+'.npz'),wave=output_wave[bins],expected=expected_flux[bins],recovered=flux[bins])
                r.close();c.close()
            injected.close()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sample',type=Path,required=True)
    p.add_argument('--cal-dir',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--phase',choices=['all','real','known','injections','phase','recovery'],default='all');p.add_argument('--ranks',type=str)
    a=p.parse_args();a.ranks={int(v) for v in a.ranks.split(',')} if a.ranks else None
    a.output.mkdir(parents=True,exist_ok=True);path=a.output/'results.json'
    results=json.loads(path.read_text()) if path.exists() else {}
    logging.basicConfig(level=logging.ERROR);warnings.filterwarnings('ignore',message='All-NaN')
    for name,run in [('known',run_known),('real',run_real),('injections',run_injections),('phase',run_phase_tests),('recovery',run_recovery_tests)]:
        if a.phase in ['all',name]:run(a,results)
    save_json(a.output/'test_settings.json',dict(policies=POLICIES,final_weight_type='ivm',good_bits=GOOD,
        snr=[5.,4.],gradient_scale=[1.2,.7],background=0.,pixfrac=1.,
        sample=str(a.sample),code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        injection_errors='held at original ERR; noiseless additions; flux-loss is native masked signal, not extracted-line photometry'))

if __name__=='__main__':main()
