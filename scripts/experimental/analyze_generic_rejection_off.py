"""Measure switching off generic rejection while retaining CAL detector masks.

Uses validated frozen-aperture spectra, plus a source-only rejection exemption
counterfactual and known detector-coordinate checks. No defaults are changed.
"""
from pathlib import Path
from contextlib import ExitStack
import json
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
import compare_outlier_reference_weights as test
from nirspec_ninja.fixed_slit.cal_artifacts import apply_cal_artifacts
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask

ROOT=Path('/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL')
SAMPLE=ROOT/'sample_calv2'
COMPARE=ROOT/'weight_comparison_registered'
OUT=COMPARE/'generic_rejection_off'
POLICIES=['default_ivm','ivm_no_cutoff','exptime']


def main():
    OUT.mkdir(exist_ok=True)
    rows=json.loads((SAMPLE/'report_before_rerun_20261130/cal_run_summary.json').read_text())
    # These are the eleven original comparison targets, not all thirty new spectra.
    source_lookup={r['rank']:r for r in rows}
    summaries=[]
    for file in sorted(COMPARE.glob('real_*_exptime_spectra.npz')):
        rank=int(file.name.split('_')[1])
        for policy in POLICIES:
            a=np.load(COMPARE/f'real_{rank}_{policy}_spectra.npz')
            w=a['wave'];b=a['baseline'];f=a['flux'];be=a['baseline_error'];fe=a['error']
            for lo,hi in [(.6,2.5),(2.5,4.),(4.,5.3)]:
                mask=a['common']&(w>=lo)&(w<=hi)
                strong=mask&(b>5*be)&(f>0)
                # Frequency integration; the constant speed of light cancels.
                finite=np.flatnonzero(np.isfinite(w))
                # Interpolate wavelength geometry only, never missing flux bins.
                grid=np.interp(np.arange(len(w)),finite,w[finite])
                weight=np.abs(np.gradient(1/grid))
                gain=100*(b[strong]/f[strong]-1)
                integrated=100*((b[mask]*weight[mask]).sum()/(f[mask]*weight[mask]).sum()-1)
                summaries.append(dict(rank=rank,policy=policy,band_lo_um=lo,band_hi_um=hi,
                    compared_bins=int(mask.sum()),integrated_flux_gain_percent=float(integrated),
                    median_gain_on_snr_gt5_percent=float(np.median(gain)) if len(gain) else None,
                    maximum_gain_on_snr_gt5_percent=float(np.max(gain)) if len(gain) else None,
                    median_formal_error_ratio_off_to_on=float(np.median(be[strong]/fe[strong])) if strong.any() else None,
                    median_formal_snr_ratio_off_to_on=float(np.median((b[strong]/be[strong])/(f[strong]/fe[strong]))) if strong.any() else None,
                    changed_over3_formal_errors=int((np.abs((b[mask]-f[mask])/be[mask])>3).sum())))
    pd.DataFrame(summaries).to_csv(OUT/'spectrum_impacts.csv',index=False)
    source_only=[]
    row=source_lookup[10];d=json.loads(Path(row['manifest']).read_text());g=next(g for g in d['groups'] if g['selected'])
    csv=Path(g['extraction']['output']);geometry=json.loads(csv.with_name(csv.stem+'_aperture.json').read_text())
    with ExitStack() as stack:
        base=test.load_group(row['cal'],g,stack);apply_cal_artifacts(list(base))
        baseline=test.resample(base);stack.callback(baseline.close)
        slit=SlitPixels(base[0].name,baseline.data,baseline.wavelength,baseline.err,None)
        _,excluded=spatial_pixel_mask(slit,d['settings']['clip_nan'])
        wave,bflux,berr=test.frozen_spectrum(baseline,geometry,excluded,d['settings']['prism_smoothing_um'])
        zones=[]
        for m in base:
            yy,xx=np.indices(m.data.shape);ox,oy=baseline.meta.wcs.invert(*m.meta.wcs(xx,yy))
            lo=np.interp(ox,np.arange(len(wave)),np.asarray(geometry['lower_rows'],float),left=np.nan,right=np.nan)
            hi=np.interp(ox,np.arange(len(wave)),np.asarray(geometry['upper_rows'],float),left=np.nan,right=np.nan)
            zones.append((oy>=lo)&(oy<=hi))
        for policy in ['ivm_no_cutoff','exptime']:
            c=test.clone(base);flags=np.load(COMPARE/f'real_10_{policy}_flags.npz');restored=0
            for i,(m,zone) in enumerate(zip(c,zones)):
                flag=flags[f'e{i}'];m.dq[flag&~zone]|=1
                band=(m.wavelength>=2.5)&(m.wavelength<=4.)
                restored+=int((flag&zone&band).sum())
            model=test.resample(c);w,flux,error=test.frozen_spectrum(model,geometry,excluded,d['settings']['prism_smoothing_um'])
            valid=np.isfinite(bflux)&np.isfinite(flux)&(wave>=2.5)&(wave<=4.)
            fraction=(flux[valid]-bflux[valid])/bflux[valid]*100
            source_only.append(dict(policy=policy,source_pixels_retained_2p5_4um=restored,
                maximum_remaining_difference_from_all_generic_off_percent=float(np.max(abs(fraction)))))
            np.savez_compressed(OUT/f'source_only_exemption_{policy}.npz',wave=wave,all_generic_off=bflux,source_exempt=flux,error=error)
            model.close();c.close()
    # Which known bad-pixel protection is actually lost with generic rejection off?
    targets=[(48,(1464,1075),'January strong reference'),(19,(1137,1030),'April 3.716 µm'),
             (19,(1184,1052),'April 4.216 µm'),(19,(1290,1051),'April 5.109 µm'),
             (25,(1407,1014),'Weak 4.9997 µm'),(63,(1184,1052),'Weak 4.2323 µm')]
    artifacts=[]
    for rank,coordinate,label in targets:
        row=source_lookup[rank];d=json.loads(Path(row['manifest']).read_text());g=next(g for g in d['groups'] if g['selected'])
        with ExitStack() as stack:
            models=test.load_group(row['cal'],g,stack);original=[m.dq.copy() for m in models];apply_cal_artifacts(list(models))
            values=[]
            for i,m in enumerate(models):
                x,y=coordinate[0]-m.xstart,coordinate[1]-m.ystart
                value=dict(exposure=m.meta.filename,original_excluded=bool(original[i][y,x]&1),
                           cal_excluded=bool(m.dq[y,x]&1))
                for policy in ['ivm_no_cutoff','exptime']:
                    f=np.load(COMPARE/f'real_{rank}_{policy}_flags.npz')
                    value[policy+'_extra']=bool(f[f'e{i}'][y,x])
                values.append(value)
            artifacts.append(dict(rank=rank,label=label,detector_one_based=coordinate,total=len(values),
                cal_or_original_excluded=sum(v['cal_excluded'] for v in values),
                ivm_extra_excluded=sum(v['ivm_no_cutoff_extra'] and not v['cal_excluded'] for v in values),
                exptime_extra_excluded=sum(v['exptime_extra'] and not v['cal_excluded'] for v in values),exposures=values))
    report=dict(source_only_exemption=source_only,known_detector_protection=artifacts,
        spectrum_comparison_source_count=len({r['rank'] for r in summaries}),
        defaults_changed=False,generic_rejection_in_current_cal_source_path='already skipped')
    (OUT/'metrics.json').write_text(json.dumps(report,indent=2)+'\n')
    figure=Figure(figsize=(12,8),layout='constrained');FigureCanvasAgg(figure);axes=figure.subplots(3,1,sharex=True)
    colors={'default_ivm':'.5','ivm_no_cutoff':'#1376b5','exptime':'#ed7400'}
    labels={'default_ivm':'Default IVM cutoff 0.7','ivm_no_cutoff':'IVM, no cutoff','exptime':'Exposure time cutoff 0.7'}
    for policy in POLICIES:
        a=np.load(COMPARE/f'real_10_{policy}_spectra.npz');mask=a['common']
        gain=np.where(mask,100*(a['baseline']/a['flux']-1),np.nan)
        axes[0].plot(a['wave'],gain,color=colors[policy],label=labels[policy])
        ratio=np.where(mask,100*(a['baseline_error']/a['error']-1),np.nan)
        axes[1].plot(a['wave'],ratio,color=colors[policy])
        if policy!='default_ivm':
            q=np.load(OUT/f'source_only_exemption_{policy}.npz')
            axes[2].plot(q['wave'],100*(q['source_exempt']/q['all_generic_off']-1),color=colors[policy])
    for ax in axes:ax.axhline(0,color='.6',lw=.6);ax.set_xlim(2.5,4.)
    axes[0].set(ylabel='Flux gain when generic\nrejection is OFF (%)',title='Rank10: retain CAL masks, remove generic rejection');axes[0].legend(fontsize=9)
    axes[1].set(ylabel='Change in formal ERR\nwhen rejection is OFF (%)')
    axes[2].set(ylabel='Source-only exemption minus\nall generic OFF (%)',xlabel='Wavelength (µm)')
    axes[0].set_ylim(-.5,11.)
    axes[1].set_ylim(-.5,7.)
    axes[2].set_ylim(-.012,.012)
    figure.savefig(OUT/'impact_on_bright_source.png',dpi=160)
    lines=['# Impact of disabling generic Level3 rejection','',
        'Purpose: quantify retaining valid source-ridge pixels while keeping CAL detector/static masks and separate transverse groups. No pipeline defaults or original spectra were changed.','',
        '## Bright source: VID01212008001 / S400A1','',
        'Following the visual assessment that the rejected ridge pixels are valid undersampled source signal, generic rejection imposes a downward flux bias. The no-generic-rejection spectrum is the gray CAL-only control from the earlier comparison.','',
        '| Change when generic rejection is OFF,2.5–4µm | Default IVM cutoff0.7 | IVM without cutoff | Exposure-time reference |','|---|---:|---:|---:|']
    values={policy:next(r for r in summaries if r['rank']==10 and r['policy']==policy and r['band_lo_um']==2.5) for policy in POLICIES}
    for label,key,scale in [('Integrated flux recovered (%)','integrated_flux_gain_percent',1.),
                             ('Median per-bin flux recovered (%)','median_gain_on_snr_gt5_percent',1.),
                             ('Largest per-bin flux recovery (%)','maximum_gain_on_snr_gt5_percent',1.),
                             ('Median formal ERR change (%)','median_formal_error_ratio_off_to_on',100.),
                             ('Median formal S/N change (%)','median_formal_snr_ratio_off_to_on',100.)]:
        cells=[]
        for policy in POLICIES:
            v=values[policy][key];v=(v-1)*scale if scale==100. else v
            cells.append(f'{v:.2f}')
        lines.append('| '+label+' | '+' | '.join(cells)+' |')
    lines+=['',
        'Flux recovery uses the rejection-ON spectrum as denominator. Integrated flux is summed over frequency on the same valid bins; wavelength geometry is interpolated across missing centers without filling missing spectral measurements. Per-bin percentages use baseline S/N>5. The quoted ERR/S/N are propagated formal quantities; resampling covariance and an empirical noise calibration are not included.','',
        'Restoring more valid source signal does not necessarily reduce formal ERR: here formal errors increase slightly while flux and formal S/N rise. This is not evidence of an empirical noise increase or decrease.','',
        '## Causal check: protect source pixels only','',
        'As a diagnostic, retain CAL flags, keep generic rejection outside the mapped source aperture, and undo only its new source-aperture rejections. This restores99 source pixels for IVM and101 for exposure-time weighting between2.5–4µm. The resulting spectrum agrees with turning generic rejection off everywhere to within0.01%. Thus the flux recovery is caused by retaining the ridge, not by allowing rejected background pixels back into the background estimate. This source-only exemption is a counterfactual test, not a newly installed masking rule.','',
        '![Effect of turning rejection off](impact_on_bright_source.png)','',
        '## Detector protection retained','',
        '| Detector case | CAL/static exclusions retained | Extra exclusions from either generic alternative |','|---|---:|---:|']
    for r in artifacts:
        lines.append(f"| {r['label']} / rank{r['rank']} | {r['cal_or_original_excluded']}/{r['total']} | IVM {r['ivm_extra_excluded']}; exposure time {r['exptime_extra_excluded']} |")
    lines+=['',
        'The strong January pixel and all three April coordinates remain fully excluded with generic rejection OFF. Two weak coordinates retain samples after CAL masking, but neither generic alternative rejected those remaining samples. Turning the generic step off therefore does not worsen rejection at these six checked coordinates. It does not establish complete detector-artifact protection elsewhere: transient defects, residual weak pixels and groups with insufficient nod diversity remain limitations.','',
        '## Wider comparison and current status','',
        'The saved weighting comparison covers eleven extractable sources. In2.5–4µm, rank10 is the only one with changes exceeding three baseline formal errors; the other ten do not show a comparable continuum bias. These are comparisons to a common CAL-masked baseline, not a completeness test across all thirty current extractions.','',
        'The new CAL source-extraction path already skips generic outlier rejection and uses CAL masking. Its current source spectra therefore already correspond to rejection OFF. The main zodiacal-light/standard Spec3 path still enables generic rejection and was not modified by this analysis.','',
        '**Conclusion:** keep generic rejection OFF for these discrete-source extractions while retaining CAL masking and transverse separation. It avoids the demonstrated continuum bias and the previously tested strong-line losses. Reintroducing generic rejection would require source-safe reference/gradient handling and tests beyond these cases.','',
        '[Band-by-band measurements](spectrum_impacts.csv) · [Coordinate-level checks and counterfactual metrics](metrics.json)',
        '', 'Generator: scripts/experimental/analyze_generic_rejection_off.py. Frozen baseline spectra were previously verified against the saved extraction CSVs; the source-only counterfactual holds the aperture, background rows, smoothing and final IVM combination fixed.']
    (OUT/'REPORT.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
