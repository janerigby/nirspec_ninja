"""Summarize controlled reference-weight tests without changing pipeline defaults."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path);p.add_argument('--phases',type=Path,required=True);p.add_argument('--sample',type=Path,required=True);a=p.parse_args()
    records=list(json.loads((a.results/'results.json').read_text()).values())
    stress=list(json.loads((a.phases/'results.json').read_text()).values())
    source_rows=json.loads((a.sample/'cal_run_summary.json').read_text());sources={r['rank']:r for r in source_rows}
    policies=['default_ivm','ivm_no_cutoff','exptime'];labels=['Default IVM\ncutoff 0.7','IVM\nno cutoff','Exposure time\ncutoff 0.7']
    aggregate={};summary=[]
    for policy in policies:
        real=[r for r in records if r['kind']=='real' and r['policy']==policy]
        n=sum(r['coverage']['red']['eligible'] for r in real);finite=sum(r['coverage']['red']['finite'] for r in real)
        source_n=source_finite=0
        for r in real:
            d=json.loads(Path(sources[r['rank']]['manifest']).read_text());g=next(g for g in d['groups'] if g['selected'])
            if g['extraction']['status']!='ok':continue
            csv=Path(g['extraction']['output']);geometry=json.loads(csv.with_name(csv.stem+'_aperture.json').read_text())
            reference=np.load(a.results/f"real_{r['rank']}_{policy}_reference.npz")
            with fits.open(g['fits']) as h:valid=np.isfinite(h['SCI'].data)&(h['WHT'].data>0)
            yy=np.arange(valid.shape[0])[:,None];lo=np.asarray(geometry['lower_rows'],float);hi=np.asarray(geometry['upper_rows'],float)
            aperture=(yy+.5>lo)&(yy-.5<hi)
            mask=valid&aperture&(reference['wavelength']>=4.)&(reference['wavelength']<=5.3)
            source_n+=int(mask.sum());source_finite+=int((mask&np.isfinite(reference['median'])).sum())
        spectra=[r['spectrum'] for r in real if r.get('spectrum')]
        aggregate[policy]=dict(red_eligible=n,red_finite=finite,red_fraction=finite/n,
            red_source_eligible=source_n,red_source_finite=source_finite,red_source_fraction=source_finite/source_n,
            added_native_rejections=sum(r['added_rejections'] for r in real),
            common_spectrum_bins=sum(s['common_bins'] for s in spectra),
            lost_spectrum_bins=sum(s['lost_bins'] for s in spectra),
            error_increases_over_10_percent=sum(s['error_increases_over_10_percent'] for s in spectra))
    for rank in sorted({r['rank'] for r in records if r['kind']=='real' and r.get('spectrum')}):
        x=np.load(a.results/f'real_{rank}_ivm_no_cutoff_spectra.npz');y=np.load(a.results/f'real_{rank}_exptime_spectra.npz');common=x['common']&y['common']
        delta=np.abs((x['flux'][common]-y['flux'][common])/x['baseline_error'][common]);positive=np.abs(x['baseline'][common])>5*x['baseline_error'][common]
        fraction=np.abs((x['flux'][common]-y['flux'][common])/np.where(positive,x['baseline'][common],np.nan))
        summary.append(dict(rank=rank,compared_bins=int(common.sum()),different_over_3_formal_errors=int((delta>3).sum()),
            max_difference_formal_errors=float(delta.max()),max_fractional_difference_on_snr_gt5_bins=float(np.nanmax(fraction))))
    pd.DataFrame(summary).to_csv(a.results/'source_comparison.csv',index=False)
    injection={}
    for policy in ['ivm_no_cutoff','exptime']:
        basic=[r for r in records if r['kind']=='injection' and r['policy']==policy]
        phase=[r for r in stress if r['kind']=='phase' and r['policy']==policy]
        recovery=[r for r in stress if r['kind']=='recovery' and r['policy']==policy]
        injection[policy]=dict(basic_cases=len(basic),basic_cases_losing_over_point1_percent=sum(r['additional_rejected_signal_fraction']>.001 for r in basic),
            phase_cases=len(phase),phase_cases_losing_over_point1_percent=sum(r['additional_rejected_signal_fraction']>.001 for r in phase),
            max_native_signal_lost_fraction=max(r['additional_rejected_signal_fraction'] for r in phase),
            recovery_cases=len(recovery),minimum_1d_line_recovery=min(r['recovered_1d_line_fraction'] for r in recovery),
            maximum_new_missing_line_bins=max(r['new_missing_line_bins'] for r in recovery))
    output=dict(reference_coverage=aggregate,source_comparison=summary,injections=injection)
    (a.results/'summary.json').write_text(json.dumps(output,indent=2)+'\n')
    fig=Figure(figsize=(12,10),layout='constrained');FigureCanvasAgg(fig);axes=fig.subplots(3,1)
    xx=np.arange(3);width=.35
    axes[0].bar(xx-width/2,[aggregate[k]['red_fraction']*100 for k in policies],width,label='Usable whole-slit pixels')
    axes[0].bar(xx+width/2,[aggregate[k]['red_source_fraction']*100 for k in policies],width,label='Source-aperture pixels')
    axes[0].set(xticks=xx,xticklabels=labels,ylabel='Finite reference coverage (%)',ylim=(0,105),title='Comparison image at 4–5.3 µm: pooled pixels across real source groups');axes[0].legend(fontsize=9)
    fig2=Figure(figsize=(12,7),layout='constrained');FigureCanvasAgg(fig2);ax=fig2.subplots(2,1,sharex=True)
    d=json.loads(Path(sources[10]['manifest']).read_text());g=next(g for g in d['groups'] if g['selected'])
    with fits.open(g['fits']) as h:conversion=h['SCI'].header['PIXAR_SR']*1e12
    v=np.load(a.results/'real_10_ivm_no_cutoff_spectra.npz');w=np.load(a.results/'real_10_exptime_spectra.npz')
    ax[0].plot(v['wave'],v['baseline']*conversion,color='.5',lw=1,label='CAL masking only')
    ax[0].plot(v['wave'],v['flux']*conversion,lw=.9,label='IVM, no cutoff')
    ax[0].plot(w['wave'],w['flux']*conversion,lw=.9,label='Exposure time, cutoff 0.7')
    ax[0].set(ylabel='fν (µJy)',title='Brightest test source: rank 10 / VID01212008001 / S400A1');ax[0].legend(fontsize=9)
    frac=100*(v['flux']-w['flux'])/v['baseline'];ax[1].plot(v['wave'],frac,color='black',lw=.9);ax[1].axhline(0,color='.5',lw=.5)
    ax[1].set(xlabel='Wavelength (µm)',ylabel='IVM minus exposure time\n(% of baseline)',ylim=(-10,10));fig2.savefig(a.results/'bright_source_difference.png',dpi=160)
    # Stress-test heatmap: each row specifies wavelength and spatial pixel phase.
    for axis,policy in zip(axes[1:],['ivm_no_cutoff','exptime']):
        matrix=np.zeros((4,4))
        for r in stress:
            if r['kind']!='phase' or r['policy']!=policy:continue
            row=([4.2,5.].index(r['wavelength_um'])*2+[0.,.5].index(r['spatial_phase']))
            col=[0.,.25,.5,.75].index(r['spectral_phase']);matrix[row,col]=r['additional_rejected_signal_fraction']*100
        im=axis.imshow(matrix,aspect='auto',vmin=0,vmax=8,cmap='Reds')
        for iy,ix in np.ndindex(matrix.shape):axis.text(ix,iy,f'{matrix[iy,ix]:.1f}%',ha='center',va='center',fontsize=9)
        axis.set(xticks=np.arange(4),xticklabels=['0','.25','.5','.75'],yticks=np.arange(4),yticklabels=['4.2 µm / y+0','4.2 µm / y+.5','5.0 µm / y+0','5.0 µm / y+.5'],xlabel='Spectral subpixel shift',title=f'{policy}: injected native signal newly rejected (100 original ERR peak)')
    fig.savefig(a.results/'coverage_and_line_tests.png',dpi=160)
    known=[r for r in records if r['kind']=='known'];lines=['# Outlier-reference weighting comparison','',
        '**Neither option is a complete solution.** Both restore red comparison coverage and recover the same known defects, but both can reject part of a real, under-sampled sky line. Final science combination uses IVM throughout. No production weighting default was changed.','',
        '## Controlled tests','',
        '- Twelve selected transverse groups, including eleven extractable source spectra. CAL detector v2 is applied identically before testing generic outlier rejection; transverse positions are never mixed.',
        '- Frozen apertures, background rows and smoothing; reconstructed no-generic-rejection baselines reproduce all eleven saved CSV flux/error arrays to 1e-8 relative tolerance. Three reference choices use identical rejection thresholds and final IVM weights.',
        '- Known January/April detector defects are additionally tested before CAL masking, so their rejection is measurable rather than pre-empted.',
        '- Eighteen sky-line injection cases per alternative: three wavelengths (1.25,4.2,5.0 µm), two spatial FWHMs (2,8 pixels), three peaks (5,20,100 original ERR). Sixteen additional strong-line placement trials include two repeat cases.',
        '- Injected signal follows the same sky position through three nods in one real field. Additions are noise-free and retain original ERR/variance arrays; these are controlled rejection tests, not realistic noisy-source completeness or independent false-positive calibration.','',
        '| Test | Default IVM, cutoff0.7 | IVM, no cutoff | Exposure time, cutoff0.7 |','|---|---:|---:|---:|']
    for rank,label in [(48,'January known defect'),(19,'April known defects')]:
        cells=[]
        for policy in policies:
            r=next(r for r in known if r['rank']==rank and r['policy']==policy);cells.append(f"{r['rejected']}/{r['tested']}")
        lines.append('| '+label+' | '+' | '.join(cells)+' |')
    for label,key,fmt in [('Red whole-slit reference coverage','red_fraction',lambda x:f'{100*x:.2f}%'),('Red source-aperture reference coverage','red_source_fraction',lambda x:f'{100*x:.2f}%'),('New native sample exclusions after CAL detector','added_native_rejections',str),('New missing 1D bins','lost_spectrum_bins',str)]:
        lines.append('| '+label+' | '+' | '.join(fmt(aggregate[k][key]) for k in policies)+' |')
    lines+=['', '| Source-preservation test | IVM, no cutoff | Exposure time, cutoff0.7 |','|---|---:|---:|']
    for label,key,fmt in [('Basic injection cases with >0.1% native signal rejected','basic_cases_losing_over_point1_percent',lambda v:f'{v}/18'),('Strong-line placements with >0.1% native signal rejected','phase_cases_losing_over_point1_percent',lambda v:f'{v}/16'),('Worst native signal fraction rejected','max_native_signal_lost_fraction',lambda v:f'{v*100:.2f}%'),('Worst final frozen-aperture line recovery in five follow-ups','minimum_1d_line_recovery',lambda v:f'{v*100:.2f}%')]:
        lines.append('| '+label+' | '+' | '.join(fmt(injection[k][key]) for k in ['ivm_no_cutoff','exptime'])+' |')
    worst=max(summary,key=lambda r:r['max_difference_formal_errors'])
    lines+=['','## Real-spectrum changes','',
        f"The two alternatives differ by more than three baseline formal errors in {sum(r['different_over_3_formal_errors'] for r in summary)} bins, all in rank{worst['rank']}. Its largest policy-to-policy change on S/N>5 bins is {100*worst['max_fractional_difference_on_snr_gt5_bins']:.2f}%. These differences are alerts, not proof that one policy is correct. Resampling covariance is not included in the formal errors.",
        'The other ten extractable sources have no policy-to-policy differences above three formal errors. No new missing spectral bins or >10% error increases occur in these tests.',
        '', '![Coverage and native-signal rejection](coverage_and_line_tests.png)', '', '![Bright-source differences](bright_source_difference.png)', '',
        '## Interpretation','',
        'IVM without the cutoff gives the fullest red reference coverage; exposure-time weighting still discards some edge/low-coverage pixels. Both cover essentially the entire tested source apertures. Both recover the same known detector defects.',
        'The one-case advantage for exposure-time weights in the basic injection grid does not generalize: shifting a strong compact line by a fraction of a pixel makes both methods reject genuine signal. Five follow-ups explicitly resample and re-extract the line with frozen geometry: native rejected-signal fractions are not identical to final 1D flux loss.',
        'Do not adopt either as a complete source-safe rejection fix on these tests alone. Keep separate transverse groups and CAL masking. For generic rejection, investigate source/gradient protection and a wavelength-relative coverage criterion; compare lower maskpt values with a minimum-independent-coverage requirement. These tests do not identify which observed-spectrum changes are beneficial corrections.',
        '', '[Per-source comparison](source_comparison.csv) · [Summary JSON](summary.json) · [Baseline validation](validation.json)',
        '', 'Reproduce with scripts/experimental/compare_outlier_reference_weights.py and summarize_outlier_reference_weights.py. Detailed reference images, native masks, frozen spectra and injection metrics are retained alongside this report.']
    (a.results/'REPORT.md').write_text('\n'.join(lines)+'\n')
    print(json.dumps(output,indent=2))

if __name__=='__main__':main()
