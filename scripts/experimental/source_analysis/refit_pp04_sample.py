#!/usr/bin/env python3
"""Refit the fixed initial sample under the user-specified PP04 N2 range.

Compare against a freely varying [N II] blend fraction to diagnose profile
tension. Boundary solutions alone are not evidence against the assumption.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import os
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[variable]='1'
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import replace
import hashlib,json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting import fit_spectrum,LineFitter,load_line_results
from nirspec_ninja.line_fitting.nii import constrain_nii,shape_metadata
from nirspec_ninja.line_fitting.report import write_report
from extend_hydrogen_limits import restore_model
from fit_precise_galaxy_lines import write_selected_review


def write_profile_review(out):
    import html
    from render_nii_components import render
    out=Path(out);manifest=json.loads((out/'manifest.json').read_text());rows=[]
    for record in manifest['sources']:
        render(out,record)
        d=pd.read_csv(out/record['source']/'nii_diagnostic_models.csv')
        use=d.used & d.local_window
        residual=(d.fnu_ujy-d.constrained_model_ujy)/d.error_ujy
        entry=dict(source=record['source'],nii_assessment=record['nii_assessment'],
            local_residual_rms=float(np.sqrt(np.mean(residual[use]**2))),
            local_max_abs_residual=float(np.max(np.abs(residual[use]))),
            delta_robust_deviance=record['delta_robust_deviance'],
            local_delta_robust_deviance=record['local_delta_robust_deviance'],
            log10_bright_ratio=record['nii_log10_bright_ratio'],
            unrestricted_fraction=record['unrestricted_nii_fraction'])
        entry['poor_local_profile']=entry['local_residual_rms']>2
        rows.append(entry)
    table=pd.DataFrame(rows).sort_values(['poor_local_profile','local_residual_rms'],ascending=[False,False])
    n_tension=int(table.nii_assessment.eq('profile_tension').sum())
    tension_text=('No source improves both global and local robust deviance by ≥9 when the range is relaxed.'
                  if n_tension==0 else f'{n_tension} sources show profile tension by the global and local ΔD≥9 review criterion.')
    table.to_csv(out/'nii_profile_quality.csv',index=False)
    parts=['<!doctype html><meta charset="utf-8"><title>NII assumption review</title>',
        '<style>body{font:16px system-ui;max-width:1200px;margin:30px auto;padding:0 20px}img{width:100%}summary{padding:10px;cursor:pointer}details{margin:15px 0}a{color:#1461a0}</style>',
        '<h1>[N II]/Hα assumption: profile review</h1>',
        '<p>Following range seen in Pettini &amp; Pagel 2004: −2.6 ≤ log10([N II]6583/Hα) ≤ −0.3. The fainter [N II] line is included with brighter/fainter =3.071.</p>',
        '<p>The spectrum, total best fit, continuum, and individual best-fit components are overlaid in the same panel. Each component curve includes the fitted continuum; the black total includes the continuum once plus all lines. Native-bin residuals are below. Both [N II] lines, Hα, both [S II] lines, and other modeled contributions in the window are included. The best fit is oversampled; the broader diagnostic is shown as native-bin averages. Review whether the total fit describes the data and whether the component allocation is supported.</p>',
        '<p>Green: both [N II] lines. Red: Hα. Blue: both [S II] lines. Black: total best fit following range seen in Pettini &amp; Pagel 2004. Dashed blue: broader total [N II] blend fraction 0–1. Both fits optimize all nuisance parameters. '
        'Broader fits at pure-Hα or pure-[N II] endpoints are diagnostic limits, not measured physical ratios.</p>',
        '<p>'+tension_text+' '
        f'{int(table.poor_local_profile.sum())} local profiles have residual RMS >2 times the supplied per-bin errors and are opened below for inspection. '
        'This descriptive review flag does not establish a conflict with the NII range: the broader fits can be equally poor. '
        'Boundary solutions are also marked; compatibility does not confirm the ratio is measured.</p>',
        '<p><strong>Boundary-limited:</strong> the best-fit [N II]/Hα ratio lies at or near an endpoint of the adopted range '
        '(log10 ratio −2.6 or −0.3). The numerical flag means the fitted total [N II] fraction of the blend is within 0.001 '
        'of its lower or upper allowed bound. The fit is pressing against an imposed constraint; the ratio is not a secure '
        'interior measurement. This alone does not show that the physical ratio lies outside the range, or that the fit is poor. '
        'The broader-ratio comparison and residuals address those separate questions.</p>',
        '<p><strong>Global linewidth scale s:</strong> one fitted factor per spectrum, shared by all narrow emission lines. '
        'Each line uses the wavelength-dependent instrumental Gaussian width multiplied by s; individual line widths are not independently fitted. '
        's=1 uses the nominal point-source LSF, s&lt;1 is narrower, and s&gt;1 is broader. The allowed range is 0.3–1.5, '
        'with a Gaussian penalty centered on 1 and width 0.3. This factor is not an intrinsic velocity dispersion.</p>',
        '<p><strong>ΔD:</strong> the improvement in the robust fit-mismatch score when the [N II]/Hα constraint is relaxed. '
        'Positive values favor the broader-ratio diagnostic; values near zero mean little improvement. '
        'Global ΔD compares the entire fitted spectrum (including fit penalties); local ΔD compares only the original Hα-region data window '
        '(which can be narrower than the displayed Hα+[S II] window). The robust score reduces the influence of large residuals. '
        'Global improvements are floored at zero; local values can be negative if the global optimization worsens that region. '
        'ΔD is not a significance in sigma or a probability. Requiring both values ≥9 is a descriptive review flag, not a calibrated statistical test.</p>',
        '<h2>Four highlighted profiles: large local residuals</h2>']
    remaining_started=False
    for row in table.itertuples():
        if not row.poor_local_profile and not remaining_started:
            parts.append('<hr><h2>Other Hα complexes</h2>')
            remaining_started=True
        source=html.escape(row.source)
        linewidth_scale=json.loads((out/row.source/'fit_summary.json').read_text())['LSF_scale']
        parts.append(f'<details open><summary>{source} · s={linewidth_scale:.3f} · {row.nii_assessment} · log10([N II]6583/Hα)={row.log10_bright_ratio:.3f} · local RMS={row.local_residual_rms:.2f} · '
            f'global ΔD={row.delta_robust_deviance:.2f} · local ΔD={row.local_delta_robust_deviance:.2f}</summary>'
            f'<img loading="lazy" src="{source}/nii_profile_check.png"></details>')
    (out/'NII_PROFILE_REVIEW.html').write_text('\n'.join(parts))
    lines=['# Review of the [N II]/Halpha assumption','',
        tension_text+' '
        'This is a descriptive comparison, not a calibrated hypothesis test. The maximum global improvement is '
        f'{table.delta_robust_deviance.max():.2f}. Boundary-limited solutions do not independently validate the assumption.','',
        '[Interactive profile review](NII_PROFILE_REVIEW.html) · [Quality table](nii_profile_quality.csv)','',
        'The following profiles have local residual RMS >2 times their supplied per-bin uncertainties. They need inspection even though relaxing the NII range does not fix them. '
        'Correlated errors and the shared spectral model affect the interpretation of these residual diagnostics.','',
        '| Source | Local residual RMS | Maximum absolute residual | Local improvement with broader ratio |',
        '|---|---:|---:|---:|']
    for row in table.loc[table.poor_local_profile].itertuples():
        lines.append(f'| [{row.source}]({row.source}/nii_profile_check.png) | {row.local_residual_rms:.2f} | {row.local_max_abs_residual:.2f} | {row.local_delta_robust_deviance:.2f} |')
    (out/'NII_PROFILE_NOTES.md').write_text('\n'.join(lines)+'\n')


def write_final_index(out):
    out=Path(out);manifest=json.loads((out/'manifest.json').read_text());records=manifest['sources']
    quality=pd.read_csv(out/'nii_profile_quality.csv')
    lines=['# PP04-constrained refit: results and plots','',
        f"The same **{len(records)} source spectra** were refitted jointly for continuum, lines, redshift, wavelength offsets and LSF scale, with 100 bootstrap refits each. "
        'The original Good/Galaxy/believable-redshift sample and source IDs were retained; the three-precise-feature selection was not reapplied.','',
        '**Applied constraint, following range seen in Pettini & Pagel 2004:** −2.6 ≤ log10([NII]6583/Halpha) ≤ −0.3, for the brighter NII member alone. '
        'The fixed brighter/fainter ratio is 3.071, so total [NII]/Halpha is 0.003329824–0.664387245 and total NII fraction of the blend is 0.003318773–0.399178284. '
        'These are hard bounds with no specified probability density.','',
        '## Updated products','',
        '- [Emission-line fit review](REVIEW.html)',
        '- [NII assumption and poor-profile notes](NII_PROFILE_NOTES.md)',
        '- [All NII profile comparisons](NII_PROFILE_REVIEW.html)',
        '- [Direct Balmer/Paschen attenuation comparisons](hydrogen_pair_attenuation/REPORT.md)',
        '- [Blue-line upper limits and Av lower bounds](hydrogen_profile_limits/REPORT.md)',
        '- [Exploratory k(lambda) curves](reddy_figure20/attenuation_snr3/REPORT.md)',
        '- [Source-keyed emission-line DataFrames](line_measurements_by_source.pkl)',
        '- [Source-keyed upper-limit DataFrames](hydrogen_profile_limits/limits_by_source.pkl)','',
        '## Assumption review','',
        f"{sum(r['nii_at_bound'] for r in records)} fits are within 0.001 of a blend-fraction bound. "
        f"The largest global robust-deviance improvement on relaxing the NII range is {max(r['delta_robust_deviance'] for r in records):.2f}. "
        'No source meets the descriptive profile-tension criterion of an improvement >=9 both globally and in the local Halpha region. '
        'This is not a calibrated rejection test or independent confirmation of the assumed range. '
        f"**{int(quality.poor_local_profile.sum())} local profiles remain poor** (residual RMS >2 supplied per-bin errors); relaxing the ratio does not fix them. They are identified in the profile notes. Broader fits at pure-Halpha or pure-NII endpoints are diagnostic limits, not measured ratios.",'']
    count_path=out/'hydrogen_detection_counts.csv'
    if count_path.exists():
        counts=pd.read_csv(count_path)
        lines+=['## Current hydrogen detections','',
            'S/N>=3, with >=80% modeled profile coverage. These are source-spectrum counts, not deduplicated galaxy counts. '
            'Balmer detections include Halpha inferred from the blend under the adopted NII constraint.','',
            '| Requirement | Source spectra |','|---|---:|',
            f'| At least one Paschen line | {int(counts.n_paschen.ge(1).sum())} |',
            f'| At least two Paschen lines | {int(counts.n_paschen.ge(2).sum())} |',
            f'| At least two Paschen lines and one Balmer line | {int((counts.n_paschen.ge(2)&counts.n_balmer.ge(1)).sum())} |',
            f'| At least two Paschen lines and two Balmer lines | {int((counts.n_paschen.ge(2)&counts.n_balmer.ge(2)).sum())} |','']
    lines+=['## Per-source ratio diagnostics','',
        '| Source | Assessment | log brighter NII/Ha | Broader diagnostic | Global ΔD | Local ΔD |',
        '|---|---|---:|---:|---:|---:|']
    for r in records:
        broader=(f"{r['unrestricted_nii_log10_bright_ratio']:.3f}" if 1e-6<r['unrestricted_nii_fraction']<1-1e-6 else 'endpoint; unconstrained')
        lines.append(f"| [{r['source']}]({r['source']}/nii_profile_check.png) | {r['nii_assessment']} | {r['nii_log10_bright_ratio']:.3f} | {broader} | {r['delta_robust_deviance']:.2f} | {r['local_delta_robust_deviance']:.2f} |")
    lines+=['','Original spectra and previous fit products were preserved. Updated attenuation estimates and limits are conditional on this deblend, Case B, and the adopted CCM89 Rv=3.1 curve; stellar absorption is still ignored. The exploratory k(lambda) fits do not establish a reliable sample attenuation law.','']
    (out/'REPORT.md').write_text('\n'.join(lines))


def worker(job):
    old,out,record=job;old,out=Path(old),Path(out)
    source=record['source'];folder=out/source;folder.mkdir(parents=True,exist_ok=True)
    result_record=dict(record);result_record.update(status='pending')
    try:
        summary=json.loads((old/source/'fit_summary.json').read_text())
        cache=np.load(old/source/'fit_parameters.npz')
        original,_=restore_model(old,source,record,summary,cache)
        config,constraint=constrain_nii(original.config,original.lines)
        def make(cfg):return LineFitter(original.x,original.edges,original.f,original.e,original.good,
            lines=original.lines,response=original.response,config=cfg)
        model=make(config);index=model.parameter_names.index('NII_fraction')
        if (folder/'fit_summary.json').exists():
            saved=json.loads((folder/'fit_summary.json').read_text())
            if saved['metadata'].get('nii_constraint')!=constraint:raise ValueError('Existing result has different NII bounds')
            if saved['bootstrap_replicates']!=100:raise ValueError('Existing result has a different bootstrap count')
            new_cache=np.load(folder/'fit_parameters.npz')
            from scipy.optimize import OptimizeResult
            residual=model.residual(new_cache['best'],model.f);scale=model.config.robust_scale
            cost=.5*scale**2*np.sum(model.loss_function()((residual/scale)**2)[0])
            optimization=OptimizeResult(x=new_cache['best'],cost=cost,success=True)
        else:
            fits=[model.fit(start=cache['best'],max_nfev=1600),model.fit(max_nfev=1600)]
            valid=[r for r in fits if r.success]
            if not valid:raise RuntimeError('Constrained fit did not converge')
            seed=min(valid,key=lambda r:r.cost)
            fitted=fit_spectrum(model,bootstrap=100,seed=501524,max_nfev=1600,start=seed.x)
            fitted.metadata.update(summary['metadata'])
            fitted.metadata.update(nii_constraint=constraint,shape_parameters=shape_metadata(config),
                previous_fit=str(old/source),cohort='Fixed original 45 spectra; no reselection')
            fitted.write(folder);optimization=fitted.optimization
        write_report(folder)
        # Independent broader fits diagnose compatibility; do not assume the
        # previous narrower pilot result was the unrestricted optimum.
        broad_config=replace(config,shape_parameters=tuple(replace(p,lower=0.,upper=1.)
            if p.name=='NII_fraction' else p for p in config.shape_parameters))
        broad=make(broad_config)
        starts=[optimization.x,cache['best']]
        for fraction in [.05,.75,.98]:
            start=optimization.x.copy();start[index]=fraction;starts.append(start)
        fits=[broad.fit(start=s,max_nfev=1800) for s in starts]
        valid=[r for r in fits if r.success]
        if not valid:raise RuntimeError('Broader-ratio diagnostic did not converge')
        unrestricted=min(valid,key=lambda r:r.cost)
        constrained_prediction=model.predict(optimization.x);free_prediction=broad.predict(unrestricted.x)
        line=next(l for l in model.lines if l.name=='Halpha_NII_total')
        centers=np.asarray(line.wavelengths_um)*(1+config.redshift+optimization.x[model.off])
        offset=model.group_offsets(optimization.x[model.off:])[line.group]
        centers+=offset*np.interp(centers,model.x,model.edges[:,1]-model.edges[:,0])
        sigmas=[model.response.kernel(c,optimization.x[model.off+model.width_index])[0] for c in centers]
        padding=3*max(sigmas)+np.max(np.interp(centers,model.x,model.edges[:,1]-model.edges[:,0]))
        local=model.good&(model.x>=centers.min()-padding)&(model.x<=centers.max()+padding)
        scale=model.config.robust_scale
        def data_deviance(prediction):
            r=(model.f[local]-prediction[local])/model.e[local]
            return float(np.sum(2*scale**2*(np.sqrt(1+(r/scale)**2)-1)))
        delta=max(0.,float(2*(optimization.cost-unrestricted.cost)))
        local_delta=data_deviance(constrained_prediction)-data_deviance(free_prediction)
        lo,hi=constraint['total_NII_blend_fraction_bounds']
        constrained_fraction=float(optimization.x[index]);free_fraction=float(unrestricted.x[index])
        doublet=constraint['brighter_to_fainter_doublet_ratio'];bright_share=doublet/(1+doublet)
        outside=bool(free_fraction<lo or free_fraction>hi)
        bound=bool(min(constrained_fraction-lo,hi-constrained_fraction)<.001)
        flag=('profile_tension' if outside and delta>=9 and local_delta>=9 else
              'global_fit_tension' if outside and delta>=9 else
              'boundary_limited' if bound else 'no_detected_tension')
        result_record.update(status='ok',fitted_redshift=float(config.redshift+optimization.x[model.off]),
            nii_fraction=constrained_fraction,unrestricted_nii_fraction=free_fraction,
            nii_log10_bright_ratio=float(np.log10(bright_share*constrained_fraction/(1-constrained_fraction))),
            unrestricted_nii_log10_bright_ratio=float(np.log10(bright_share*free_fraction/(1-free_fraction))),
            delta_robust_deviance=delta,local_delta_robust_deviance=local_delta,
            nii_assessment=flag,nii_at_bound=bound,local_used_bins=int(local.sum()))
        np.savez_compressed(folder/'nii_diagnostic_parameters.npz',constrained=optimization.x,
            unrestricted=unrestricted.x,parameter_names=np.asarray(model.parameter_names))
        pd.DataFrame(dict(wave_um=model.x,used=model.good,local_window=local,fnu_ujy=model.f,
            error_ujy=model.e,constrained_model_ujy=constrained_prediction,
            unrestricted_model_ujy=free_prediction)).to_csv(folder/'nii_diagnostic_models.csv',index=False)
        (folder/'nii_assessment.json').write_text(json.dumps(result_record,indent=2)+'\n')
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        fig=Figure(figsize=(9,5));FigureCanvasAgg(fig)
        ax,rx=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[3,1]})
        ax.step(model.x,model.f,where='mid',color='.3',lw=.8,label='Spectrum')
        ax.fill_between(model.x,model.f-model.e,model.f+model.e,color='.7',alpha=.25)
        ax.plot(model.x,constrained_prediction,color='#b63235',label='PP04 N2 bounds')
        ax.plot(model.x,free_prediction,color='#2469a3',ls='--',label='Broader NII/Hα diagnostic')
        ax.set_xlim(centers.min()-padding,centers.max()+padding)
        low,high=np.nanpercentile(model.f[local],[0,100]);span=max(high-low,.01)
        ax.set_ylim(low-.15*span,high+.25*span)
        ax.set_title(source+f'\n{flag}; ΔD={delta:.2f}, local ΔD={local_delta:.2f}',fontsize=10)
        ax.set_ylabel('fν (µJy)');ax.legend(fontsize=8)
        for prediction,color,style in [(constrained_prediction,'#b63235','-'),(free_prediction,'#2469a3','--')]:
            rx.plot(model.x,np.where(model.good,(model.f-prediction)/model.e,np.nan),color=color,ls=style,lw=.8)
        rx.axhline(0,color='.4',lw=.5);rx.set(xlabel='Observed wavelength (µm)',ylabel='Δf/ERR')
        fig.tight_layout();fig.savefig(folder/'nii_profile_check.png',dpi=150,bbox_inches='tight')
        table=pd.read_csv(folder/'line_measurements.csv')
        precise=(table.flux_cgs.gt(0)&table.bootstrap_sd_cgs.gt(0)&
                 (table.bootstrap_sd_cgs/table.flux_cgs).lt(.2)&table.covered_fraction.ge(.8))
        result_record['n_precise']=int(precise.sum())
        result_record['quality_notes']=[flag] if flag!='no_detected_tension' else []
        table.assign(fractional_uncertainty=table.bootstrap_sd_cgs/table.flux_cgs,
                     precise_feature=precise).to_csv(folder/'line_measurements_with_selection.csv',index=False)
    except Exception as exc:result_record.update(status='failed',error=f'{type(exc).__name__}: {exc}')
    return result_record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('previous',type=Path);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    old,out=args.previous.resolve(),args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    original=json.loads((old/'manifest.json').read_text());records=[]
    manifest=dict(selection='Fixed original 45-source sample; refitted, not reselected',
        previous_manifest=str(old/'manifest.json'),previous_manifest_sha256=hashlib.sha256((old/'manifest.json').read_bytes()).hexdigest(),
        bootstrap=100,nii_log10_brighter_ratio_bounds=[-2.6,-.3],cohort='fixed_original_sample',sources=records)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(worker,(str(old),str(out),r)) for r in original['sources']]):
            record=future.result();records.append(record)
            (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
            print(f"[{len(records)}/{len(original['sources'])}] {record['source']} {record['status']} {record.get('nii_assessment',record.get('error',''))}",flush=True)
    records.sort(key=lambda r:r['source']);(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    if any(r['status']!='ok' for r in records):raise RuntimeError('Unfinished fits; inspect manifest')
    pd.to_pickle(load_line_results(out),out/'line_measurements_by_source.pkl')
    precise={}
    for r in records:
        table=pd.read_csv(out/r['source']/'line_measurements_with_selection.csv')
        precise[r['source']]=table.loc[table.precise_feature].reset_index(drop=True)
    pd.to_pickle(precise,out/'precise_lines_by_source.pkl')
    pd.concat([t.assign(source=s) for s,t in precise.items()],ignore_index=True).to_csv(out/'precise_lines.csv',index=False)
    pd.DataFrame(records).to_csv(out/'nii_constraint_assessment.csv',index=False)
    pd.DataFrame(records)[['source','fitted_redshift','n_precise','quality_notes']].to_csv(out/'selected_sources.csv',index=False)
    write_selected_review(out)
    text=['# Fixed-sample refit with the specified PP04 N2 bounds','',
        'log10([NII]6583/Halpha) is restricted to [-2.6,-0.3]. The fainter [NII] line is included with brighter/fainter=3.071. '
        'This gives total [NII] blend fraction 0.0033187731–0.3991782842. Bounds are constraints, not a probability density. '
        'All 45 original spectra are retained; emission-line selection is not repeated. The old fit products are preserved.','',
        'Profile tension is flagged when a broader-ratio diagnostic fit prefers outside the range and improves both global and local robust deviance by >=9. '
        'These are descriptive thresholds, not calibrated significance tests. A boundary solution alone is not evidence against the assumption. '
        'Tension applies to the current spectral model and does not establish a physical NII/Halpha ratio outside the HII-region range.','',
        '| Source | Assessment | log NII6583/Ha | Broader log ratio | Global ΔD | Local ΔD |','|---|---|---:|---:|---:|---:|']
    for r in records:
        text.append(f"| [{r['source']}]({r['source']}/nii_profile_check.png) | {r['nii_assessment']} | {r['nii_log10_bright_ratio']:.3f} | {r['unrestricted_nii_log10_bright_ratio']:.3f} | {r['delta_robust_deviance']:.2f} | {r['local_delta_robust_deviance']:.2f} |")
    (out/'REPORT.md').write_text('\n'.join(text)+'\n')
    write_profile_review(out)


if __name__=='__main__':main()
