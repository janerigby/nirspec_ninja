#!/usr/bin/env python3
"""Infer empirical HI attenuation curves with zero attenuation at 2.8 micron.

Uses the selected source-ID line-fit dictionary and its full saved bootstrap
samples. Case B emissivities come from PyNeb (15000 K, 100 cm^-3). No stellar
absorption correction or partial-covering dust model is applied.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting.attenuation import fit_attenuation_shape, normalize_attenuation, attenuation_slope, attenuation_polynomial

TRANSITIONS = {
    'Hepsilon':('7_2',.3971195),'Hdelta':('6_2',.4102892),
    'Hgamma':('5_2',.4341684),'Hbeta':('4_2',.4862683),
    'Halpha_NII_total':('3_2',.656461),
    'Paepsilon':('8_3',.954865),'Padelta':('7_3',1.00522),
    'Pagamma':('6_3',1.094116),'Pabeta':('5_3',1.282157),
    'Paalpha':('4_3',1.87561),'Brepsilon':('9_4',1.81792),
    'Br10':('10_4',1.73669),'Br11':('11_4',1.68111),'Br12':('12_4',1.64117),
}


def case_b_consistency(inputs, fit_root, out):
    """Test blue/red ratios directly, before any attenuation-shape inference."""
    checks=[]
    for source,lines in inputs.loc[inputs.detected].groupby('source'):
        lines=lines.sort_values('rest_wave_um')
        cache=np.load(fit_root/source/'fit_parameters.npz')
        names=cache['parameter_names'].tolist();draws=[]
        for feature in lines.feature:
            draw=cache['samples'][:,names.index(feature)].copy()
            if feature=='Halpha_NII_total':draw*=1-cache['samples'][:,names.index('NII_fraction')]
            draws.append(draw)
        covariance=np.atleast_2d(np.cov(np.column_stack(draws),rowvar=False))
        flux=lines.flux_cgs.to_numpy()/1e-17;intrinsic=lines.intrinsic_relative_Halpha.to_numpy()
        features=lines.feature.tolist()
        for i in range(len(lines)):
            for j in range(i+1,len(lines)):
                observed=flux[i]/flux[j];case_b=intrinsic[i]/intrinsic[j]
                variance=(covariance[i,i]/flux[i]**2+covariance[j,j]/flux[j]**2
                          -2*covariance[i,j]/(flux[i]*flux[j]))
                sd=np.sqrt(max(variance,0))
                checks.append(dict(source=source,blue_line=features[i],red_line=features[j],
                    observed_ratio=observed,caseB_ratio=case_b,observed_over_caseB=observed/case_b,
                    log_ratio_excess_over_delta_method_SD=float(np.log(observed/case_b)/sd) if sd>0 else np.nan))
    table=pd.DataFrame(checks)
    table.to_csv(out/'caseB_monotonicity_checks.csv',index=False)
    return table


def main():
    import pyneb as pn
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('line_results',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--bootstrap',type=int,default=100)
    parser.add_argument('--refresh',action='store_true',help='Redraw saved curves without refitting')
    parser.add_argument('--inputs-only',action='store_true',help='Export updated HI measurements without fitting curves')
    parser.add_argument('--emissivities',type=Path,help='Use separately exported, provenance-tagged PyNeb emissivities')
    args=parser.parse_args()
    root,out=args.line_results.resolve(),args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if args.refresh:
        render_figure(out)
        return
    if args.emissivities:
        atomic=json.loads(args.emissivities.read_text())
    else:
        hydrogen=pn.RecAtom('H',1,case='B')
        halpha=hydrogen.getEmissivity(tem=15000,den=100,label='3_2')
        atomic=dict(pyneb_version=pn.__version__,atomic_data=hydrogen.recFitsFile,
            temperature_K=15000,density_cm3=100,case='B',
            ratios={name:float(hydrogen.getEmissivity(tem=15000,den=100,label=label)/halpha)
                    for name,(label,wave) in TRANSITIONS.items()})
    (out/'caseB_emissivities.json').write_text(json.dumps(atomic,indent=2)+'\n')
    tables=pd.read_pickle(root/'line_measurements_by_source.pkl')
    source_records=[];measurements=[];curves=[]
    grid=np.linspace(.35,2.8,500)
    for source,table in tables.items():
        cache=np.load(root/source/'fit_parameters.npz')
        names=cache['parameter_names'].tolist();samples=cache['samples'];best=cache['best']
        chosen=[];draws=[]
        for row in table.itertuples():
            if row.feature not in TRANSITIONS:continue
            index=names.index(row.feature)
            flux=best[index];draw=samples[:,index].copy()
            if row.feature=='Halpha_NII_total':
                fraction=names.index('NII_fraction');flux*=1-best[fraction];draw*=1-samples[:,fraction]
            sd=float(draw.std(ddof=1));snr=float(flux/sd) if sd>0 else np.nan
            used=bool(snr>=3 and row.covered_fraction>=.8)
            record=dict(source=source,feature=row.feature,hydrogen_label=TRANSITIONS[row.feature][0],
                rest_wave_um=TRANSITIONS[row.feature][1],flux_cgs=float(flux*1e-17),
                uncertainty_cgs=sd*1e-17,snr=snr,covered_fraction=row.covered_fraction,detected=used,
                intrinsic_relative_Halpha=atomic['ratios'][row.feature])
            measurements.append(record)
            if used:chosen.append(record);draws.append(draw)
        status=dict(source=source,n_detected_hi=len(chosen),status='not_fitted',reason='')
        source_records.append(status)
        if args.inputs_only:continue
        if len(chosen)<5:
            status['reason']='Fewer than five HI lines for a four-parameter empirical curve';continue
        waves=np.array([r['rest_wave_um'] for r in chosen])
        if waves.min()>.44 or waves.max()<.55:
            status['reason']='Detected wavelengths do not bracket B and V; optical normalization would be extrapolated';continue
        flux=np.array([r['flux_cgs']/1e-17 for r in chosen])
        intrinsic=np.array([r['intrinsic_relative_Halpha'] for r in chosen])
        draws=np.column_stack(draws);covariance=np.cov(draws,rowvar=False)
        try:
            fit=fit_attenuation_shape(waves,flux,intrinsic,covariance)
            if fit['jacobian_rank']<4:raise ValueError('Attenuation fit has a rank-deficient Jacobian')
            kquad,rvquad,ebv=normalize_attenuation(grid,fit['coefficients'],waves.max())
            klin,rvlin,_=normalize_attenuation(grid,fit['coefficients'],waves.max(),extrapolation='linear')
            support=(grid>=waves.min()) & (grid<=waves.max())
            realized=[];bootstrap_failures=[]
            for i,draw in enumerate(draws[:args.bootstrap]):
                try:
                    refit=fit_attenuation_shape(waves,draw,intrinsic,covariance,start=fit['parameters'])
                    cq,rq,eb=normalize_attenuation(grid,refit['coefficients'],waves.max())
                    cl,rl,_=normalize_attenuation(grid,refit['coefficients'],waves.max(),extrapolation='linear')
                    realized.append(np.r_[eb,rq,rl,cq,cl])
                except (ValueError,RuntimeError) as exc:
                    bootstrap_failures.append(dict(draw=i,error=str(exc)))
            realized=np.asarray(realized)
            if len(realized)<max(20,.8*min(args.bootstrap,len(draws))):
                raise ValueError('Too few valid attenuation bootstrap refits')
            sigma_ebv=float(realized[:,0].std(ddof=1))
            status.update(status='fitted',reason='',chi2=fit['chi2'],dof=fit['dof'],
                ebv=ebv,ebv_sd=sigma_ebv,Rv_quadratic=rvquad,Rv_linear=rvlin,
                rest_wave_min_um=float(waves.min()),rest_wave_max_um=float(waves.max()),
                coefficients=fit['coefficients'].tolist(),bootstrap_success=len(realized),
                bootstrap_failures=bootstrap_failures)
            # Near-zero reddening makes division by E(B-V) uninformative.
            status['normalization_significant']=bool(ebv>3*sigma_ebv)
            if not status['normalization_significant']:
                status['reason']='E(B-V) is not >3 bootstrap SD; normalized curve is unstable'
            result=pd.DataFrame(dict(rest_wave_um=grid,within_measured_support=support,
                k_quadratic=kquad,k_linear=klin,
                k_quadratic_q16=np.quantile(realized[:,3:3+len(grid)],.16,axis=0),
                k_quadratic_q84=np.quantile(realized[:,3:3+len(grid)],.84,axis=0),
                k_linear_q16=np.quantile(realized[:,3+len(grid):],.16,axis=0),
                k_linear_q84=np.quantile(realized[:,3+len(grid):],.84,axis=0)))
            result.to_csv(out/f'{source}_attenuation.csv',index=False)
            np.savez_compressed(out/f'{source}_bootstrap.npz',values=realized,rest_wave_um=grid)
            curves.append((status,result))
            print(source,status['status'],f'E(B-V)={ebv:.3g} +/- {sigma_ebv:.3g}',flush=True)
        except Exception as exc:
            status.update(status='failed',reason=f'{type(exc).__name__}: {exc}')
            print(source,status['reason'],flush=True)
    pd.DataFrame(measurements).to_csv(out/'hydrogen_lines.csv',index=False)
    if args.inputs_only:
        print(f'Saved hydrogen measurements for {len(tables)} source spectra',flush=True)
        return
    pd.DataFrame(source_records).drop(columns=['coefficients','bootstrap_failures'],errors='ignore').to_csv(out/'source_status.csv',index=False)
    manifest=dict(reference='Reddy et al. DOI 10.3847/1538-4357/ae38da Sections 4.1 and 4.4',
        zero_attenuation_wavelength_um=2.8,extrapolations=['quadratic','linear'],caseB=atomic,
        stellar_absorption_correction=False,covering_fraction_model=False,minimum_detection_snr=3,
        profile_coverage_minimum=.8,minimum_lines=5,
        empirical_curve='Derivative with respect to inverse wavelength is the square of a quadratic; four free parameters including amplitude. Generalized least squares in flux space.',
        covariance='Full conditional bootstrap feature-flux covariance; Halpha deblended draw by draw using NII_fraction.',
        sample=str(root/'manifest.json'),sample_sha256=hashlib.sha256((root/'manifest.json').read_bytes()).hexdigest(),
        sources=source_records)
    (out/'attenuation_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    render_figure(out)
    print(f'{len(curves)} fitted curves; {sum(s["normalization_significant"] for s,t in curves)} with significant normalization; {len(source_records)} input spectra',flush=True)


def render_figure(out):
    out=Path(out)
    manifest=json.loads((out/'attenuation_manifest.json').read_text())
    source_records=manifest['sources']
    curves=[(s,pd.read_csv(out/f'{s["source"]}_attenuation.csv'))
            for s in source_records if s['status']=='fitted']
    if not curves:
        raise ValueError('No constrained empirical curves to plot')
    grid=curves[0][1].rest_wave_um.to_numpy()
    tail_records=[]
    for s,t in curves:
        longest=s['rest_wave_max_um'];mu_long=1/longest;mu_zero=1/2.8
        slope=attenuation_slope(mu_long,np.asarray(s['coefficients']),mu_long)/s['ebv']
        for wave in np.linspace(longest,2.8,100):
            tail_records.append(dict(source=s['source'],rest_wave_um=wave,
                k_quadratic=slope/(2*(mu_long-mu_zero))*(1/wave-mu_zero)**2,
                k_linear=slope*(1/wave-mu_zero)))
    pd.DataFrame(tail_records).to_csv(out/'normalization_extrapolations.csv',index=False)
    # Plot only empirical support, never presenting the polynomial extrapolation as data.
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from dust_extinction.parameter_averages import CCM89
    from dust_extinction.averages import G03_SMCBar
    import astropy.units as u
    from extinction import calzetti00
    fig=Figure(figsize=(13,6));FigureCanvasAgg(fig)
    axes=fig.subplots(1,2,sharey=True)
    accepted=[(s,t) for s,t in curves if s['normalization_significant']]
    poor=[s for s,t in accepted if s['chi2']/s['dof']>3]
    for ax,mode,title in zip(axes,['quadratic','linear'],['Quadratic extrapolation','Linear extrapolation']):
        for s,t in accepted:
            support=t.within_measured_support.to_numpy()
            ax.plot(grid,np.where(support,t[f'k_{mode}'],np.nan),color='#9b80bb',alpha=.45,lw=.9)
            longest=s['rest_wave_max_um'];mu_long=1/longest;mu_zero=1/2.8
            derivative=attenuation_slope(mu_long,np.asarray(s['coefficients']),mu_long)/s['ebv']
            tail=grid>=longest
            if mode=='linear':
                extrapolated=derivative*(1/grid-mu_zero)
            else:
                extrapolated=derivative/(2*(mu_long-mu_zero))*(1/grid-mu_zero)**2
            ax.plot(grid,np.where(tail,extrapolated,np.nan),color='#9b80bb',alpha=.35,lw=.8,ls='--')
        if accepted:
            # Use a fixed membership for the mean, restricted to common data support.
            common=np.logical_and.reduce([t.within_measured_support.to_numpy() for s,t in accepted])
            values=np.stack([t[f'k_{mode}'].to_numpy() for s,t in accepted])
            mean=values.mean(axis=0)
            mean_label=f'Illustrative mean ({len(accepted)} fits)' if poor else f'Sample mean ({len(accepted)} spectra)'
            ax.plot(grid,np.where(common,mean,np.nan),color='#c43134',lw=2.5,label=mean_label)
            rng=np.random.default_rng(20261203)
            caches=[np.load(out/f'{s["source"]}_bootstrap.npz')['values'] for s,t in accepted]
            begin=3 if mode=='quadratic' else 3+len(grid)
            simulations=[]
            for trial in range(1000):
                indices=rng.integers(0,len(accepted),len(accepted))
                simulations.append(np.mean([caches[i][rng.integers(len(caches[i])),begin:begin+len(grid)]
                                            for i in indices],axis=0))
            lower,upper=np.quantile(simulations,[.16,.84],axis=0)
            ax.fill_between(grid,np.where(common,lower,np.nan),np.where(common,upper,np.nan),
                            color='#c43134',alpha=.15,lw=0)
            pd.DataFrame(dict(rest_wave_um=grid,within_common_support=common,mean_k=mean,
                bootstrap_q16=lower,bootstrap_q84=upper)).to_csv(out/f'mean_{mode}.csv',index=False)
        reference_grid=grid[grid<=2.2]
        ax.plot(reference_grid,CCM89(Rv=3.1)(reference_grid*u.um)*3.1,color='#2466a0',label='Galactic (CCM89)')
        smc=G03_SMCBar()
        ax.plot(reference_grid,smc(reference_grid*u.um)*smc.Rv,color='#2466a0',ls='--',label='SMC (G03)')
        ax.plot(reference_grid,calzetti00(reference_grid*1e4,4.05,4.05),color='#2466a0',ls=':',label='Calzetti (2000)')
        ax.axhline(0,color='.5',lw=.5)
        ax.plot([2.8],[0],marker='o',color='.35',ms=3,label='Zero anchor (assumed)')
        ax.set(xlim=(.35,2.85),xlabel='Rest wavelength (µm)',title=title)
        ax.legend(fontsize=8)
    axes[0].set_ylabel('Nebular attenuation k(λ)')
    for ax in axes:
        ax.set_ylim(0,22)
    fig.suptitle('Exploratory attenuation curves: Case B; S/N ≥ 3; zero at 2.8 µm',fontsize=12)
    if poor:
        badness=', '.join(f"{s['chi2']/s['dof']:.1f}" for s in poor)
        fig.text(.5,.925,f'Poor hydrogen-flux fits (χ²/dof = {badness}); the mean is illustrative, not a reliable sample attenuation law.',
                 ha='center',fontsize=10,color='#9b2323')
    fig.text(.5,.01,'No partial-covering model or stellar-absorption correction. Solid: measured support; dashed: normalization extrapolation.\n'
        'Display subset requires E(B−V) / bootstrap SD > 3; all fitted cases are shown separately.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.075,1,.89 if poor else .95))
    fig.savefig(out/'attenuation_curves.png',dpi=180,bbox_inches='tight')
    fig.savefig(out/'attenuation_curves.svg',bbox_inches='tight')
    # Show every fitted curve separately, including weak/unstable normalizations.
    diagnostic=Figure(figsize=(13,3.1*np.ceil(len(curves)/3)));FigureCanvasAgg(diagnostic)
    panels=diagnostic.subplots(int(np.ceil(len(curves)/3)),3,squeeze=False)
    for ax,(s,t) in zip(panels.flat,curves):
        support=t.within_measured_support.to_numpy()
        for mode,color in [('quadratic','#9b80bb'),('linear','#c43134')]:
            ax.plot(grid,np.where(support,t[f'k_{mode}'],np.nan),color=color,lw=1,label=mode)
            ax.fill_between(grid,np.where(support,t[f'k_{mode}_q16'],np.nan),
                np.where(support,t[f'k_{mode}_q84'],np.nan),color=color,alpha=.12,lw=0)
        ax.set_title(s['source']+f"\nE(B−V)={s['ebv']:.3g} ± {s['ebv_sd']:.3g}",fontsize=8)
        ax.set(xlim=(.35,2.2),xlabel='Rest wavelength (µm)',ylabel='k(λ)')
        ax.set_ylim(0,22)
        ax.tick_params(labelsize=7)
        if not s['normalization_significant']:
            ax.text(.03,.04,'Unstable normalization',transform=ax.transAxes,fontsize=8,color='#a22')
    for ax in list(panels.flat)[len(curves):]:ax.set_visible(False)
    panels.flat[0].legend(fontsize=7)
    diagnostic.tight_layout()
    diagnostic.savefig(out/'all_curve_diagnostics.png',dpi=150,bbox_inches='tight')
    # Directly inspect the data-model mismatch rather than only normalized curves.
    inputs=pd.read_csv(out/'hydrogen_lines.csv')
    fit_root=Path(manifest['sample']).parent
    consistency=case_b_consistency(inputs,fit_root,out)
    residual_records=[]
    residual_figure=Figure(figsize=(13,3.1*np.ceil(len(curves)/3)));FigureCanvasAgg(residual_figure)
    residual_axes=residual_figure.subplots(int(np.ceil(len(curves)/3)),3,squeeze=False)
    for ax,(s,t) in zip(residual_axes.flat,curves):
        lines=inputs.loc[inputs.source.eq(s['source']) & inputs.detected].copy()
        cache=np.load(fit_root/s['source']/'fit_parameters.npz')
        names=cache['parameter_names'].tolist();bootstrap=cache['samples'];draws=[]
        for feature in lines.feature:
            draw=bootstrap[:,names.index(feature)].copy()
            if feature=='Halpha_NII_total':draw*=1-bootstrap[:,names.index('NII_fraction')]
            draws.append(draw)
        covariance=np.cov(np.column_stack(draws),rowvar=False)
        waves=lines.rest_wave_um.to_numpy();observed=lines.flux_cgs.to_numpy()/1e-17
        intrinsic=lines.intrinsic_relative_Halpha.to_numpy()
        attenuation=attenuation_polynomial(1/waves,np.asarray(s['coefficients']),1/waves.max())
        unit_model=intrinsic*10**(-.4*attenuation)
        inverse_model=np.linalg.solve(covariance,unit_model)
        amplitude=float(inverse_model@observed/(inverse_model@unit_model))
        predicted=amplitude*unit_model;sd=np.sqrt(covariance.diagonal())
        ratio=observed/predicted
        ax.errorbar(waves,ratio,yerr=sd/predicted,fmt='o',ms=3,color='.25',capsize=2)
        ax.axhline(1,color='#b33',lw=.8)
        ax.set_title(s['source']+f"\nχ²/dof={s['chi2']:.1f}/{s['dof']}",fontsize=8)
        ax.set(xlabel='Rest wavelength (µm)',ylabel='Observed / fitted flux',xlim=(.35,2.))
        lower=min(float(np.min(ratio-sd/predicted)),1.)
        upper=max(float(np.max(ratio+sd/predicted)),1.)
        span=max(upper-lower,.1)
        ax.set_ylim(lower-.08*span,upper+.20*span)
        ax.tick_params(labelsize=7)
        for i,(_,line) in enumerate(lines.iterrows()):
            label=line.feature.replace('_NII_total','').replace('epsilon','ε').replace('delta','δ').replace('gamma','γ').replace('beta','β').replace('alpha','α')
            ax.annotate(label,(waves[i],ratio[i]),xytext=(0,6),textcoords='offset points',rotation=45,fontsize=6)
            residual_records.append(dict(source=s['source'],feature=line.feature,rest_wave_um=waves[i],
                observed_flux_cgs=observed[i]*1e-17,predicted_flux_cgs=predicted[i]*1e-17,
                observed_over_predicted=ratio[i],marginal_residual_sigma=(observed[i]-predicted[i])/sd[i]))
    for ax in list(residual_axes.flat)[len(curves):]:ax.set_visible(False)
    residual_figure.tight_layout()
    residual_figure.savefig(out/'hydrogen_flux_residuals.png',dpi=150,bbox_inches='tight')
    pd.DataFrame(residual_records).to_csv(out/'hydrogen_flux_residuals.csv',index=False)
    lines=['# Hydrogen attenuation curves','',
        f'{len(source_records)} input spectra; {len(curves)} empirical curves fitted; {len(accepted)} satisfy E(B−V)>3 bootstrap SD for the primary figure and mean.','',
        ('The displayed fits fail to reproduce the hydrogen fluxes within their quoted statistical uncertainties. Their mean is an illustration of the fitting procedure, not a reliable measured sample attenuation law. Inspect the flux residuals before interpreting dust properties.' if poor else ''),'',
        '![Attenuation curves](attenuation_curves.png)','',
        'Light purple: individual curves; dashed purple extensions show only the normalization extrapolation. Red: equal-weight mean over the common measured wavelength interval. Red shading includes conditional measurement uncertainty and source resampling (16th–84th bootstrap percentiles). The two panels use the quadratic and linear inverse-wavelength extrapolations of Reddy §4.4, anchored to zero attenuation at 2.8 µm. No covering-fraction model is used.','',
        '![All fitted curve diagnostics](all_curve_diagnostics.png)','',
        '![Observed to fitted hydrogen fluxes](hydrogen_flux_residuals.png)','',
        'All fitted curves are shown above, including unstable normalizations. Curves with fewer than five detected HI lines or without wavelength coverage bracketing B and V are not inferred. Their measurements and exclusion reasons remain in hydrogen_lines.csv and source_status.csv. The primary display and mean use the additional descriptive stability cut E(B−V) / bootstrap SD >3; this is not a calibrated significance test. Stellar absorption is ignored as requested; uncertainties do not include calibration, slit-loss, or continuum-model systematics. Unresolved H8+HeI and [SIII]+H14 totals are not isolated hydrogen measurements and are excluded. Halpha is deblended using the fitted NII_fraction and its full bootstrap covariance.','',
        '| Source | HI lines | E(B−V) | Bootstrap SD | Rv quadratic | Rv linear | χ²/dof | Status / reason |',
        '|---|---:|---:|---:|---:|---:|---:|---|']
    for s in source_records:
        fmt=lambda name: f'{s[name]:.3g}' if name in s else '—'
        chi=f"{s['chi2']:.1f}/{s['dof']}" if 'chi2' in s else '—'
        lines.append(f"| {s['source']} | {s['n_detected_hi']} | {fmt('ebv')} | {fmt('ebv_sd')} | {fmt('Rv_quadratic')} | {fmt('Rv_linear')} | {chi} | {s['status']}: {s['reason']} |")
    lines+=['','Atomic data and assumptions: caseB_emissivities.json and attenuation_manifest.json. Reference: Reddy et al., DOI 10.3847/1538-4357/ae38da, Sections 4.1 and 4.4.','']
    examples=consistency.loc[consistency.blue_line.eq('Hdelta') & consistency.red_line.eq('Hbeta')]
    if len(examples):
        example=examples.sort_values('log_ratio_excess_over_delta_method_SD',ascending=False).iloc[0]
        lines+=['## Direct Case B consistency check','',
            f"For {example.source}, fitted Hdelta/Hbeta is {example.observed_ratio:.4g}, compared with Case B {example.caseB_ratio:.4g}. "
            'Monotone dust attenuation lowers the blue/red ratio. An excess above Case B needs investigation before interpreting an attenuation law; this check does not identify its cause. '
            'All pairwise checks are in caseB_monotonicity_checks.csv. Their propagated log-ratio SD comparisons use the delta method and are not calibrated detection probabilities.','']
    (out/'REPORT.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
