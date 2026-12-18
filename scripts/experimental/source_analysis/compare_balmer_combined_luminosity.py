#!/usr/bin/env python3
"""Infer intrinsic Halpha with Balmer alone versus Balmer plus Paschen.

Fit a common case-B amplitude and CCM89 Av in flux space using the full
joint-bootstrap covariance. Refit every bootstrap draw and NII endpoint.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import astropy.units as u
from astropy.cosmology import Planck18
from dust_extinction.parameter_averages import CCM89


def fit_model(flux, ratio, attenuation, covariance, start=None):
    """GLS with log intrinsic flux and unconstrained (including negative) Av."""
    eigenvalues, eigenvectors=np.linalg.eigh(covariance)
    if eigenvalues.min()<=0:raise ValueError('Non-positive-definite covariance')
    whiten=(eigenvectors/np.sqrt(eigenvalues)).T
    def model(p):
        return ratio*np.exp(np.clip(p[0]-.4*np.log(10)*attenuation*p[1],-700,700))
    def fun(p):return whiten@(model(p)-flux)
    def jac(p):
        m=model(p)
        return whiten@np.column_stack([m,-.4*np.log(10)*attenuation*m])
    amp=np.log(max(np.median(flux/ratio),1e-8))
    seeds=[np.array([amp,0.]), np.array([amp+3.,5.]),np.array([amp-3.,-5.])] if start is None else [start]
    fits=[least_squares(fun,s,jac=jac,max_nfev=1000,ftol=1e-10,xtol=1e-10,gtol=1e-10) for s in seeds]
    valid=[f for f in fits if f.success and np.isfinite(f.cost)]
    if not valid:raise RuntimeError('Dust/luminosity fit did not converge')
    fit=min(valid,key=lambda f:f.cost)
    return fit.x,float(2*fit.cost),model(fit.x)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('inputs',type=Path);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();root=args.inputs.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    data=pd.read_csv(root/'hydrogen_fluxes.csv');ha=pd.read_csv(root/'Halpha_fluxes.csv').set_index('source')
    bootstrap=pd.read_pickle(root/'hydrogen_bootstrap_samples_by_source.pkl')
    manifest={r['source']:r for r in json.loads((root.parent/'manifest.json').read_text())['sources']}
    law=CCM89(Rv=3.1);rows=[];excluded=[];residuals=[];saved={}; identifiers={s:i+1 for i,s in enumerate(sorted(ha.index))}
    for source,g in data.groupby('source'):
        t=g.set_index('feature'); det=t.loc[t.detected & t.covered_fraction.ge(.8)]
        balmer=[n for n in det.index if str(det.loc[n,'hydrogen_label']).endswith('_2')]
        paschen=[n for n in det.index if n.startswith('Pa')]
        if len(balmer)<2 or not paschen:
            excluded.append(dict(source=source,n_balmer=len(balmer),n_paschen=len(paschen),reason='Need >=2 detected Balmer lines and >=1 detected Paschen line'));continue
        distance=4*np.pi*Planck18.luminosity_distance(manifest[source]['fitted_redshift']).to_value(u.cm)**2
        offset=np.log10(distance*1e-17)
        row=dict(source=source,plot_id=identifiers[source],redshift=manifest[source]['fitted_redshift'],n_balmer=len(balmer),n_paschen=len(paschen),
                 balmer_lines=';'.join(balmer),paschen_lines=';'.join(paschen),quality_notes=';'.join(manifest[source].get('quality_notes',[])))
        cache=np.load(root/source/'endpoint_parameters.npz');names=cache['parameter_names'].tolist();draw_results={}
        for method,features in [('balmer',balmer),('combined',balmer+paschen)]:
            flux=t.loc[features,'flux_cgs'].to_numpy()/1e-17
            samples=bootstrap[source][features].to_numpy()/1e-17
            covariance=np.cov(samples,rowvar=False,ddof=1)
            ratio=t.loc[features,'intrinsic_relative_Halpha'].to_numpy()
            attenuation=np.array(law(t.loc[features,'rest_wave_um'].to_numpy()*u.um))
            best,chi2,predicted=fit_model(flux,ratio,attenuation,covariance)
            row[method+'_Av']=best[1];row[method+'_logL']=best[0]/np.log(10)+offset
            row[method+'_chi2']=chi2;row[method+'_dof']=len(features)-2
            row[method+'_covariance_condition']=np.linalg.cond(covariance)
            fits=np.array([fit_model(f,ratio,attenuation,covariance,start=best)[0] for f in samples])
            draws=np.column_stack([fits[:,0]/np.log(10)+offset,fits[:,1]])
            draw_results[method]=draws
            for j,name in enumerate(['logL','Av']):
                row[method+'_'+name+'_q16'],row[method+'_'+name+'_q84']=np.quantile(draws[:,j],[.16,.84])
            for label in ['Halpha_low','Halpha_high']:
                endpoint=cache[label+'_parameters'];ef=[]
                for n in features:
                    f=endpoint[names.index('Halpha_NII_total' if n=='Halpha' else n)]
                    if n=='Halpha':
                        f*=1-endpoint[names.index('NII_fraction')]
                        np.testing.assert_allclose(f*1e-17,ha.loc[source,label],rtol=1e-12,atol=0)
                    ef.append(f)
                fit,_,_=fit_model(np.array(ef),ratio,attenuation,covariance)
                row[label+'_'+method+'_logL']=fit[0]/np.log(10)+offset
                row[label+'_'+method+'_Av']=fit[1]
            for n,observed,pred,sigma in zip(features,flux,predicted,np.sqrt(np.diag(covariance))):
                residuals.append(dict(source=source,method=method,feature=n,observed_flux_cgs=observed*1e-17,predicted_flux_cgs=pred*1e-17,residual_over_marginal_sd=(observed-pred)/sigma))
        diff=draw_results['combined']-draw_results['balmer']
        for j,name in enumerate(['logL','Av']):
            row['delta_'+name]=row['combined_'+name]-row['balmer_'+name]
            row['delta_'+name+'_q16'],row['delta_'+name+'_q84']=np.quantile(diff[:,j],[.16,.84])
            for label in ['Halpha_low','Halpha_high']:row[label+'_delta_'+name]=row[label+'_combined_'+name]-row[label+'_balmer_'+name]
        row['logL_correlation']=np.corrcoef(draw_results['balmer'][:,0],draw_results['combined'][:,0])[0,1]
        saved[source]=pd.DataFrame(dict(balmer_logL=draw_results['balmer'][:,0],combined_logL=draw_results['combined'][:,0],balmer_Av=draw_results['balmer'][:,1],combined_Av=draw_results['combined'][:,1],delta_logL=diff[:,0],delta_Av=diff[:,1]))
        rows.append(row)
    result=pd.DataFrame(rows);result.to_csv(out/'comparison.csv',index=False)
    pd.DataFrame(excluded).to_csv(out/'excluded_sources.csv',index=False)
    pd.DataFrame(residuals).to_csv(out/'line_residuals.csv',index=False)
    pd.DataFrame([dict(plot_id=identifiers[s],source=s) for s in sorted(ha.index)]).to_csv(out/'source_key.csv',index=False)
    pd.to_pickle(saved,out/'joint_bootstrap_results.pkl')
    plt.rcParams.update({'font.size':11,'axes.labelsize':12})
    palette=plt.get_cmap('tab20')
    handles=[Line2D([],[],marker='o',color='.4',ls='',markersize=9,label='Hα_best; bars: bootstrap 16–84%'),Line2D([],[],marker='v',color='.4',ls='',markersize=5,label='Hα_low refit'),Line2D([],[],marker='^',color='.4',ls='',markersize=5,label='Hα_high refit')]
    def points(ax,x,y):
        for r in result.to_dict('records'):
            c=palette((r['plot_id']-1)%20)
            ax.plot([r['Halpha_low_'+x],r[x],r['Halpha_high_'+x]],[r['Halpha_low_'+y],r[y],r['Halpha_high_'+y]],c=c,lw=.8,alpha=.65)
            ax.hlines(r[y],r[x+'_q16'],r[x+'_q84'],color=c,lw=1.2)
            ax.vlines(r[x],r[y+'_q16'],r[y+'_q84'],color=c,lw=1.2)
            ax.scatter(r[x],r[y],s=85,c=[c],edgecolor='black',lw=.6,zorder=4)
            for label,marker in [('Halpha_low','v'),('Halpha_high','^')]:ax.scatter(r[label+'_'+x],r[label+'_'+y],s=28,marker=marker,c=[c],edgecolor='black',lw=.4,zorder=5)
            ax.annotate(str(r['plot_id']),(r[x],r[y]),xytext=(5,5),textcoords='offset points',fontsize=8)
        ax.grid(alpha=.18)
    fig,ax=plt.subplots(figsize=(8.5,8.5));points(ax,'balmer_logL','combined_logL')
    lo=min(ax.get_xlim()+ax.get_ylim());hi=max(ax.get_xlim()+ax.get_ylim())
    ax.plot([lo,hi],[lo,hi],'--',c='.4',lw=1);ax.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='log₁₀ intrinsic L(Hα): Balmer only [erg s⁻¹]',ylabel='log₁₀ intrinsic L(Hα): Balmer + Paschen [erg s⁻¹]',title=f'Effect of adding Paschen lines ({len(result)} spectra)');ax.set_aspect('equal')
    fig.legend(handles=handles,loc='lower center',ncol=1,frameon=False);fig.tight_layout(rect=(0,.13,1,1))
    for ext in ['png','pdf']:fig.savefig(out/f'balmer_vs_balmer_paschen.{ext}',dpi=190)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(14,6.7))
    ax=axes[0];points(ax,'balmer_Av','combined_Av');lo=min(ax.get_xlim()+ax.get_ylim());hi=max(ax.get_xlim()+ax.get_ylim())
    ax.plot([lo,hi],[lo,hi],'--',c='.4');ax.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Aᵥ: Balmer only [mag]',ylabel='Aᵥ: Balmer + Paschen [mag]')
    ax=axes[1];points(ax,'balmer_Av','delta_logL');ax.axhline(0,ls='--',c='.4');ax.set(xlabel='Aᵥ: Balmer only [mag]',ylabel='Δ log₁₀ L(Hα): adding Paschen [dex]')
    fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False);fig.suptitle('Changes in dust attenuation and intrinsic luminosity');fig.tight_layout(rect=(0,.10,1,.95))
    for ext in ['png','pdf']:fig.savefig(out/f'changes_with_paschen.{ext}',dpi=180)
    plt.close(fig)
    summary=dict(n_spectra=len(result),median_delta_logL=float(result.delta_logL.median()),median_luminosity_ratio=float(10**result.delta_logL.median()),
                 median_delta_Av=float(result.delta_Av.median()),difference_16_84_intervals_excluding_zero=int(((result.delta_logL_q16>0)|(result.delta_logL_q84<0)).sum()),
                 max_covariance_condition=float(result[['balmer_covariance_condition','combined_covariance_condition']].max().max()))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    report=f'''# Balmer-only versus Balmer + Paschen

Purpose: test how inferred intrinsic Hα luminosity changes when Paschen information is added to the same Balmer data. This replaces the earlier line-pair comparison as the answer to the user's question.

![Luminosity](balmer_vs_balmer_paschen.png)

![Changes](changes_with_paschen.png)

Both models fit two free parameters: intrinsic Hα flux and Av, with F_line = F_Hα,intrinsic × r_caseB × 10^(-0.4 Av Aλ/Av). One fit uses all detected Balmer lines; the other uses those identical Balmer lines plus all detected Paschen lines. CCM89 Rv=3.1 and the supplied case-B ratios at T=15000 K, ne=100 cm⁻³ are fixed. Negative Av is allowed as a diagnostic. Planck18 distances use original fitted redshifts. Brackett lines are excluded. No stellar-absorption, slit-loss, or calibration corrections are added.

Generalized least squares fits in linear flux space use each source's full joint-bootstrap covariance, estimated from 100 original conditional refits. Covariances are held fixed for refitting all 100 joint bootstrap realizations and both endpoints. Large circles show fits to original best fluxes; bars show the 16–84% bootstrap estimator percentiles, which need not bracket the nominal estimator. Correlations between the two luminosity estimates are retained in the paired difference intervals in comparison.csv and joint_bootstrap_results.pkl. Covariance and chi-square diagnostics are descriptive, not calibrated goodness-of-fit probabilities.

Small downward/upward triangles show the full Halpha_low/high endpoint refits: all their Balmer and Paschen fluxes are propagated, keeping original line selection fixed. These sensitivity points have no additional statistical uncertainty estimates and are not confidence bounds. Numerical IDs map to source_key.csv; colors repeat. Original Hα quality flags remain in comparison.csv; no flagged spectra were discarded.

This first comparison uses detected lines only (S/N≥3, modeled-profile coverage≥0.8), requiring at least two Balmer lines and at least one Paschen line. Weak-line fitted amplitudes are not promoted to detections. Excluded spectra are listed separately. Incorporating nondetections requires their joint spectral likelihood; existing single-line limits do not supply that likelihood. Counts refer to spectra, not unique galaxies. Bootstrap errors are conditional on the original spectral model and omit case-B, attenuation-law, redshift and calibration uncertainties.

{summary['n_spectra']} spectra: median Δlog₁₀L = {summary['median_delta_logL']:.3f} dex (combined/Balmer factor {summary['median_luminosity_ratio']:.2f}); median ΔAv = {summary['median_delta_Av']:.3f} mag. {summary['difference_16_84_intervals_excluding_zero']} conditional 16–84% difference intervals exclude zero; these are not population significance tests. With a common Hα-to-SFR calibration, luminosity ratios equal SFR ratios.

line_residuals.csv records every observed/model flux and marginal standardized residual. Inspecting these residuals is the next check for whether CCM/case B can fit all lines consistently; a compromise luminosity alone does not establish that the model fits.

Reproduce with scripts/experimental/source_analysis/compare_balmer_combined_luminosity.py INPUT_DIRECTORY --output OUTPUT_DIRECTORY, using the project JWSTDP Python runtime. Original inputs and earlier plots are preserved.
'''
    (out/'REPORT.md').write_text(report)
    print(json.dumps(summary,indent=2));print(out)

if __name__=='__main__':main()
