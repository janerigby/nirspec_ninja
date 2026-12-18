#!/usr/bin/env python3
"""Compare intrinsic Halpha luminosities from Paschen and Balmer diagnostics.

Use original joint bootstraps for statistical errors and full fixed-NII
endpoint refits for sensitivity points. Never promote weak lines to detections.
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
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import astropy.units as u
from astropy.cosmology import Planck18
from dust_extinction.parameter_averages import CCM89


def infer(flux, ratios, k, anchor, blue, distance_factor):
    """Return Av and log10 intrinsic Halpha luminosity for a red/blue pair."""
    with np.errstate(divide='ignore', invalid='ignore'):
        av = 2.5*np.log10((flux[anchor]/flux[blue])/(ratios[anchor]/ratios[blue]))/(k[blue]-k[anchor])
        lum = np.log10(distance_factor*flux[anchor]/ratios[anchor]) + .4*k[anchor]*av
    return av, lum


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args=parser.parse_args(); root=args.inputs.resolve(); out=args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    data=pd.read_csv(root/'hydrogen_fluxes.csv')
    ha=pd.read_csv(root/'Halpha_fluxes.csv').set_index('source')
    draws=pd.read_pickle(root/'hydrogen_bootstrap_samples_by_source.pkl')
    records=json.loads((root.parent/'manifest.json').read_text())['sources']
    manifest={r['source']:r for r in records}
    law=CCM89(Rv=3.1); rows=[]; excluded=[]; clouds={}
    source_ids={s:i+1 for i,s in enumerate(sorted(ha.index))}
    for source, group in data.groupby('source'):
        t=group.set_index('feature'); detected=t.loc[t.detected & t.covered_fraction.ge(.8)]
        paschen=sorted([f for f in detected.index if f.startswith('Pa')], key=lambda f:t.loc[f,'rest_wave_um'], reverse=True)
        if not {'Halpha','Hbeta'} <= set(detected.index):
            excluded.append(dict(source=source,reason='Halpha or Hbeta not detected; no two-sided Balmer luminosity')); continue
        if not paschen:
            excluded.append(dict(source=source,reason='No detected Paschen line')); continue
        ratio=t.intrinsic_relative_Halpha.to_dict()
        k={f:float(law(w*u.um)) for f,w in t.rest_wave_um.items()}
        z=manifest[source]['fitted_redshift']; factor=4*np.pi*Planck18.luminosity_distance(z).to_value(u.cm)**2
        flux=t.flux_cgs.to_dict(); np.testing.assert_allclose(flux['Halpha'], ha.loc[source,'Halpha_best'], rtol=1e-12, atol=0)
        cache=np.load(root/source/'endpoint_parameters.npz'); names=cache['parameter_names'].tolist()
        endpoint={}
        for label in ['Halpha_low','Halpha_high']:
            p=cache[label+'_parameters']
            endpoint[label]={f:p[names.index('Halpha_NII_total' if f=='Halpha' else f)]*1e-17 for f in t.index}
            endpoint[label]['Halpha']*=1-p[names.index('NII_fraction')]
            np.testing.assert_allclose(endpoint[label]['Halpha'],ha.loc[source,label],rtol=1e-12,atol=0)
        for method,blue in [('Paschen-only',paschen[1] if len(paschen)>1 else None),('Paschen/Halpha','Halpha')]:
            if blue is None: continue
            anchor=paschen[0]
            avb,lb=infer(flux,ratio,k,'Halpha','Hbeta',factor)
            avp,lp=infer(flux,ratio,k,anchor,blue,factor)
            b_av,b_l=infer(draws[source],ratio,k,'Halpha','Hbeta',factor)
            p_av,p_l=infer(draws[source],ratio,k,anchor,blue,factor)
            arrays=dict(Av_balmer=b_av,Av_paschen=p_av,logL_balmer=b_l,logL_paschen=p_l,
                        delta_logL=p_l-b_l,delta_Av=p_av-b_av)
            valid=np.logical_and.reduce([np.isfinite(v) for v in arrays.values()])
            if valid.sum()<.9*len(valid): raise ValueError(f'Too many invalid draws: {source}, {method}')
            row=dict(source=source,plot_id=source_ids[source],method=method,paschen_anchor=anchor,
                     dust_pair=f'{anchor}/{blue}',redshift=z,Av_balmer=float(avb),Av_paschen=float(avp),
                     logL_balmer=float(lb),logL_paschen=float(lp),delta_logL=float(lp-lb),delta_Av=float(avp-avb),
                     n_bootstrap=len(valid),n_valid=int(valid.sum()),quality_notes=';'.join(manifest[source].get('quality_notes',[])))
            for name, values in arrays.items():
                lo,hi=np.quantile(np.asarray(values)[valid],[.16,.84])
                row[name+'_q16']=lo; row[name+'_q84']=hi
            row['logL_correlation']=np.corrcoef(np.asarray(b_l)[valid],np.asarray(p_l)[valid])[0,1]
            clouds[(source,method)]=np.column_stack([np.asarray(b_l)[valid],np.asarray(p_l)[valid]])
            for label, f in endpoint.items():
                ab,bl=infer(f,ratio,k,'Halpha','Hbeta',factor)
                ap,pl=infer(f,ratio,k,anchor,blue,factor)
                for name,value in dict(Av_balmer=ab,Av_paschen=ap,logL_balmer=bl,logL_paschen=pl,delta_logL=pl-bl,delta_Av=ap-ab).items():row[label+'_'+name]=float(value)
            rows.append(row)
    result=pd.DataFrame(rows); result.to_csv(out/'luminosity_comparison.csv',index=False)
    pd.DataFrame(excluded).to_csv(out/'excluded_sources.csv',index=False)
    pd.DataFrame([dict(plot_id=source_ids[s],source=s,redshift=manifest[s]['fitted_redshift']) for s in sorted(ha.index)]).to_csv(out/'source_key.csv',index=False)
    pd.to_pickle(clouds,out/'joint_luminosity_bootstraps.pkl')
    plt.rcParams.update({'font.size':11,'axes.labelsize':12,'axes.titlesize':12})
    methods=['Paschen-only','Paschen/Halpha']; colors=plt.get_cmap('tab20')
    legend=[Line2D([],[],marker='o',color='.35',ls='',markersize=9,label='Hα_best; bars: bootstrap 16–84%'),
            Line2D([],[],marker='v',color='.35',ls='',markersize=5,label='Hα_low refit'),
            Line2D([],[],marker='^',color='.35',ls='',markersize=5,label='Hα_high refit')]
    def points(ax,sub,x,y):
        for r in sub.to_dict('records'):
            c=colors((r['plot_id']-1)%20)
            ax.plot([r['Halpha_low_'+x],r[x],r['Halpha_high_'+x]], [r['Halpha_low_'+y],r[y],r['Halpha_high_'+y]],c=c,lw=.8,alpha=.65,zorder=1)
            ax.hlines(r[y],r[x+'_q16'],r[x+'_q84'],color=c,lw=1.2)
            ax.vlines(r[x],r[y+'_q16'],r[y+'_q84'],color=c,lw=1.2)
            ax.scatter(r[x],r[y],s=85,c=[c],edgecolor='black',lw=.6,zorder=4)
            for label,marker in [('Halpha_low','v'),('Halpha_high','^')]:
                ax.scatter(r[label+'_'+x],r[label+'_'+y],s=28,marker=marker,c=[c],edgecolor='black',lw=.4,zorder=5)
            ax.annotate(str(r['plot_id']),(r[x],r[y]),xytext=(5,5),textcoords='offset points',fontsize=8,zorder=6)
        ax.grid(alpha=.18)
    fig,axes=plt.subplots(1,2,figsize=(14,7))
    for ax,method in zip(axes,methods):
        sub=result[result.method.eq(method)]; points(ax,sub,'logL_balmer','logL_paschen')
        lim=ax.get_xlim()+ax.get_ylim(); lo=min(lim);hi=max(lim)
        ax.plot([lo,hi],[lo,hi],'--',c='.4',lw=1);ax.set(xlim=(lo,hi),ylim=(lo,hi))
        ax.set_aspect('equal'); ax.set_title(f'{method} dust correction ({len(sub)} spectra)')
        ax.set_xlabel('log₁₀ L(Hα) from Hα + Hα/Hβ [erg s⁻¹]')
        ax.set_ylabel('log₁₀ L(Hα) from Paschen [erg s⁻¹]')
    fig.legend(handles=legend,loc='lower center',ncol=3,frameon=False)
    fig.suptitle('Intrinsic Hα luminosity: Balmer versus Paschen',fontsize=16)
    fig.tight_layout(rect=(0,.08,1,.95))
    for ext in ['png','pdf']:fig.savefig(out/f'intrinsic_halpha_comparison.{ext}',dpi=190)
    plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(14,12))
    for col,method in enumerate(methods):
        sub=result[result.method.eq(method)]
        ax=axes[0,col];points(ax,sub,'Av_balmer','Av_paschen')
        lo=min(ax.get_xlim()+ax.get_ylim());hi=max(ax.get_xlim()+ax.get_ylim())
        ax.plot([lo,hi],[lo,hi],'--',c='.4',lw=1);ax.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Aᵥ from Hα/Hβ [mag]',ylabel='Aᵥ from Paschen pair [mag]',title=f'{method} ({len(sub)} spectra)')
        ax=axes[1,col];points(ax,sub,'Av_balmer','delta_logL')
        ax.axhline(0,ls='--',c='.4',lw=1);ax.set(xlabel='Aᵥ from Hα/Hβ [mag]',ylabel='log₁₀ [L(Hα) Paschen / L(Hα) Balmer]')
    fig.legend(handles=legend,loc='lower center',ncol=3,frameon=False)
    fig.suptitle('Dust and luminosity consistency',fontsize=16);fig.tight_layout(rect=(0,.05,1,.96))
    for ext in ['png','pdf']:fig.savefig(out/f'dust_consistency.{ext}',dpi=170)
    plt.close(fig)
    stats={}
    for method in methods:
        sub=result[result.method.eq(method)]
        stats[method]=dict(n=len(sub),median_delta_logL=float(sub.delta_logL.median()),
            ratio_of_median_log_offset=float(10**sub.delta_logL.median()),
            intervals_excluding_zero=int(((sub.delta_logL_q16>0)|(sub.delta_logL_q84<0)).sum()),
            dust_pairs=sub.dust_pair.value_counts().to_dict())
    meta=dict(inputs=str(root),law='CCM89',Rv=3.1,caseB_temperature_K=15000,caseB_density_cm3=100,
              cosmology='Planck18',redshift='Original fitted redshift, fixed in bootstrap and endpoint comparison',statistics=stats,
              sha256={f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in ['hydrogen_fluxes.csv','Halpha_fluxes.csv','hydrogen_bootstrap_samples_by_source.pkl']})
    (out/'summary.json').write_text(json.dumps(meta,indent=2)+'\n')
    report='''# Intrinsic Hα: Paschen versus Balmer

Purpose: compare the intrinsic Hα luminosity, hence relative inferred SFR, from two hydrogen-line diagnostics.

![Luminosity comparison](intrinsic_halpha_comparison.png)

![Dust consistency](dust_consistency.png)

Large circles use Halpha_best; bars are original joint-bootstrap 16th–84th percentiles (100 conditional refits), preserving line covariance. Percentile intervals need not bracket the nominal best fit. Small downward/upward triangles are Halpha_low/high fixed-[N II] endpoint refits, connected to the original fit. All hydrogen fluxes from each full endpoint refit are propagated, including Hβ and Paschen fluxes. Pair selection stays fixed to original detections. Endpoint points have no newly estimated uncertainties and are sensitivity estimates, not confidence bounds. Colors repeat; numerical IDs map to source_key.csv.

The left panels infer dust from two Paschen lines alone. Use the longest-wavelength detected Paschen line (Paα when available) as luminosity anchor, and the next-longest detected Paschen line for its dust ratio. The right panels use the same anchor with Paschen/Hα for dust. This second comparison shares Hα between the two diagnostics, and is not independent. At least one second detected line is required for a dust correction; no attenuation is invented for a single Paschen line.

For red/blue lines: Av = 2.5 log10[(F_red/F_blue)/(r_red/r_blue)] / (a_blue − a_red), with a = Aλ/Av from CCM89, Rv=3.1. Intrinsic L(Hα) = 4π DL² (F_anchor/r_anchor) 10^(0.4 a_anchor Av). Balmer uses anchor=Hα, blue=Hβ; r values are the supplied case-B emissivities at T=15000 K, ne=100 cm⁻³. Planck18 luminosity distances use the original fitted redshifts. Negative Av is retained. Redshift, cosmology and case-B uncertainties are not included.

Only original detected lines (S/N≥3 and profile coverage≥0.8) enter two-sided comparisons. Excluded spectra are listed in excluded_sources.csv; weak-line point estimates are not substituted for detections. Existing profile limits have not been transformed to luminosity bounds: a joint flux–dust profile is needed, so the original Av lower limits alone are insufficient. Counts refer to source spectra, not unique galaxies. No stellar absorption, slit-loss or calibration corrections are applied. The four previously flagged Hα profiles remain in the sample; quality_notes are included in the comparison table.

The luminosity ratio equals the SFR ratio if both use the same Hα-to-SFR conversion; no IMF or SFR calibration is assumed. Compare delta_logL against zero using its covariance-preserving bootstrap interval, rather than combining the displayed x/y bars as independent errors. These conditional bootstrap intervals do not include attenuation-law or model uncertainty; selection effects and repeated spectra preclude interpreting their counts as a population significance test.

'''
    for method,s in stats.items():
        report+=f"{method}: {s['n']} spectra; median log₁₀ luminosity ratio = {s['median_delta_logL']:.3f} dex (factor {s['ratio_of_median_log_offset']:.2f}); {s['intervals_excluding_zero']} conditional 16–84% difference intervals exclude zero. Dust pairs: {s['dust_pairs']}.\n\n"
    report+='Useful next checks: compare results against Hβ equivalent width to test stellar absorption; examine residuals versus redshift and Hα fit-quality flags; fit all detected hydrogen lines jointly in flux space and inspect line-by-line residuals under the same CCM/case-B model.\n'
    (out/'REPORT.md').write_text(report)
    print(json.dumps(stats,indent=2));print(out)

if __name__=='__main__': main()
