#!/usr/bin/env python3
"""Compare Av from measured HI line pairs without fitting an attenuation shape.

Assumes Case B at 15000 K, 100 cm^-3 and CCM89 Rv=3.1. Retains negative Av
and propagates the saved joint bootstrap, including model-deblended Halpha.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter
import astropy.units as u
from dust_extinction.parameter_averages import CCM89


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('line_results',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    root,out=args.line_results.resolve(),args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    inputs=root/'reddy_figure20/attenuation_snr3/hydrogen_lines.csv'
    data=pd.read_csv(inputs)
    data['feature']=data.feature.replace({'Halpha_NII_total':'Halpha'})
    law=CCM89(Rv=3.1)
    measurements=[];bootstrap_pairs={};source_list=[];pair_constants={}
    for source,table in data.loc[data.detected].groupby('source'):
        table=table.set_index('feature')
        if not {'Halpha','Hbeta'}<=set(table.index):continue
        paschen=sorted([n for n in table.index if n.startswith('Pa')],
                       key=lambda n:table.loc[n,'rest_wave_um'],reverse=True)
        cache=np.load(root/source/'fit_parameters.npz')
        names=cache['parameter_names'].tolist();draws=cache['samples']
        def samples(name):
            feature='Halpha_NII_total' if name=='Halpha' else name
            flux=draws[:,names.index(feature)].copy()
            if name=='Halpha':flux*=1-draws[:,names.index('NII_fraction')]
            return flux
        pairs=[('Halpha','Hbeta')]+[(p,'Halpha') for p in paschen]+list(itertools.combinations(paschen,2))
        source_list.append(dict(source=source,n_paschen=len(paschen),paschen_lines=';'.join(paschen)))
        for red,blue in pairs:
            r,b=table.loc[red],table.loc[blue]
            delta=float(law(b.rest_wave_um*u.um)-law(r.rest_wave_um*u.um))
            intrinsic=r.intrinsic_relative_Halpha/b.intrinsic_relative_Halpha
            av=float(2.5*np.log10((r.flux_cgs/b.flux_cgs)/intrinsic)/delta)
            with np.errstate(divide='ignore',invalid='ignore'):
                bootstrap=2.5*np.log10((samples(red)/samples(blue))/intrinsic)/delta
            finite=np.isfinite(bootstrap)
            if finite.sum()<.9*len(bootstrap):raise ValueError(f'Too many invalid bootstrap ratios for {source}')
            q16,median,q84=np.quantile(bootstrap[finite],[.16,.5,.84])
            pair=f'{red}/{blue}'
            pair_constants[pair]=(float(intrinsic),delta)
            record=dict(source=source,pair=pair,red_line=red,blue_line=blue,
                observed_ratio=float(r.flux_cgs/b.flux_cgs),caseB_ratio=float(intrinsic),
                Av_mag=av,bootstrap_sd_mag=float(bootstrap[finite].std(ddof=1)),
                bootstrap_q16_mag=float(q16),bootstrap_median_mag=float(median),bootstrap_q84_mag=float(q84),
                red_line_snr=r.snr,blue_line_snr=b.snr,bootstrap_valid=int(finite.sum()))
            measurements.append(record);bootstrap_pairs[(source,pair)]=bootstrap
    table=pd.DataFrame(measurements)
    table.to_csv(out/'pair_attenuations.csv',index=False)
    tables={source:group.reset_index(drop=True) for source,group in table.groupby('source')}
    pd.to_pickle(tables,out/'pair_attenuations_by_source.pkl')
    sources=pd.DataFrame(source_list)
    comparisons=[]
    for source,group in table.groupby('source'):
        base=group.loc[group.pair.eq('Halpha/Hbeta')].iloc[0]
        for row in group.loc[~group.pair.eq('Halpha/Hbeta')].itertuples():
            x,y=bootstrap_pairs[(source,'Halpha/Hbeta')],bootstrap_pairs[(source,row.pair)]
            finite=np.isfinite(x)&np.isfinite(y)
            comparisons.append(dict(source=source,comparison_pair=row.pair,
                Av_balmer_mag=base.Av_mag,Av_comparison_mag=row.Av_mag,
                balmer_q16_mag=base.bootstrap_q16_mag,balmer_q84_mag=base.bootstrap_q84_mag,
                comparison_q16_mag=row.bootstrap_q16_mag,comparison_q84_mag=row.bootstrap_q84_mag,
                bootstrap_correlation=float(np.corrcoef(x[finite],y[finite])[0,1]),
                delta_Av_mag=row.Av_mag-base.Av_mag,
                delta_bootstrap_q16_mag=float(np.quantile((y-x)[finite],.16)),
                delta_bootstrap_q84_mag=float(np.quantile((y-x)[finite],.84))))
    comparison=pd.DataFrame(comparisons)
    comparison.to_csv(out/'comparisons.csv',index=False)
    compared=sorted(set(comparison.source));index={s:i+1 for i,s in enumerate(compared)}
    sources['plot_id']=sources.source.map(index).astype('Int64')
    sources.to_csv(out/'sources.csv',index=False)
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    __import__('matplotlib').rcParams.update({'font.size':14,'axes.labelsize':16,'axes.titlesize':16,'xtick.labelsize':14,'ytick.labelsize':14})
    palette=__import__('matplotlib').colormaps['tab20']
    def make_figure(specifications,filename,title):
        fig=Figure(figsize=(8,19));FigureCanvasAgg(fig)
        axes=fig.subplots(len(specifications),1,squeeze=False).flat
        for ax,(pairs,label) in zip(axes,specifications):
            selected=comparison.loc[comparison.comparison_pair.isin(pairs)]
            extrema=[]
            for row in selected.itertuples():
                color=palette((index[row.source]-1)%20)
                x,y=bootstrap_pairs[(row.source,'Halpha/Hbeta')],bootstrap_pairs[(row.source,row.comparison_pair)]
                ax.scatter(x,y,s=3,color=color,alpha=.13,rasterized=True)
                # Quantile ranges need not bracket the nominal estimator for biased/bootstrap fits.
                ax.hlines(row.Av_comparison_mag,row.balmer_q16_mag,row.balmer_q84_mag,color=color,lw=1)
                ax.vlines(row.Av_balmer_mag,row.comparison_q16_mag,row.comparison_q84_mag,color=color,lw=1)
                ax.scatter([row.Av_balmer_mag],[row.Av_comparison_mag],s=32,color=color,edgecolor='.25',linewidth=.4)
                ax.annotate(str(index[row.source]),(row.Av_balmer_mag,row.Av_comparison_mag),
                            xytext=(4,4),textcoords='offset points',fontsize=11)
                extrema.extend([row.Av_balmer_mag,row.Av_comparison_mag,row.balmer_q16_mag,
                                row.balmer_q84_mag,row.comparison_q16_mag,row.comparison_q84_mag])
            low=np.floor(min(extrema+[0])-1);high=np.ceil(max(extrema+[1])+1)
            ax.plot([low,high],[low,high],color='.4',ls='--',lw=.8)
            ax.axhline(0,color='.7',lw=.6);ax.axvline(0,color='.7',lw=.6)
            ax.set(xlim=(low,high),ylim=(low,high),xlabel='Aᵥ from Hα/Hβ (mag)',
                   ylabel=f'Aᵥ from {label} (mag)',title=f'{label}: {selected.source.nunique()} spectra')
            ax.set_aspect('equal',adjustable='box')
        fig.suptitle(title.replace('attenuation comparison','attenuation\ncomparison'),fontsize=18)
        fig.tight_layout(rect=(0,0,1,.96),h_pad=3)
        fig.savefig(out/filename,dpi=170,bbox_inches='tight')
        fig.savefig(out/filename.replace('.png','.svg'),bbox_inches='tight')
    make_figure([(['Paalpha/Pabeta'],'Paα/Paβ'),(['Paalpha/Halpha'],'Paα/Hα'),
                 (['Pabeta/Halpha'],'Paβ/Hα')],'Av_pair_comparison.png','Direct hydrogen-line attenuation comparison')
    other_pure=[p for p in comparison.comparison_pair.unique() if '/Halpha' not in p and p!='Paalpha/Pabeta']
    make_figure([(other_pure,'other Paschen pairs'),(['Pagamma/Halpha'],'Paγ/Hα'),
                 (['Padelta/Halpha'],'Paδ/Hα')],'Av_additional_pairs.png','Additional hydrogen-line attenuation comparisons')
    # Show the actual measured flux ratios as well as their model-dependent Av.
    ratio_fig=Figure(figsize=(8,19));FigureCanvasAgg(ratio_fig)
    ratio_axes=ratio_fig.subplots(3,1)
    for ax,pair,label in zip(ratio_axes,['Paalpha/Pabeta','Paalpha/Halpha','Pabeta/Halpha'],['Paα/Paβ','Paα/Hα','Paβ/Hα']):
        selected=comparison.loc[comparison.comparison_pair.eq(pair)]
        if pair not in pair_constants or 'Halpha/Hbeta' not in pair_constants:
            ax.text(.5,.5,'No usable line pairs',ha='center',transform=ax.transAxes);continue
        x0,dx=pair_constants['Halpha/Hbeta'];y0,dy=pair_constants[pair]
        def raw(av,zero,delta):return zero*np.power(10.,np.clip(.4*np.asarray(av)*delta,-300,300))
        av_grid=np.linspace(0,5,100);track_x=raw(av_grid,x0,dx);track_y=raw(av_grid,y0,dy)
        xs=list(track_x);ys=list(track_y)
        ax.plot(track_x,track_y,color='#b43a3a',lw=1.2,label='CCM89: Aᵥ=0–5')
        ax.scatter([x0],[y0],marker='*',s=80,color='black',label='Case B (Aᵥ=0)',zorder=4)
        for row in selected.itertuples():
            color=palette((index[row.source]-1)%20)
            xb=raw(bootstrap_pairs[(row.source,'Halpha/Hbeta')],x0,dx)
            yb=raw(bootstrap_pairs[(row.source,pair)],y0,dy)
            good=np.isfinite(xb)&np.isfinite(yb)&(xb>0)&(yb>0)
            ax.scatter(xb[good],yb[good],s=3,color=color,alpha=.13,rasterized=True)
            x=raw(row.Av_balmer_mag,x0,dx);y=raw(row.Av_comparison_mag,y0,dy)
            xlo,xhi=raw([row.balmer_q16_mag,row.balmer_q84_mag],x0,dx)
            ylo,yhi=raw([row.comparison_q16_mag,row.comparison_q84_mag],y0,dy)
            ax.hlines(y,xlo,xhi,color=color,lw=1);ax.vlines(x,ylo,yhi,color=color,lw=1)
            ax.scatter([x],[y],s=30,color=color,edgecolor='.25',linewidth=.4,zorder=3)
            ax.annotate(str(index[row.source]),(x,y),xytext=(4,4),textcoords='offset points',fontsize=11)
            xs.extend([x,xlo,xhi]);ys.extend([y,ylo,yhi])
        ax.set(xscale='log',yscale='log',xlabel='Measured Hα/Hβ flux ratio',ylabel=f'Measured {label} flux ratio',
            title=f'{label}: {selected.source.nunique()} spectra')
        ax.set_xlim(10**(np.log10(min(xs))-.12),10**(np.log10(max(xs))+.12))
        ax.set_ylim(10**(np.log10(min(ys))-.12),10**(np.log10(max(ys))+.12))
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_locator(LogLocator(base=10,subs=(1,2,5)))
            axis.set_major_formatter(FuncFormatter(lambda value,pos:f'{value:g}'))
            axis.set_minor_formatter(NullFormatter())
    ratio_axes[0].legend(fontsize=12)
    ratio_fig.suptitle('Measured hydrogen flux ratios',fontsize=18)
    ratio_fig.tight_layout(rect=(0,0,1,.96),h_pad=3)
    ratio_fig.savefig(out/'measured_line_ratios.png',dpi=170,bbox_inches='tight')
    ratio_fig.savefig(out/'measured_line_ratios.svg',bbox_inches='tight')
    both=table.loc[table.pair.eq('Paalpha/Pabeta')]
    summary=dict(input_sources=len(json.loads((root/'manifest.json').read_text())['sources']),balmer_pair_sources=len(sources),
        balmer_and_any_paschen=int(sources.n_paschen.ge(1).sum()),
        balmer_and_two_paschen=int(sources.n_paschen.ge(2).sum()),
        balmer_and_Paalpha_Pabeta=len(both),Rv=3.1,law='CCM89',
        intrinsic_ratios=str(root/'reddy_figure20/attenuation_snr3/caseB_emissivities.json'),
        detection_min_snr=3,stellar_absorption_correction=False,negative_Av='Retained as diagnostics',
        intervals='Conditional bootstrap estimator percentiles, not posterior credible intervals; may not bracket the nominal estimate.',
        shared_errors='Ratios sharing Halpha have correlated errors; bootstrap clouds and comparisons.csv retain that correlation.')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    report=['# Direct Balmer–Paschen attenuation comparison','',
        f'{len(sources)} source spectra have Halpha and Hbeta at S/N>=3; {summary["balmer_and_any_paschen"]} also have at least one Paschen line; '
        f'{summary["balmer_and_two_paschen"]} have at least two Paschen lines; {len(both)} have Paalpha and Pabeta.','',
        '![Measured flux ratios](measured_line_ratios.png)','',
        '![Primary comparisons](Av_pair_comparison.png)','',
        '![Additional comparisons](Av_additional_pairs.png)','',
        'These are diagnostic attenuation estimates for a fixed Cardelli, Clayton & Mathis (1989) law, Rv=3.1, as used in Reddy Figure 6. '
        'No attenuation-curve fitting, division by an inferred E(B-V), 2.8-micron extrapolation, or covering-fraction model is needed. '
        'Case B intrinsic ratios use PyNeb at 15000 K, 100 cm^-3. Halpha is model-deblended using the fitted NII fraction, with its covariance propagated. '
        'Stellar absorption, slit-loss and calibration corrections are not added.','',
        'Negative Av is retained: it denotes a ratio on the wrong side of Case B for nonnegative dust attenuation under the assumed law. '
        'It should not be interpreted as physical negative dust. Bootstrap ranges are conditional estimator percentiles and can fail to bracket the nominal fitted-flux ratio. '
        'The clouds preserve covariance, including the shared Halpha error in the mixed-line comparisons. Axes cover nominal estimates and central bootstrap ranges; extreme draws may lie outside the displayed range. '
        'Repeated spectra are not necessarily distinct galaxies. Formal line S/N does not establish a reliable attenuation estimate.','',
        'For a red/blue pair: Av = 2.5 log10[(F_red/F_blue)/(I_red/I_blue)] / [a(blue)-a(red)], where a(lambda)=A(lambda)/Av for CCM89.','',
        '[All pair estimates](pair_attenuations.csv) · [Joint comparisons](comparisons.csv) · [Source-keyed DataFrames](pair_attenuations_by_source.pkl)','',
        '| Plot ID | Source | Paschen lines |','|---:|---|---|']
    for row in sources[sources.n_paschen.gt(0)].itertuples():
        report.append(f'| {row.plot_id} | {row.source} | {row.paschen_lines} |')
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
