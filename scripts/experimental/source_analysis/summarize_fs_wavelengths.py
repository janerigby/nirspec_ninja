#!/usr/bin/env python3
"""Summarize independent centroids with redshift nuisance removal and REML scatter."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from pathlib import Path
import sys,json,hashlib,html
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import cdist
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from assess_fs_wavelengths import ROOT,OUT


def scatter_fit(table):
    """REML excess scatter in native bins, marginalizing each source redshift."""
    arrays=[]
    for source,t in table.groupby('source'):
        arrays.append((source,t.index.to_numpy(),t.reference_rest_um.to_numpy(),t.center_um.to_numpy(),t.center_sd_effective_um.to_numpy(),t.native_bin_um.to_numpy()))
    def objective(tau,details=False):
        score=0.;rows=[]
        for source,idx,rest,wave,se,bins in arrays:
            variance=se**2+(tau*bins)**2;weight=1/variance
            redshift_plus_one=np.sum(rest*wave*weight)/np.sum(rest**2*weight)
            res=wave-rest*redshift_plus_one
            score+=.5*(np.sum(np.log(variance)+res**2/variance)+np.log(np.sum(rest**2*weight)))
            if details:
                for i,ri,bi in zip(idx,res,bins):rows.append(dict(index=i,z_relative=redshift_plus_one-1,residual_um=ri,residual_bins=ri/bi))
        return rows if details else score
    opt=minimize_scalar(objective,bounds=(0,5),method='bounded',options={'xatol':1e-6})
    tau=opt.x if objective(opt.x)<objective(0) else 0.
    details=pd.DataFrame(objective(tau,True)).set_index('index')
    return tau,details


def main():
    singles=pd.read_csv(OUT/'independent_centroids.csv');complexes=pd.read_csv(OUT/'complex_centroids.csv')
    allc=pd.concat([singles,complexes],ignore_index=True);allc.to_csv(OUT/'all_centroid_measurements.csv',index=False)
    clean=allc.loc[allc.accepted].copy()
    # Prevent counting the same pixels twice when a valid joint complex is available.
    for source in complexes.loc[complexes.accepted & complexes.feature.eq('Hbeta_OIII'),'source']:
        clean=clean.loc[~(clean.source.eq(source)&clean.feature.isin(['Hbeta','OIII_total']))]
    catalog=pd.read_csv(OUT/'screened_catalog.csv');counts=[]
    for row in catalog.to_dict('records'):
        s=row['source'];t=clean.loc[clean.source.eq(s)];old=ROOT/'reports/paschen_selected_pp04'/s/'line_measurements.csv'
        n_prior=0;prior_names=''
        if old.exists():
            d=pd.read_csv(old);q=(d.flux_cgs/d.bootstrap_sd_cgs>5)&d.covered_fraction.ge(.8)
            n_prior=int(q.sum());prior_names=';'.join(d.loc[q,'feature'])
        counts.append(dict(source=s,ra_deg=row['ra_deg'],dec_deg=row['dec_deg'],slit=s.split('_')[2],n_saved_snr5_features=n_prior,saved_features=prior_names,
         n_clean_centroids=len(t),clean_features=';'.join(t.feature),observed_span_um=float(t.center_um.max()-t.center_um.min()) if len(t)>1 else 0,
         old_fit_available=old.exists()))
    ranking=pd.DataFrame(counts).sort_values(['n_clean_centroids','n_saved_snr5_features'],ascending=False)
    ranking['primary_calibrator']=(ranking.n_clean_centroids>=3)&ranking.observed_span_um.ge(.75)
    ranking['extended_calibrator']=(ranking.n_clean_centroids>=2)&ranking.observed_span_um.ge(.5)
    ranking.to_csv(OUT/'ranked_sources.csv',index=False)
    # Sky positions identify repeated astrophysical objects for source-block uncertainty resampling.
    coords=ranking[['ra_deg','dec_deg']].to_numpy();groups=np.arange(len(coords))
    for i in range(len(coords)):
        dist=np.hypot((coords[:,0]-coords[i,0])*np.cos(np.deg2rad(coords[i,1])),coords[:,1]-coords[i,1])*3600
        for j in np.flatnonzero(dist<1):groups[groups==groups[j]]=groups[i]
    ranking['sky_group']=groups;sky=ranking.set_index('source').sky_group
    clean['sky_group']=clean.source.map(sky)
    rng=np.random.default_rng(43127);summaries={};primary=None
    for label,selection in [('primary',ranking.primary_calibrator),('extended',ranking.extended_calibrator)]:
        ids=ranking.loc[selection,'source'];t=clean.loc[clean.source.isin(ids)].copy().reset_index(drop=True)
        tau,details=scatter_fit(t);t=t.join(details);t['centroid_sd_bins']=t.center_sd_effective_um/t.native_bin_um
        t.to_csv(OUT/f'{label}_relative_residuals.csv',index=False)
        boot=[];blocks=t.sky_group.unique()
        for _ in range(400):
            chunks=[]
            for j,b in enumerate(rng.choice(blocks,len(blocks),replace=True)):
                chunk=t.loc[t.sky_group.eq(b)].copy();chunk['source']=chunk.source+'__resample'+str(j);chunks.append(chunk)
            trial=pd.concat(chunks,ignore_index=True);boot.append(scatter_fit(trial)[0])
        ci=np.quantile(boot,[.16,.5,.84,.025,.975])
        summaries[label]=dict(n_spectra=int(t.source.nunique()),n_sky_groups=len(blocks),n_centroids=len(t),relative_dof=len(t)-t.source.nunique(),
            excess_sigma_native_bins=float(tau),block_bootstrap_q16=float(ci[0]),block_bootstrap_median=float(ci[1]),block_bootstrap_q84=float(ci[2]),
            block_bootstrap_q025=float(ci[3]),block_bootstrap_q975=float(ci[4]),median_centroid_error_bins=float(t.centroid_sd_bins.median()),
            observed_residual_rms_bins=float(np.sqrt(np.mean(t.residual_bins**2))),observed_abs_residual_p95_bins=float(np.quantile(abs(t.residual_bins),.95)))
        # Leave-one-line-out predictions expose leverage hidden by the shared-redshift fit.
        loo=[]
        for idx,r in t.iterrows():
            others=t.loc[t.source.eq(r.source)&(t.index!=idx)]
            v=others.center_sd_effective_um**2+(tau*others.native_bin_um)**2
            info=np.sum(others.reference_rest_um**2/v);zp1=np.sum(others.reference_rest_um*others.center_um/v)/info
            prediction=r.reference_rest_um*zp1
            loo.append(dict(source=r.source,feature=r.feature,center_um=r.center_um,residual_bins=(r.center_um-prediction)/r.native_bin_um,
                            prediction_sd_bins=np.sqrt(r.center_sd_effective_um**2+r.reference_rest_um**2/info)/r.native_bin_um))
        pd.DataFrame(loo).to_csv(OUT/f'{label}_leave_one_line_out.csv',index=False)
        if label=='primary':primary=t
    # Independent line-pair separations remove redshift exactly in logarithmic wavelength.
    pairrows=[]
    for s,t in primary.groupby('source'):
        for i in range(len(t)):
            for j in range(i+1,len(t)):
                a,b=t.iloc[i],t.iloc[j]
                pairrows.append(dict(source=s,line1=a.feature,line2=b.feature,wave1_um=a.center_um,wave2_um=b.center_um,
                  delta_velocity_kms=299792.458*np.log((b.center_um/b.reference_rest_um)/(a.center_um/a.reference_rest_um)),
                  measurement_sd_kms=299792.458*np.hypot(a.center_sd_effective_um/a.center_um,b.center_sd_effective_um/b.center_um)))
    pd.DataFrame(pairrows).to_csv(OUT/'primary_pairwise_residuals.csv',index=False)
    # Audit current saved group offsets for all 93 accepted-redshift parent fits, not just Paschen selection.
    offsetrows=[]
    for f in (ROOT/'reports/paschen_selected_pp04').glob('*/fit_parameters.npz'):
        cache=np.load(f);names=cache['parameter_names'].tolist();p=cache['best'];draws=cache['samples']
        for i,n in enumerate(names):
            if n.startswith('shift_'):
                offsetrows.append(dict(source=f.parent.name,parameter=n,best_bins=p[i],bootstrap_sd_bins=np.std(draws[:,i],ddof=1),at_bound=abs(p[i])>.99))
    offsets=pd.DataFrame(offsetrows);offsets.to_csv(OUT/'historical_group_offset_audit.csv',index=False)
    summaries['historical_offsets']=dict(n_spectra=offsets.source.nunique(),n_offsets=len(offsets),n_at_bound=int(offsets.at_bound.sum()),n_spectra_with_any_bound=int(offsets.loc[offsets.at_bound,'source'].nunique()))
    summaries['screen']=dict(n_good_galaxies=len(catalog),n_measured_lines=len(allc),n_clean_centroids=len(clean),n_saved_rich6=int((ranking.n_saved_snr5_features>=6).sum()))
    (OUT/'summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    plt.rcParams.update({'font.size':11})
    fig,axes=plt.subplots(2,1,figsize=(12,9),sharex=True,gridspec_kw={'height_ratios':[2,1]})
    palette=plt.get_cmap('tab10');source_id={s:i+1 for i,s in enumerate(primary.source.unique())};ids=[]
    for s,t in primary.groupby('source'):
        i=source_id[s];color=palette((i-1)%10)
        axes[0].errorbar(t.center_um,t.residual_bins,yerr=t.centroid_sd_bins,fmt='o-',ms=6,lw=.8,c=color,capsize=2,label=f'{i}: {s}')
        for r in t.itertuples():axes[0].annotate(str(i),(r.center_um,r.residual_bins),xytext=(4,4),textcoords='offset points',fontsize=8)
        ids.append(dict(plot_id=i,source=s))
    tau=summaries['primary']['excess_sigma_native_bins']
    axes[0].axhspan(-.25,.25,color='.85',alpha=.5,label='Current group-prior σ = 0.25 bin (reference)')
    axes[0].axhline(0,c='.4',lw=1);axes[0].axhline(tau,c='#a52638',ls='--',label=f'Estimated excess scatter σ = {tau:.2f} bin');axes[0].axhline(-tau,c='#a52638',ls='--')
    axes[0].set_ylabel('Relative centroid residual [native bins]');axes[0].set_title('Independent centroids after fitting one redshift per spectrum')
    axes[0].legend(fontsize=8,loc='upper left',bbox_to_anchor=(1.01,1))
    axes[1].scatter(primary.center_um,primary.centroid_sd_bins,c='.25',s=30);axes[1].set(xlabel='Observed wavelength [µm]',ylabel='Centroid uncertainty\n[native bins]');axes[1].axhline(.25,c='.5',ls=':')
    for ax in axes:ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(OUT/'relative_wavelength_residuals.png',dpi=180,bbox_inches='tight');fig.savefig(OUT/'relative_wavelength_residuals.pdf',bbox_inches='tight');plt.close(fig)
    pd.DataFrame(ids).to_csv(OUT/'plot_source_key.csv',index=False)
    # Visual review of every primary calibrator's accepted line fits.
    sections=['<!doctype html><meta charset="utf-8"><title>FS wavelength calibrators</title><style>body{font:16px system-ui;max-width:1400px;margin:30px auto}img{width:100%}section{margin:40px 0}</style><h1>Independent wavelength measurements</h1><p>Every primary calibrator and its accepted local features. Native-bin data/model and residuals; no old group-shift priors. These are provisional calibration candidates for human inspection.</p>']
    for s,t in primary.groupby('source'):
        n=len(t);fig,axes=plt.subplots(2,n,figsize=(max(9,3*n),5.6),squeeze=False,gridspec_kw={'height_ratios':[3,1]})
        for j,r in enumerate(t.itertuples()):
            v=np.load(OUT/'per_source'/f'{s}__{r.feature}.npz');x=v['edges'].ravel();data=np.repeat(v['flux'],2);model=np.repeat(v['model'],2);err=np.repeat(v['error'],2)
            ax,rx=axes[0,j],axes[1,j];ax.plot(x,data,c='.5',lw=1);ax.fill_between(x,data-err,data+err,color='.8',alpha=.5);ax.plot(x,model,c='#b43740',lw=1.3);ax.plot(x,np.repeat(v['continuum'],2),c='#2868a3',ls=':')
            ax.axvline(r.center_um,c='.3',ls=':',lw=.7);ax.set_title(f'{r.feature}\nS/N={r.snr:.1f}; δ={r.residual_bins:+.2f} bin',fontsize=10)
            rx.plot(x,(data-model)/err,c='.4');rx.axhline(0,c='.5',lw=.7);rx.set_xlabel('Observed λ [µm]',fontsize=9)
            if j==0:ax.set_ylabel('fν [µJy]');rx.set_ylabel('Δf/σ')
            ax.tick_params(labelsize=8);rx.tick_params(labelsize=8)
        fig.suptitle(f'{source_id[s]}: {s}');fig.tight_layout();name=f'{s}_calibration_lines.png';fig.savefig(OUT/name,dpi=150);plt.close(fig)
        sections.append(f'<section><h2>{source_id[s]}: {s}</h2><img src="{name}"></section>')
    (OUT/'REVIEW.html').write_text('\n'.join(sections))
    primary_sources=ranking.loc[ranking.primary_calibrator].copy();primary_sources.to_csv(OUT/'primary_calibrator_sources.csv',index=False)
    # Save provenance for exact measurements, selections and scripts.
    provenance=dict(catalog_sha256=hashlib.sha256((ROOT/'reports/good_sources.csv').read_bytes()).hexdigest(),
                    scripts={name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() for name in ['assess_fs_wavelengths.py','measure_fs_wavelength_complexes.py','summarize_fs_wavelengths.py']},
                    input_sha256={r.source:hashlib.sha256((ROOT/str(catalog.set_index('source').loc[r.source,'spectrum_1d'])).read_bytes()).hexdigest() for r in primary_sources.itertuples()})
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(summaries,indent=2));print(primary_sources[['source','n_saved_snr5_features','n_clean_centroids','observed_span_um']].to_string(index=False))

if __name__=='__main__':main()
