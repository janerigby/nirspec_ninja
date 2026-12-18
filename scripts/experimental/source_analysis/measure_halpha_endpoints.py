#!/usr/bin/env python3
"""Export deblended Halpha and exact fixed-[NII]/Halpha endpoint refits."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[key]='1'
import sys,json,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from extend_hydrogen_limits import restore_model


def fixed_fit(model,start,index,value):
    """Remove the fixed coordinate from optimization (no narrow-bound proxy)."""
    free=np.arange(len(start))!=index
    def expand(q):
        p=np.empty(len(start));p[free]=q;p[index]=value;return p
    seed=np.clip(start[free],model.lo[free]+1e-9,model.hi[free]-1e-9)
    result=least_squares(lambda q:model.residual(expand(q),model.f),seed,
        jac=lambda q:model.jacobian(expand(q),model.f)[:,free],
        bounds=(model.lo[free],model.hi[free]),loss=model.loss_function(),
        f_scale=model.config.robust_scale,x_scale='jac',max_nfev=2400,
        ftol=1e-8,xtol=1e-8,gtol=1e-8)
    result.full=expand(result.x);return result


def worker(job):
    root,record=job;root=Path(root);source=record['source'];folder=root/source
    saved=json.loads((folder/'fit_summary.json').read_text());cache=np.load(folder/'fit_parameters.npz')
    model,_=restore_model(root,source,record,saved,cache)
    names=model.parameter_names;bi=names.index('Halpha_NII_total');fi=names.index('NII_fraction')
    p=cache['best'];draw=cache['samples'][:,bi]*(1-cache['samples'][:,fi])*1e-17
    row=dict(source=source,Halpha_best=p[bi]*(1-p[fi])*1e-17,
        Halpha_bootstrap_sd=draw.std(ddof=1),Halpha_bootstrap_q16=np.quantile(draw,.16),
        Halpha_bootstrap_q84=np.quantile(draw,.84),Halpha_bootstrap_q95=np.quantile(draw,.95),
        log10_NII6583_Halpha_best=record['nii_log10_bright_ratio'],
        Halpha_NII_blend_best=p[bi]*1e-17,LSF_scale_best=p[names.index('LSF_scale')])
    arrays=dict(parameter_names=np.array(names),original_best=p,original_Halpha_samples_cgs=draw)
    diagnostics={}
    for label,logratio,value in [('Halpha_low',-.3,model.hi[fi]),('Halpha_high',-2.6,model.lo[fi])]:
        starts=[p.copy()]
        # Also start with unchanged Halpha, allowing the total blend to adjust.
        alternative=p.copy();alternative[bi]*=(1-p[fi])/(1-value);starts.append(alternative)
        seedpath=root/'hydrogen_profile_limits'/source/'profile_baseline_parameters.npz'
        if seedpath.exists():starts.append(np.load(seedpath)['best'])
        fits=[fixed_fit(model,s,fi,value) for s in starts]
        valid=[f for f in fits if f.success and np.isfinite(f.cost)]
        if not valid:raise RuntimeError(source+': endpoint fit failed '+label)
        fit=min(valid,key=lambda f:f.cost);q=fit.full
        assert q[fi]==value
        row[label]=q[bi]*(1-value)*1e-17
        row[label+'_log10_NII6583_Halpha']=logratio
        row[label+'_blend_flux']=q[bi]*1e-17
        row[label+'_LSF_scale']=q[names.index('LSF_scale')]
        arrays[label+'_parameters']=q
        diagnostics[label]=dict(fixed_log10_bright_ratio=logratio,fixed_total_NII_fraction=float(value),
            robust_cost=float(fit.cost),success=bool(fit.success),message=str(fit.message),
            nfev=int(fit.nfev),multistart_costs=[float(f.cost) for f in fits],
            multistart_success=[bool(f.success) for f in fits])
    row['endpoint_order_reversed']=bool(row['Halpha_low']>row['Halpha_high'])
    row['best_outside_endpoint_estimates']=bool(not row['Halpha_low']<=row['Halpha_best']<=row['Halpha_high'])
    out=root/'halpha_endpoint_refits'/source;out.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(out/'endpoint_parameters.npz',**arrays)
    (out/'diagnostics.json').write_text(json.dumps(diagnostics,indent=2)+'\n')
    return row


def main():
    root=Path(sys.argv[1]).resolve();out=root/'halpha_endpoint_refits';out.mkdir(exist_ok=True)
    manifest=json.loads((root/'manifest.json').read_text());rows=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for f in as_completed([pool.submit(worker,(str(root),r)) for r in manifest['sources']]):
            row=f.result();rows.append(row);print(f"[{len(rows)}/32] {row['source']}",flush=True)
    table=pd.DataFrame(rows).sort_values('source');table.to_csv(out/'Halpha_fluxes.csv',index=False)
    hydrogen=pd.read_csv(root/'reddy_figure20/attenuation_snr3/hydrogen_lines.csv')
    hydrogen['feature']=hydrogen.feature.replace({'Halpha_NII_total':'Halpha'})
    lookup=table.set_index('source')
    for column in ['bootstrap_q16_cgs','bootstrap_q84_cgs','Halpha_low','Halpha_high']:hydrogen[column]=np.nan
    samples={}
    for source,group in hydrogen.groupby('source'):
        cache=np.load(root/source/'fit_parameters.npz');names=cache['parameter_names'].tolist();d={}
        for idx,r in group.iterrows():
            feature='Halpha_NII_total' if r.feature=='Halpha' else r.feature
            draw=cache['samples'][:,names.index(feature)].copy()*1e-17
            if r.feature=='Halpha':
                draw*=1-cache['samples'][:,names.index('NII_fraction')]
                hydrogen.loc[idx,['Halpha_low','Halpha_high']]=lookup.loc[source,['Halpha_low','Halpha_high']].to_numpy()
                np.testing.assert_allclose(r.flux_cgs,lookup.loc[source,'Halpha_best'],rtol=1e-12,atol=0)
                np.testing.assert_allclose(r.uncertainty_cgs,lookup.loc[source,'Halpha_bootstrap_sd'],rtol=1e-12,atol=0)
            hydrogen.loc[idx,['bootstrap_q16_cgs','bootstrap_q84_cgs']]=np.quantile(draw,[.16,.84])
            d[r.feature]=draw
        samples[source]=pd.DataFrame(d)
    hydrogen.to_csv(out/'hydrogen_fluxes.csv',index=False)
    pd.to_pickle({s:g.reset_index(drop=True) for s,g in hydrogen.groupby('source')},out/'hydrogen_fluxes_by_source.pkl')
    pd.to_pickle(samples,out/'hydrogen_bootstrap_samples_by_source.pkl')
    profile=pd.read_csv(root/'hydrogen_profile_limits/line_limits_and_attenuation.csv')
    profile['blue_line']=profile.blue_line.replace({'Halpha_NII_total':'Halpha'})
    profile.to_csv(out/'existing_hydrogen_profile_limits.csv',index=False)
    provenance=dict(sample_count=len(table),source_manifest=str(root/'manifest.json'),
        source_manifest_sha256=hashlib.sha256((root/'manifest.json').read_bytes()).hexdigest(),
        endpoint_log10_bright_ratios=dict(Halpha_low=-.3,Halpha_high=-2.6),
        method='Exact fixed NII_fraction, refit all other parameters with three starts where available; same robust objective and priors; no new bootstrap for endpoints',
        flux_unit='erg s^-1 cm^-2',endpoint_order_reversed=int(table.endpoint_order_reversed.sum()),
        best_outside_endpoint_estimates=int(table.best_outside_endpoint_estimates.sum()))
    (out/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(provenance,indent=2),flush=True)

if __name__=='__main__':main()
