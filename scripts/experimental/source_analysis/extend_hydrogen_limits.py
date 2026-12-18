#!/usr/bin/env python3
"""Include weak/undetected blue lines in Paschen-anchored attenuation diagnostics.

Below S/N=3, report a spectral-profile flux upper limit and a joint-profile
Av lower limit at delta robust deviance=9. These are conditional approximate
3-sigma-equivalent limits, not calibrated coverage or bootstrap quantiles.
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
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
import astropy.units as u
from dust_extinction.parameter_averages import CCM89
from nirspec_ninja.line_fitting import Spectrum,LineFitter,covered_lines,load_lines,prism_config
from nirspec_ninja.line_fitting.censoring import ProfileCalculator
from nirspec_ninja.line_fitting.nii import restore_shapes
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse

BLUE_LINES=['Halpha_NII_total','Hbeta','Hgamma','Hdelta','Hepsilon']


def restore_model(root,source,selection,saved,cache):
    metadata=saved['metadata'];input_path=Path(metadata['input_metadata']['input_path'])
    expected=metadata['input_sha256'][str(input_path)]
    if hashlib.sha256(input_path.read_bytes()).hexdigest()!=expected:
        raise ValueError('Input spectrum hash changed')
    spectrum=Spectrum.from_csv(input_path,wavelength_range=(.65,5.3),
        exclusions=[v[:2] for v in metadata.get('exclusions_um',[])])
    z=selection['catalog_redshift']
    lines,excluded=covered_lines(load_lines(),spectrum.wavelength_um[spectrum.usable],z)
    config=prism_config(z,knots=np.asarray(metadata['continuum_knots_um']),lines=lines)
    config=restore_shapes(config,metadata)
    config.continuum_bounds_ujy=tuple(metadata['continuum_bounds_ujy'])
    model=LineFitter(spectrum.wavelength_um,spectrum.edges_um,spectrum.flux_ujy,spectrum.error_ujy,
        spectrum.usable,lines=lines,response=NIRSpecPrismResponse(metadata['slit']),config=config)
    if model.parameter_names!=cache['parameter_names'].tolist():raise ValueError('Parameter ordering changed')
    old_model=pd.read_csv(root/source/'model.csv')
    np.testing.assert_allclose(model.predict(cache['best']),old_model.model_ujy,rtol=1e-7,atol=1e-10)
    np.testing.assert_array_equal(model.good,old_model.used.to_numpy())
    return model,expected


def refine_checked_profile(job):
    """Retry a single numerically ambiguous boundary with nuisance warm starts."""
    from scipy.optimize import OptimizeResult
    root,out,source,feature,kind=job
    root,out=Path(root),Path(out);folder=out/source
    record=json.loads((folder/'profiles.json').read_text())
    selection=next(r for r in json.loads((root/'manifest.json').read_text())['sources'] if r['source']==source)
    saved=json.loads((root/source/'fit_summary.json').read_text());cache=np.load(root/source/'fit_parameters.npz')
    model,_=restore_model(root,source,selection,saved,cache)
    best=np.load(folder/'profile_baseline_parameters.npz')['best']
    calculator=ProfileCalculator(model,OptimizeResult(x=best,cost=record['baseline_cost']),multistart=True)
    row=next(r for r in record['rows'] if r['blue_line']==feature)
    bi=model.parameter_names.index(feature)
    fi=model.parameter_names.index('NII_fraction') if feature=='Halpha_NII_total' else None
    if kind=='flux_upper':
        result=calculator.flux_upper(bi,row['blue_bootstrap_sd_cgs']/1e-17,fraction_index=fi)
    else:
        data=pd.read_csv(root/'reddy_figure20/attenuation_snr3/hydrogen_lines.csv')
        data=data.loc[data.source.eq(source)].set_index('feature')
        anchor=data.loc[record['anchor']];blue=data.loc[feature];law=CCM89(Rv=3.1)
        delta=float(law(blue.rest_wave_um*u.um)-law(anchor.rest_wave_um*u.um))
        ri=model.parameter_names.index(record['anchor'])
        result=calculator.av_lower(ri,bi,row['caseB_ratio'],delta,fraction_index=fi)
    result['optimization']='cold plus nearby nuisance warm starts'
    if calculator.lowest_cost<record['baseline_cost']-.05:
        result.update(status='failed',error='Retry found a lower baseline; source requires revalidation')
    traces=json.loads((folder/'profile_traces.json').read_text());traces[feature][kind]=result
    (folder/'profile_traces.json').write_text(json.dumps(traces,indent=2)+'\n')
    row['flux_upper_status']=traces[feature]['flux_upper']['status']
    row['Av_lower_status']=traces[feature]['Av_lower']['status']
    upper=traces[feature]['flux_upper'].get('upper_1e17')
    row['blue_upper_limit_cgs']=upper*1e-17 if upper is not None else None
    row['Av_lower_limit_mag']=traces[feature]['Av_lower'].get('lower_Av')
    row['status']='upper_limit' if row['flux_upper_status']==row['Av_lower_status']=='ok' else 'profile_incomplete'
    if row['status']=='upper_limit':row.pop('error',None)
    else:row['error']=result.get('error','Profile boundary unresolved')
    record['boundary_refinement']=True
    (folder/'profiles.json').write_text(json.dumps(record,indent=2)+'\n')
    print(source,feature,kind,result['status'],flush=True)
    return record


def run_source(job,_attempt=0):
    root,out,source,records,selection,*extra=job
    settings=extra[0] if extra else dict(anchor_snr=3.,strict=False)
    root,out=Path(root),Path(out)
    folder=out/source;folder.mkdir(exist_ok=True)
    saved=json.loads((root/source/'fit_summary.json').read_text())
    cache=np.load(root/source/'fit_parameters.npz')
    rows=pd.DataFrame(records).set_index('feature')
    threshold=(rows.snr.gt(settings['anchor_snr']) if settings['strict'] else rows.snr.ge(settings['anchor_snr']))
    anchors=rows.loc[rows.index.str.startswith('Pa') & rows.detected & threshold]
    base=dict(source=source,status='no_detected_paschen',rows=[])
    if anchors.empty:return base
    anchor=anchors.sort_values('rest_wave_um',ascending=False).iloc[0]
    anchor_name=anchor.name
    base.update(status='pending',anchor=anchor_name,anchor_snr=float(anchor.snr))
    signature=hashlib.sha256((root/source/'fit_parameters.npz').read_bytes()+
        (root/source/'fit_summary.json').read_bytes()+
        json.dumps(settings,sort_keys=True).encode()+
        Path(sys.modules[ProfileCalculator.__module__].__file__).read_bytes()).hexdigest()
    cached=folder/'profiles.json'
    previous=None
    if cached.exists():
        previous=json.loads(cached.read_text())
        if previous.get('signature')==signature and previous.get('complete'):
            return previous
    base['signature']=signature;base['complete']=False
    try:
        metadata=saved['metadata']
        input_path=Path(metadata['input_metadata']['input_path'])
        expected=metadata['input_sha256'][str(input_path)]
        if hashlib.sha256(input_path.read_bytes()).hexdigest()!=expected:
            raise ValueError('Input spectrum hash changed')
        exclusions=metadata.get('exclusions_um',[])
        spectrum=Spectrum.from_csv(input_path,wavelength_range=(.65,5.3),exclusions=[v[:2] for v in exclusions])
        z=selection['catalog_redshift']
        lines,excluded=covered_lines(load_lines(),spectrum.wavelength_um[spectrum.usable],z)
        config=prism_config(z,knots=np.asarray(metadata['continuum_knots_um']),lines=lines)
        config=restore_shapes(config,metadata)
        config.continuum_bounds_ujy=tuple(metadata['continuum_bounds_ujy'])
        model=LineFitter(spectrum.wavelength_um,spectrum.edges_um,spectrum.flux_ujy,spectrum.error_ujy,
            spectrum.usable,lines=lines,response=NIRSpecPrismResponse(metadata['slit']),config=config)
        if model.parameter_names!=cache['parameter_names'].tolist():raise ValueError('Parameter ordering changed')
        old_model=pd.read_csv(root/source/'model.csv')
        np.testing.assert_allclose(model.predict(cache['best']),old_model.model_ujy,rtol=1e-7,atol=1e-10)
        np.testing.assert_array_equal(model.good,old_model.used.to_numpy())
        # Refine the saved optimum before constructing constrained profiles.
        seed_path=folder/'profile_retry_seed.npz'
        seed=np.load(seed_path)['best'] if seed_path.exists() else cache['best']
        optimum=model.fit(start=seed,max_nfev=1600)
        if not optimum.success:raise RuntimeError('Profile baseline did not converge')
        names=model.parameter_names
        ri=names.index(anchor_name)
        # A Paschen line may be strong in the conditional bootstrap yet not
        # required once the spectral nuisance parameters explore other fits.
        # Test red=0 explicitly; otherwise a disconnected profile branch can
        # create a spurious finite Av lower limit.
        for _ in range(4):
            calculator=ProfileCalculator(model,optimum,threshold=9.)
            red_zero=calculator.flux_profile(ri,0.)
            if calculator.lowest_cost>=optimum.cost-.05:break
            optimum=model.fit(start=calculator.lowest_parameters,max_nfev=2000)
            if not optimum.success:raise RuntimeError('Improved profile baseline did not converge')
        else:
            raise RuntimeError('Profile baseline continued to improve; limits are unresolved')
        np.savez_compressed(folder/'profile_baseline_parameters.npz',best=optimum.x,
                            original=cache['best'],parameter_names=cache['parameter_names'])
        base.update(baseline_cost=float(optimum.cost),input_sha256=expected,
            profile_baseline_max_parameter_shift=float(np.max(np.abs(optimum.x-cache['best']))),
            anchor_zero_deviance=float(red_zero),anchor_required_by_profile=bool(red_zero>9.))
        old_traces={}
        if previous and abs(previous.get('baseline_cost',np.inf)-optimum.cost)<.05:
            trace_path=folder/'profile_traces.json'
            if trace_path.exists():
                candidate=json.loads(trace_path.read_text())
                # The geometry/threshold did not change; reuse only profiles
                # that never found a materially better optimum.
                for feature,profiles in candidate.items():
                    def checked(v):
                        value=v.get('upper_1e17',v.get('lower_Av'))
                        if v.get('status')!='ok' or value is None or not v['trace']:return False
                        boundary=min(v['trace'],key=lambda t:abs(t['value']-value))
                        return abs(boundary['deviance']-9.)<=.1 and all(t['deviance']>=-.05 for t in v['trace'])
                    if all(checked(v) for v in profiles.values()):
                        old_traces[feature]=profiles
        law=CCM89(Rv=3.1)
        targets=BLUE_LINES+(['Pabeta'] if anchor_name=='Paalpha' else [])
        traces={}
        for feature in targets:
            if feature not in rows.index or rows.loc[feature,'covered_fraction']<.8:
                base['rows'].append(dict(source=source,anchor=anchor_name,blue_line=feature,status='no_usable_coverage'))
                continue
            blue=rows.loc[feature]
            bi=names.index(feature)
            fi=names.index('NII_fraction') if feature=='Halpha_NII_total' else None
            intrinsic=float(anchor.intrinsic_relative_Halpha/blue.intrinsic_relative_Halpha)
            delta=float(law(blue.rest_wave_um*u.um)-law(anchor.rest_wave_um*u.um))
            row=dict(source=source,anchor=anchor_name,anchor_snr=float(anchor.snr),blue_line=feature,
                blue_snr=float(blue.snr),blue_best_flux_cgs=float(blue.flux_cgs),
                blue_bootstrap_sd_cgs=float(blue.uncertainty_cgs),caseB_ratio=intrinsic,
                blue_covered_fraction=float(blue.covered_fraction),
                anchor_required_by_profile=bool(red_zero>9.))
            if blue.snr>=3:
                red_draw=cache['samples'][:,ri]
                blue_draw=cache['samples'][:,bi].copy()
                if fi is not None:blue_draw*=1-cache['samples'][:,fi]
                with np.errstate(divide='ignore',invalid='ignore'):
                    draws=2.5*np.log10((red_draw/blue_draw)/intrinsic)/delta
                valid=np.isfinite(draws)
                lo,hi=np.quantile(draws[valid],[.16,.84])
                av=float(2.5*np.log10(anchor.flux_cgs/blue.flux_cgs/intrinsic)/delta)
                row.update(status='measurement',Av_mag=av,Av_q16_mag=float(lo),Av_q84_mag=float(hi))
            else:
                reusable=old_traces.get(feature,{})
                upper=reusable.get('flux_upper') or calculator.flux_upper(bi,blue.uncertainty_cgs/1e-17,fraction_index=fi)
                retry=None
                if upper['status']=='failed':
                    retry=ProfileCalculator(model,optimum,threshold=9.,multistart=True)
                    upper=retry.flux_upper(bi,blue.uncertainty_cgs/1e-17,fraction_index=fi)
                if red_zero<=9.:
                    lower=dict(status='unbounded',lower_Av=None,trace=[],
                        reason='Zero Paschen flux lies in the profile confidence set; no finite Av lower bound')
                else:
                    lower=reusable.get('Av_lower') or calculator.av_lower(ri,bi,intrinsic,delta,fraction_index=fi)
                    if lower['status']=='failed':
                        retry=retry or ProfileCalculator(model,optimum,threshold=9.,multistart=True)
                        lower=retry.av_lower(ri,bi,intrinsic,delta,fraction_index=fi)
                if retry is not None and retry.lowest_cost<calculator.lowest_cost:
                    calculator.lowest_cost=retry.lowest_cost
                    calculator.lowest_parameters=retry.lowest_parameters.copy()
                traces[feature]=dict(flux_upper=upper,Av_lower=lower)
                row.update(status='upper_limit',flux_upper_status=upper['status'],Av_lower_status=lower['status'],
                    blue_upper_limit_cgs=upper['upper_1e17']*1e-17 if upper.get('upper_1e17') is not None else None,
                    Av_lower_limit_mag=lower.get('lower_Av'))
                if upper['status']=='ok' and lower['status']=='unbounded':
                    row['status']='upper_limit_no_Av_bound'
                elif upper['status']!='ok' or lower['status']!='ok':
                    row['status']='profile_incomplete'
                    row['error']='; '.join(r.get('error',r['status']) for r in [upper,lower] if r['status']!='ok')
                print(f"{source} {feature}: {row['status']} Av>{row.get('Av_lower_limit_mag')}",flush=True)
            if calculator.lowest_cost<optimum.cost-.05:
                np.savez_compressed(seed_path,best=calculator.lowest_parameters)
                if _attempt<3:
                    print(f'{source}: immediately refining improved nuisance solution before limits',flush=True)
                    return run_source(job,_attempt+1)
                raise RuntimeError('New nuisance solutions still improve the baseline; limits unresolved')
            base['rows'].append(row)
            (folder/'profile_traces.json').write_text(json.dumps(traces,indent=2)+'\n')
            cached.write_text(json.dumps(base,indent=2)+'\n')
        if calculator.lowest_cost<optimum.cost-.05:
            np.savez_compressed(seed_path,best=calculator.lowest_parameters)
            if _attempt<3:
                print(f'{source}: refining improved nuisance solution before limits',flush=True)
                return run_source(job,_attempt+1)
            raise RuntimeError('New nuisance solutions still improve the baseline; limits unresolved')
        base.update(status='ok',complete=True)
    except Exception as exc:
        base.update(status='failed',error=f'{type(exc).__name__}: {exc}')
    cached.write_text(json.dumps(base,indent=2)+'\n')
    return base


def render(out):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    __import__('matplotlib').rcParams.update({'font.size':14,'axes.labelsize':16,'axes.titlesize':17,'xtick.labelsize':14,'ytick.labelsize':13})
    out=Path(out)
    manifest=json.loads((out/'manifest.json').read_text())
    for i,source in enumerate(manifest['sources']):
        path=out/source['source']/'profiles.json'
        if source['status']=='ok' and path.exists():
            latest=json.loads(path.read_text())
            if latest.get('complete') and latest.get('input_sha256')==source.get('input_sha256'):
                manifest['sources'][i]=latest
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    records=manifest['sources']
    rows=pd.DataFrame([r for source in records for r in source['rows']])
    rows.to_csv(out/'line_limits_and_attenuation.csv',index=False)
    tables={}
    for source in records:
        table=rows.loc[rows.source.eq(source['source'])].reset_index(drop=True)
        table.attrs.update(source=source['source'],source_profile_status=source['status'],
            flux_unit='erg s^-1 cm^-2',profile_deviance_threshold=9.,
            anchor=source.get('anchor'),anchor_required_by_profile=source.get('anchor_required_by_profile'))
        tables[source['source']]=table
    pd.to_pickle(tables,out/'limits_by_source.pkl')
    sources=[s for s in records if 'anchor' in s]
    anchor_cut=manifest.get('anchor_selection',dict(anchor_snr=3.,strict=False))
    anchor_description=('>' if anchor_cut['strict'] else '>=')+str(anchor_cut['anchor_snr']).rstrip('0').rstrip('.')
    sources.sort(key=lambda s:s['source'])
    indices={s['source']:i+1 for i,s in enumerate(sources)}
    pd.DataFrame([dict(plot_id=indices[s['source']],source=s['source'],anchor=s['anchor'],
        anchor_snr=s['anchor_snr'],anchor_zero_deviance=s.get('anchor_zero_deviance'),
        anchor_required_by_profile=s.get('anchor_required_by_profile'),status=s['status'])
        for s in sources]).to_csv(out/'sources.csv',index=False)
    colors={'Paalpha':'#2468a2','Pabeta':'#d17c1f','Pagamma':'#399159','Padelta':'#985aa4','Paepsilon':'#8f6d46'}
    def figure(features,filename):
        fig=Figure(figsize=(8,len(features)*max(10,.34*len(sources)+2)));FigureCanvasAgg(fig)
        axes=fig.subplots(len(features),1,squeeze=False).flat
        for ax,feature in zip(axes,features):
            data=rows.loc[rows.blue_line.eq(feature)]
            values=[]
            for r in data.itertuples():
                if r.status=='measurement':values.extend([r.Av_mag,r.Av_q16_mag,r.Av_q84_mag])
                elif r.status=='upper_limit':values.append(r.Av_lower_limit_mag)
            low=min(values+[0]);high=max(values+[3]);span=max(high-low,2)
            ax.set_xlim(low-.07*span,high+.12*span)
            for s in sources:
                y=indices[s['source']];color=colors[s['anchor']]
                line=data.loc[data.source.eq(s['source'])]
                if line.empty:
                    text='profile failed' if s['status']=='failed' else 'not applicable'
                    ax.text(.02,y,text,transform=ax.get_yaxis_transform(),fontsize=12,color='.5');continue
                r=line.iloc[0]
                if r.status=='measurement':
                    ax.hlines(y,r.Av_q16_mag,r.Av_q84_mag,color=color,lw=1)
                    ax.plot(r.Av_mag,y,'o',ms=4,color=color,
                            markerfacecolor=color if s.get('anchor_required_by_profile',True) else 'white')
                elif r.status=='upper_limit':
                    ax.plot(r.Av_lower_limit_mag,y,'|',ms=9,color=color)
                    ax.annotate('',xy=(r.Av_lower_limit_mag+.065*span,y),xytext=(r.Av_lower_limit_mag,y),
                        arrowprops=dict(arrowstyle='->',lw=1,color=color))
                else:
                    text=('no coverage' if r.status=='no_usable_coverage' else
                          'flux UL; no Aᵥ bound' if r.status=='upper_limit_no_Av_bound' else 'profile unresolved')
                    ax.text(.02,y,text,transform=ax.get_yaxis_transform(),fontsize=12,color='.5')
            ax.axvline(0,color='.6',lw=.7)
            label={'Halpha_NII_total':'Hα','Hbeta':'Hβ','Hgamma':'Hγ','Hdelta':'Hδ','Hepsilon':'Hε','Pabeta':'Paβ'}[feature]
            ax.set(xlabel='Aᵥ (mag)',title=f'Paschen / {label}',ylim=(len(sources)+.8,.2))
            ax.set_yticks(range(1,len(sources)+1));ax.tick_params(labelsize=13)
            ax.grid(axis='y',alpha=.12)
        for ax in fig.axes:ax.set_ylabel('Source ID number (see report)')
        first=fig.axes[0]
        for anchor,color in colors.items():
            if any(s['anchor']==anchor for s in sources):
                first.plot([],[],'o',color=color,label=anchor.replace('alpha','α').replace('beta','β').replace('gamma','γ').replace('delta','δ'))
        if any(s.get('anchor_required_by_profile') is False for s in sources):
            first.plot([],[],'o',ms=4,color='.4',markerfacecolor='white',label='Anchor ambiguous in profile')
        first.legend(fontsize=12,loc='upper center',bbox_to_anchor=(.5,-.075),ncol=2)
        fig.suptitle('Paschen-selected attenuation:\ndetections and lower limits',fontsize=18)
        fig.tight_layout(rect=(0,0,1,.965),h_pad=3)
        fig.savefig(out/filename,dpi=160,bbox_inches='tight')
        fig.savefig(out/filename.replace('.png','.svg'),bbox_inches='tight')
    figure(['Halpha_NII_total','Hbeta'],'Paschen_blue_limits.png')
    figure(['Hgamma','Hdelta','Hepsilon'],'higher_Balmer_limits.png')
    figure(['Pabeta'],'Paalpha_Pabeta_limits.png')
    report=['# Paschen-anchored attenuation with blue-line upper limits','',
        f"{len(records)} input source spectra; {len(sources)} have a Paschen line detected at S/N{anchor_description}. "
        'The anchor is the longest-wavelength detected Paschen line. Balmer detections are not required.','',
        '![Halpha and Hbeta](Paschen_blue_limits.png)','',
        'Below S/N=3, blue lines are quoted as upper limits, and their Paschen/blue ratios give Av lower limits. '
        'Both limits use delta robust deviance=9, approximately 3-sigma-equivalent. These are not calibrated coverage statements. '
        'Flux upper limits refit the continuum, redshift, blends, response scale and other lines. Av lower limits additionally profile the Paschen amplitude, rather than treating it as exact. '
        'Halpha is total Halpha+[NII] multiplied by (1−NII_fraction), with the fraction varied during profiling. Bounds remain conditional on the existing blend/continuum/response assumptions.','',
        'The Paschen anchor is also tested at zero flux. If zero is inside the profile confidence set, no finite Av lower bound is claimed. '
        'Hollow points show nominal ratios from the original fit where that Paschen detection is not required by the broader spectral profile; they need review. '
        'Alternative fits that improve the nuisance solution trigger baseline refinement before limits are accepted.','',
        'Negative Av and negative lower bounds are retained; a weak lower bound need not imply positive attenuation. '
        'Lack of wavelength coverage is not treated as a nondetection. No false numeric Balmer Av is assigned when both Halpha and Hbeta are undetected; the source-ID panels retain those objects. '
        'The parent sample and selection are recorded in manifest.json. '
        'No stellar-absorption or slit-loss correction is added; systematic errors are not included. The spectral profile uses the existing robust fitter objective, not the bootstrap AR1 covariance model.','',
        '![Higher Balmer lines](higher_Balmer_limits.png)','',
        '![Paalpha/Pabeta](Paalpha_Pabeta_limits.png)','',
        '[Measurements and limits](line_limits_and_attenuation.csv) · [Source-keyed DataFrames](limits_by_source.pkl)','',
        '| Plot ID | Source | Paschen anchor | Halpha | Hbeta |','|---:|---|---|---|---|']
    for s in sources:
        def description(feature):
            selected=rows.loc[rows.source.eq(s['source'])&rows.blue_line.eq(feature)]
            if selected.empty:return 'unavailable'
            r=selected.iloc[0]
            if r.status=='measurement':return f'Av={r.Av_mag:.2f}'
            if r.status=='upper_limit':return f'Av>{r.Av_lower_limit_mag:.2f}; flux<{r.blue_upper_limit_cgs:.3g}'
            if r.status=='upper_limit_no_Av_bound':return f'flux<{r.blue_upper_limit_cgs:.3g}; Av unconstrained'
            if r.get('blue_upper_limit_cgs',None) is not None and pd.notna(r.get('blue_upper_limit_cgs')):
                return f'flux<{r.blue_upper_limit_cgs:.3g}; Av unresolved'
            return r.status
        report.append(f"| {indices[s['source']]} | {s['source']} | {s['anchor']} | {description('Halpha_NII_total')} | {description('Hbeta')} |")
    report+=['','Quoted fluxes are in erg s^-1 cm^-2. Per-source profile traces, optimizer baselines and provenance are retained. Existing line-fit products were not overwritten.','']
    (out/'REPORT.md').write_text('\n'.join(report))
    print(rows.groupby(['blue_line','status']).size().to_string(),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('line_results',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--refresh',action='store_true')
    parser.add_argument('--anchor-snr',type=float,default=3.)
    parser.add_argument('--strict-anchor-snr',action='store_true')
    args=parser.parse_args();root,out=args.line_results.resolve(),args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if args.refresh:render(out);return
    inputs=pd.read_csv(root/'reddy_figure20/attenuation_snr3/hydrogen_lines.csv')
    selection=json.loads((root/'manifest.json').read_text())['sources']
    settings=dict(anchor_snr=args.anchor_snr,strict=args.strict_anchor_snr)
    jobs=[(str(root),str(out),r['source'],inputs.loc[inputs.source.eq(r['source'])].to_dict('records'),r,settings) for r in selection]
    manifest=dict(snr_detection_threshold=3,profile_deviance_threshold=9.,law='CCM89',Rv=3.1,
        caseB='PyNeb 15000K, 100cm^-3',anchor_selection=settings,line_results=str(root),
        upper_limit_interpretation='Conditional approximate 3-sigma-equivalent spectral-profile limits',sources=[])
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for future in as_completed([pool.submit(run_source,job) for job in jobs]):
            record=future.result();manifest['sources'].append(record)
            (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
            print(f"[{len(manifest['sources'])}/{len(jobs)}] {record['source']} {record['status']} {record.get('error','')}",flush=True)
    manifest['sources'].sort(key=lambda r:r['source'])
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    render(out)


if __name__=='__main__':main()
