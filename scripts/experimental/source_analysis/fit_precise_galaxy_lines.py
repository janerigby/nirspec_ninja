#!/usr/bin/env python3
"""Fit Good believable-redshift galaxies; select >=3 features with SD/flux<0.2.

The uncertainty is the conditional bootstrap SD of integrated feature flux.
Tied multiplets and blends count once; no deblended transition claim is made.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import os
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting import Spectrum, LineFitter, load_lines, covered_lines, prism_config, fit_spectrum, load_line_results
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse
from nirspec_ninja.line_fitting.report import write_report


def oversampled_review_model(folder, native, record, factor=12):
    """Evaluate saved parameters in fine bins, retaining native-bin group shifts."""
    import copy
    from scipy.interpolate import CubicSpline
    from nirspec_ninja.line_fitting.nii import restore_shapes
    saved=json.loads((folder/'fit_summary.json').read_text())
    metadata=saved['metadata'];cache=np.load(folder/'fit_parameters.npz')
    x=native.wave_um.to_numpy();edges=native[['bin_lo_um','bin_hi_um']].to_numpy()
    used=native.used.to_numpy()
    lines,_=covered_lines(load_lines(),x[used],record['catalog_redshift'])
    config=prism_config(record['catalog_redshift'],knots=np.asarray(metadata['continuum_knots_um']),lines=lines)
    config=restore_shapes(config,metadata)
    model=LineFitter(x,edges,native.fnu_ujy,native.error_ujy,used,lines=lines,
                    response=NIRSpecPrismResponse(metadata['slit']),config=config)
    assert model.parameter_names==cache['parameter_names'].tolist()
    p=cache['best'];np.testing.assert_allclose(model.predict(p),native.model_ujy,rtol=1e-7,atol=1e-10)
    subdivisions=np.linspace(0,1,factor+1)
    boundaries=edges[:,0,None]+np.diff(edges,axis=1)*subdivisions
    fine_edges=np.stack([boundaries[:,:-1],boundaries[:,1:]],axis=-1).reshape(-1,2)
    wave=fine_edges.mean(axis=1)
    fine=copy.copy(model);fine.x=wave;fine.edges=fine_edges;fine.profile_cache={};fine.pah_cache={}
    continuum=CubicSpline(model.knots,p[:model.nc],bc_type='natural')(wave)
    prediction=continuum.copy();n=p[model.off:];shape=model.shape_values(n);offsets=model.group_offsets(n)
    for line,flux in zip(lines,p[model.nc:model.off]):
        for rest,weight in zip(line.wavelengths_um,model.component_weights(line,shape)):
            center=shape.get(line.center_parameter,rest*(1+config.redshift+n[0]) if line.frame=='rest' else rest)
            if line.frame=='rest':center+=offsets[line.group]*np.interp(center,x,edges[:,1]-edges[:,0])
            if line.profile=='gaussian':profile,_=fine.profile(center,n[model.width_index],line.illumination)
            else:profile,_=fine.drude_profile(center,shape.get(line.width_parameter,line.width_um),n[model.width_index],line.illumination,line.asymmetry)
            prediction+=flux*weight*profile
    mask=np.repeat(used,factor)
    return wave,np.where(mask,prediction,np.nan),np.where(mask,continuum,np.nan)


def write_selected_review(output):
    """Render only the measured features used for selection, with flux tables."""
    import html
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    output=Path(output)
    manifest=json.loads((output/'manifest.json').read_text())
    heading=manifest.get('cohort_label') or (f'{len(manifest["sources"])} source spectra: fixed original sample, refitted'
             if manifest.get('cohort')=='fixed_original_sample' else
             f'{len(manifest["sources"])} galaxies with at least three precise emission features')
    sections=['<!doctype html><meta charset="utf-8"><title>Measured galaxy emission lines</title>',
        '<style>body{font:16px system-ui;max-width:1300px;margin:30px auto;padding:0 20px}img{width:100%}table{border-collapse:collapse}td,th{padding:5px 12px;text-align:left;border-bottom:1px solid #ddd}section{margin:45px 0}a{color:#1461a0}</style>',
        f'<h1>{heading}</h1>',
        '<p>Good spectra, human-believable redshifts. Feature flux bootstrap SD &lt;20%, modeled coverage ≥80%. '
        '100 conditional bootstrap refits; tied doublets and blends count once. Fluxes in 10⁻¹⁷ erg s⁻¹ cm⁻². '
        'No slit-loss or extinction correction; calibration and model systematics are not included.</p>',
        '<p>Spectra and residuals use native-bin steps. The saved best-fit model is evaluated at 12 sub-bins per native bin for display; no additional smoothing or refitting is applied.</p>',
        '<p><a href="precise_lines.csv">Qualifying line CSV</a> · <a href="selected_sources.csv">Selected source CSV</a> · '
        '<a href="precise_lines_by_source.pkl">Qualifying-line dictionary</a> · '
        '<a href="line_measurements_by_source.pkl">All fitted lines for selected sources</a></p>']
    for record in manifest['sources']:
        source=record['source'];folder=output/source
        model=pd.read_csv(folder/'model.csv')
        table=pd.read_csv(folder/'line_measurements_with_selection.csv')
        table=table.loc[table.precise_feature]
        fig=Figure(figsize=(13,5));FigureCanvasAgg(fig)
        ax,rx=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[4,1]})
        x=model.wave_um.to_numpy();used=model.used.to_numpy()
        f=np.where(used,model.fnu_ujy,np.nan);e=model.error_ujy.to_numpy()
        # Explicit native edges preserve irregular bins and gaps.
        step_x=model[['bin_lo_um','bin_hi_um']].to_numpy().ravel()
        ax.plot(step_x,np.repeat(f,2),color='.4',lw=.8,label='Spectrum')
        ax.fill_between(step_x,np.repeat(f-e,2),np.repeat(f+e,2),color='.65',alpha=.18,lw=0)
        fine_x,fine_model,fine_continuum=oversampled_review_model(folder,model,record)
        ax.plot(fine_x,fine_model,color='#be3437',lw=1.2,label='Continuum + lines')
        ax.plot(fine_x,fine_continuum,color='#2471a3',lw=1,label='Continuum')
        low,high=np.nanpercentile(f,[1,99.5]);high=max(high,float(np.nanmax(fine_model)))
        span=max(high-low,.01)
        ax.set_ylim(min(0,low)-span*.08,high+span*.45)
        for i,row in enumerate(table.itertuples()):
            center=float(str(row.modeled_observed_um).split(';')[0])
            ax.annotate(row.feature.replace('_total','').replace('_blend',''),
                xy=(center,float(np.interp(center,x,model.model_ujy))),
                xytext=(center,high+span*(.09+.09*(i%3))),ha='center',fontsize=7,rotation=25,
                arrowprops=dict(arrowstyle='-',color='.5',lw=.5))
        ax.set_ylabel('fν (µJy)');ax.legend(loc='upper left',fontsize=8,ncol=3)
        ax.set_title(source+f" · z={record['fitted_redshift']:.5f}",fontsize=11,pad=14)
        rx.plot(step_x,np.repeat(np.where(used,model.residual_sigma,np.nan),2),color='.4',lw=.7)
        rx.axhline(0,color='.3',lw=.5);rx.set(xlabel='Observed wavelength (µm)',ylabel='Δf / ERR')
        ax.set_xlim(.65,5.3)
        fig.tight_layout();fig.savefig(folder/'selected_features.png',dpi=130,bbox_inches='tight')
        note='; '.join(record['quality_notes'])
        display=pd.DataFrame({'Feature':table.label,'Observed λ (µm)':table.modeled_observed_um,
            'Flux':table.flux_cgs/1e-17,'Bootstrap SD':table.bootstrap_sd_cgs/1e-17,
            'Uncertainty (%)':table.fractional_uncertainty*100})
        sections.append(f'<section id="{source}"><h2>{source}</h2><p>{html.escape(note)}</p>'
            f'<img loading="lazy" src="{source}/selected_features.png">'
            +display.to_html(index=False,float_format=lambda v:f'{v:.3f}',border=0)
            +f'<p><a href="{source}/line_measurements.csv">All modeled features</a> · '
            f'<a href="{source}/fit_summary.json">Fit settings and provenance</a></p></section>')
    (output/'REVIEW.html').write_text('\n'.join(sections))


def fit_one(job):
    root, output, row, bootstrap = job
    root, output = Path(root), Path(output)
    source = row['source']
    folder = output / source
    path = root / row['spectrum_1d']
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    record = dict(source=source, status='pending', input=str(path), input_sha256=digest,
        catalog_redshift=row['galaxy_fit_z'], family=row['best_family'], believable_redshift=True,
        line_measurements=f'{source}/line_measurements.csv')
    try:
        mask_path = root / 'metadata/fit_masks' / (row['source_product_id'] + '_fit_masks.json')
        exclusions = json.loads(mask_path.read_text())['exclusions_um'] if mask_path.exists() else []
        # Resume only exact inputs and this run's bootstrap count.
        if (folder/'fit_summary.json').exists():
            saved = json.loads((folder/'fit_summary.json').read_text())
            if saved['metadata']['input_sha256'] != {str(path):digest} or saved['bootstrap_replicates'] != bootstrap:
                raise ValueError('Existing fit has mismatched inputs or bootstrap count')
        else:
            spectrum = Spectrum.from_csv(path, wavelength_range=(.65,5.3), exclusions=[v[:2] for v in exclusions])
            z = row['galaxy_fit_z']
            lines, excluded = covered_lines(load_lines(), spectrum.wavelength_um[spectrum.usable], z)
            lo, hi = spectrum.wavelength_um[spectrum.usable][[0,-1]]
            defaults = np.asarray(prism_config(z).continuum_knots_um)
            knots = np.unique(np.r_[lo, defaults[(defaults>lo)&(defaults<hi)], hi])
            config = prism_config(z, knots=knots, lines=lines)
            f, e = spectrum.flux_ujy[spectrum.usable], spectrum.error_ujy[spectrum.usable]
            config.continuum_bounds_ujy = (min(-2.,float(np.min(f-5*e))), max(3.,float(np.max(f+5*e))))
            slit = source.split('_')[2]
            model = LineFitter(spectrum.wavelength_um,spectrum.edges_um,spectrum.flux_ujy,spectrum.error_ujy,
                spectrum.usable,lines=lines,response=NIRSpecPrismResponse(slit),config=config)
            result = fit_spectrum(model,bootstrap=bootstrap,seed=501524,max_nfev=1200)
            result.metadata.update(title=source,input_metadata=spectrum.metadata,input_sha256={str(path):digest},
                excluded_features=excluded,exclusions_um=exclusions,continuum_bounds_ujy=config.continuum_bounds_ujy,
                continuum_knots_um=knots.tolist(),foreground=False,slit=slit,spatial_extent_supplied=False,
                point_calibration='msa_and_fs',selection='Good Galaxy and believable_redshift=True')
            result.write(folder)
        write_report(folder)
        summary = json.loads((folder/'fit_summary.json').read_text())
        table = pd.read_csv(folder/'line_measurements.csv')
        fraction = table.bootstrap_sd_cgs/table.flux_cgs
        # Coverage and positive SD avoid counting unconstrained or missing features.
        precise = (table.frame.eq('rest') & table.flux_cgs.gt(0) & table.bootstrap_sd_cgs.gt(0)
                   & fraction.lt(.2) & table.covered_fraction.ge(.8))
        record.update(status='ok', fitted_redshift=summary['redshift'],
                      precise_features=table.loc[precise,'feature'].tolist(), n_precise=int(precise.sum()),
                      selected=bool(precise.sum()>=3))
        record['quality_notes'] = []
        names = summary['parameters']
        if abs(summary['redshift']-row['galaxy_fit_z'])>.024:
            record['quality_notes'].append('redshift near search bound')
        if summary['LSF_scale']<.305 or summary['LSF_scale']>1.495:
            record['quality_notes'].append('LSF scale near bound')
        if any(names.get(name,0)>=99.9 for name in table.loc[precise,'feature']):
            record['quality_notes'].append('feature flux near upper bound')
        enriched = table.assign(fractional_uncertainty=fraction, precise_feature=precise)
        enriched.to_csv(folder/'line_measurements_with_selection.csv',index=False)
    except Exception as exc:
        record.update(status='failed',error=f'{type(exc).__name__}: {exc}',selected=False)
    return record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--bootstrap',type=int,default=100)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    root,out=args.catalog.resolve(),args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    catalog=pd.read_csv(root/'reports/good_sources.csv')
    decisions=json.loads((root/'metadata/redshift_review_decisions.json').read_text())['decisions']
    selected=catalog.loc[catalog.best_family.eq('Galaxy') & catalog.source_product_id.map(
        lambda s:decisions.get(s,{}).get('believable_redshift') is True)].sort_values('source')
    assessment=(root/'ASSESSMENT.md').read_text().split('## Good spectra')[1].split('\n## ')[0]
    ids={v.split('|')[1].strip() for v in assessment.splitlines() if v.startswith('| 20')}
    assert set(selected.source)<=ids and not selected.source.duplicated().any()
    records=[]
    metadata=dict(selection='Good Galaxy and believable_redshift=True; >=3 source features with 0<bootstrap_SD/flux<0.20 and covered_fraction>=0.8',
        bootstrap=args.bootstrap,assessment=str(root/'ASSESSMENT.md'),
        assessment_sha256=hashlib.sha256((root/'ASSESSMENT.md').read_bytes()).hexdigest(),
        candidate_count=len(selected),sources=records)
    jobs=[(str(root),str(out),r,args.bootstrap) for r in selected.to_dict('records')]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(fit_one,job) for job in jobs]
        for future in as_completed(futures):
            record=future.result();records.append(record)
            print(f"[{len(records)}/{len(jobs)}] {record['source']} {record['status']} n_precise={record.get('n_precise','?')} {record.get('error','')}",flush=True)
            (out/'screening_manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
    records.sort(key=lambda r:r['source'])
    metadata['sources']=[r for r in records if r.get('selected')]
    (out/'manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
    tables=load_line_results(out)
    pd.to_pickle(tables,out/'line_measurements_by_source.pkl')
    precise_tables={}
    source_rows=[]
    for record in metadata['sources']:
        table=pd.read_csv(out/record['source']/'line_measurements_with_selection.csv')
        precise_tables[record['source']]=table.loc[table.precise_feature].reset_index(drop=True)
        source_rows.append(dict(source=record['source'],redshift=record['fitted_redshift'],
            n_precise=record['n_precise'],quality_notes='; '.join(record['quality_notes'])))
    pd.to_pickle(precise_tables,out/'precise_lines_by_source.pkl')
    pd.DataFrame(source_rows).to_csv(out/'selected_sources.csv',index=False)
    if precise_tables:
        pd.concat([t.assign(source=s) for s,t in precise_tables.items()],ignore_index=True).to_csv(out/'precise_lines.csv',index=False)
    failures=[r for r in records if r['status']!='ok']
    lines=['# Emission-line fits: Good galaxies with believable redshifts','',
        f"{len(tables)} qualifying spectra from {len(records)} candidates; {len(failures)} failed fits.",'',
        'Selection: at least three source features with conditional bootstrap SD / flux <20%, positive SD, and >=80% modeled profile coverage. Blends and tied doublets count once. Fluxes in 10⁻¹⁷ erg s⁻¹ cm⁻². No extinction or slit-loss correction. Errors are conditional on the continuum/response assumptions, not full systematic uncertainties.','',
        '| Source | z | Precise features | Notes |','|---|---:|---:|---|']
    for r in metadata['sources']:
        lines.append(f"| [{r['source']}]({r['source']}/REPORT.md) | {r['fitted_redshift']:.5f} | {r['n_precise']} | {'; '.join(r['quality_notes'])} |")
    lines+=['','## Measured features','', '| Source | Feature | Flux ± SD |','|---|---|---:|']
    for source,table in precise_tables.items():
        for row in table.itertuples():
            lines.append(f'| {source} | {row.label} | {row.flux_cgs/1e-17:.3f} ± {row.bootstrap_sd_cgs/1e-17:.3f} |')
    lines+=['','```python','import pandas as pd',f'lines = pd.read_pickle({str(out/"precise_lines_by_source.pkl")!r})','```','',
            'All fitted features for selected sources: line_measurements_by_source.pkl. Qualifying features only: precise_lines_by_source.pkl and precise_lines.csv. Candidate-level outcomes: screening_manifest.json.']
    (out/'REPORT.md').write_text('\n'.join(lines)+'\n')
    write_selected_review(out)
    print(f'{len(tables)} qualifying sources; {len(failures)} failures. {out}',flush=True)


if __name__=='__main__':main()
