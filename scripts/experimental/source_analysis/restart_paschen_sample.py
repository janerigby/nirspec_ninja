#!/usr/bin/env python3
"""Select Good/Galaxy/human-believable-z spectra by a Paschen detection >5 sigma.

All current parent candidates receive the approved PP04-constrained line fit
before selection. Identical recent PP04 fits may be reused after input checks.
No requirement on the number of other detected emission features is imposed.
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
import hashlib,json,shutil,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from refit_pp04_sample import worker,write_profile_review
from fit_precise_galaxy_lines import write_selected_review
from nirspec_ninja.line_fitting import load_line_results

PASCHEN={'Paalpha','Pabeta','Pagamma','Padelta','Paepsilon'}
BALMER={'Halpha_NII_total','Hbeta','Hgamma','Hdelta','Hepsilon'}


def qualifying_paschen(table):
    snr=table.flux_cgs/table.bootstrap_sd_cgs
    use=table.feature.isin(PASCHEN)&table.bootstrap_sd_cgs.gt(0)&snr.gt(5)&table.covered_fraction.ge(.8)
    return table.loc[use,'feature'].tolist()


def candidate_job(job):
    catalog,old,recent,out,row,previous,recent_record=job
    catalog,old,recent,out=map(Path,(catalog,old,recent,out))
    source=row['source'];path=catalog/row['spectrum_1d']
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    mask=catalog/'metadata/fit_masks'/(row['source_product_id']+'_fit_masks.json')
    exclusions=json.loads(mask.read_text())['exclusions_um'] if mask.exists() else []
    old_summary=json.loads((old/source/'fit_summary.json').read_text())
    if digest!=previous['input_sha256'] or abs(row['galaxy_fit_z']-previous['catalog_redshift'])>1e-10:
        raise ValueError(f'Parent input/redshift changed for {source}; need a fresh baseline')
    if exclusions!=old_summary['metadata'].get('exclusions_um',[]):
        raise ValueError(f'Parent exclusions changed for {source}')
    checkpoint=out/source/'candidate_record.json'
    if checkpoint.exists():
        cached=json.loads(checkpoint.read_text())
        if cached['status']=='ok' and cached['input_sha256']==digest:
            return cached
    reused=False
    if recent_record is not None and not (out/source).exists():
        summary=json.loads((recent/source/'fit_summary.json').read_text())
        valid=(summary['metadata'].get('nii_constraint',{}).get('log10_bounds')==[-2.6,-.3]
            and summary['metadata']['input_sha256']=={str(path):digest}
            and summary['bootstrap_replicates']==100
            and summary['metadata'].get('exclusions_um',[])==exclusions)
        if valid:
            shutil.copytree(recent/source,out/source)
            record=dict(recent_record);reused=True
    if not reused:
        record=worker((str(old),str(out),previous))
    if record['status']!='ok':return record
    summary_path=out/source/'fit_summary.json';summary=json.loads(summary_path.read_text())
    summary['metadata'].update(cohort='Current human Good/Galaxy/believable-z parent; Paschen SNR>5 selection after fitting',
        selection='At least one Paschen feature with flux/bootstrap_SD>5 and coverage>=0.8; no other-feature requirement')
    summary_path.write_text(json.dumps(summary,indent=2)+'\n')
    table=pd.read_csv(out/source/'line_measurements.csv')
    passing=qualifying_paschen(table)
    record.update(selected=bool(passing),selected_paschen_features=passing,
        human_quality=row['human_review'],galaxy_classification=row['best_family'],human_believable_redshift=True,
        reused_identical_pp04_fit=reused,source=source,input=str(path),input_sha256=digest)
    (out/source/'candidate_record.json').write_text(json.dumps(record,indent=2)+'\n')
    return record


def summarize(out):
    data=pd.read_csv(out/'reddy_figure20/attenuation_snr3/hydrogen_lines.csv')
    ids=[r['source'] for r in json.loads((out/'manifest.json').read_text())['sources']]
    rows=[];summaries=[]
    for label,strict,threshold in [('SNR>=3',False,3.),('SNR>5',True,5.)]:
        use=(data.snr.gt(threshold) if strict else data.snr.ge(threshold))&data.covered_fraction.ge(.8)
        selected=data.loc[use]
        for source in ids:
            subset=selected.loc[selected.source.eq(source)]
            rows.append(dict(source=source,threshold=label,
                n_paschen=int(subset.feature.isin(PASCHEN).sum()),
                n_balmer=int(subset.feature.isin(BALMER).sum())))
        d=pd.DataFrame([r for r in rows if r['threshold']==label])
        summaries.append(dict(threshold=label,sample=len(ids),at_least_one_paschen=int(d.n_paschen.ge(1).sum()),
            at_least_two_paschen=int(d.n_paschen.ge(2).sum()),exactly_two_paschen=int(d.n_paschen.eq(2).sum()),
            two_paschen_one_balmer=int((d.n_paschen.ge(2)&d.n_balmer.ge(1)).sum()),
            two_paschen_two_balmer=int((d.n_paschen.ge(2)&d.n_balmer.ge(2)).sum())))
    pd.DataFrame(rows).to_csv(out/'hydrogen_detection_counts.csv',index=False)
    pd.DataFrame(summaries).to_csv(out/'hydrogen_summary.csv',index=False)
    return summaries


def write_report(out):
    manifest=json.loads((out/'manifest.json').read_text());summary=pd.read_csv(out/'hydrogen_summary.csv').set_index('threshold')
    quality=pd.read_csv(out/'nii_profile_quality.csv')
    records=manifest['sources']
    lines=['# Paschen-selected galaxies: restarted analysis','',
        f"**{len(records)} source spectra selected from {manifest['parent_count']} current parent candidates.** "
        'Parent requirements: human spectrum quality Good, Galaxy classification, and human-believable redshift. '
        'Selection requires at least one fitted Paschen feature with SNR strictly >5 and >=80% modeled profile coverage. '
        'No Balmer detection or three-other-feature requirement is imposed. These counts are source spectra, not deduplicated galaxies.','',
        f"The PP04-constrained fit was applied to all parent candidates: {manifest['reused_pp04_count']} identical recent PP04 fits were reused after input checks and "
        f"{manifest['parent_count']-manifest['reused_pp04_count']} candidates were newly refitted, each with 100 conditional bootstrap refits. "
        'SNR is fitted flux / bootstrap SD. The full candidate ledger is retained in screening_manifest.json.','',
        '## Balmer and Paschen summary','',
        '| Requirement | SNR>=3 | SNR>5 |','|---|---:|---:|']
    for key,label in [('sample','Selected sample'),('at_least_one_paschen','At least one Paschen line'),
        ('at_least_two_paschen','At least two Paschen lines'),('exactly_two_paschen','Exactly two Paschen lines'),
        ('two_paschen_one_balmer','At least two Paschen + one Balmer'),('two_paschen_two_balmer','At least two Paschen + two Balmer')]:
        lines.append(f"| {label} | {int(summary.loc['SNR>=3',key])} | {int(summary.loc['SNR>5',key])} |")
    lines+=['','[Per-source counts](hydrogen_detection_counts.csv) · [Summary CSV](hydrogen_summary.csv)','',
        'The SNR>5 column uses the selection threshold; the SNR>=3 column preserves the agreed detection convention for measured blue lines. '
        'Below SNR=3, covered blue lines are upper limits. Counts are before excluding manual profile-review flags; Halpha is inferred from the blend under the stated NII assumption.','',
        '## Measured ratios and attenuation','',
        '![Measured line ratios](hydrogen_pair_attenuation/measured_line_ratios.png)','',
        '![Attenuation comparisons](hydrogen_pair_attenuation/Av_pair_comparison.png)','',
        '[All pair comparisons and tables](hydrogen_pair_attenuation/REPORT.md)','',
        '![Blue-line limits](hydrogen_profile_limits/Paschen_blue_limits.png)','',
        '[All upper-limit and attenuation-bound products](hydrogen_profile_limits/REPORT.md)','',
        '## Assumptions and profile checks','',
        'The brighter NII6583/Halpha ratio has hard log10 bounds [-2.6,-0.3], following range seen in Pettini & Pagel 2004. With fixed NII brighter/fainter=3.071, '
        'the total NII fraction of the three-line blend is 0.003318773–0.399178284. No probability density inside the interval is imposed. '
        'The fainter NII component is included. Saved model bounds are used in bootstrap and profile calculations. '
        'Hbeta and total OIII remain independent amplitudes; OIII5008/4960 is fixed to 3.01304649.','',
        'Case B uses PyNeb, 15000 K and 100 cm^-3; attenuation uses CCM89 Rv=3.1. Stellar absorption is ignored. '
        'No slit-loss/extinction correction is added to the spectra. Negative Av remains a diagnostic. '
        'Profiles below SNR=3 use delta robust deviance=9, approximately 3-sigma-equivalent and conditional on the spectral model. '
        'Paschen anchors for censored plots must themselves have SNR>5. Missing coverage is not a nondetection. '
        'Correlated/bootstrap errors and shared Halpha are retained in pair plots; profiles retain red-amplitude and nuisance uncertainty.','',
        f"{int(quality.poor_local_profile.sum())} selected local Halpha-region profiles have residual RMS>2 supplied per-bin errors and need review. "
        f"{sum(r['nii_at_bound'] for r in records)} NII ratios are boundary-limited. Neither flag by itself rejects the NII assumption. "
        'The comparison with a broader ratio is descriptive, not a calibrated hypothesis test.','',
        '[Profile notes](NII_PROFILE_NOTES.md) · [Interactive profile comparisons](NII_PROFILE_REVIEW.html) · [Emission-line review](REVIEW.html)','',
        '[Source-keyed line DataFrames](line_measurements_by_source.pkl) · [Source-keyed upper-limit DataFrames](hydrogen_profile_limits/limits_by_source.pkl)','']
    (out/'REPORT.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('catalog',type=Path)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args();catalog=args.catalog.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    candidates=pd.read_csv(out/'parent_candidates.csv')
    old=catalog/'reports/precise_galaxy_lines';recent=catalog/'reports/precise_galaxy_lines_pp04'
    previous={r['source']:r for r in json.loads((old/'screening_manifest.json').read_text())['sources']}
    recent_records={r['source']:r for r in json.loads((recent/'manifest.json').read_text())['sources']}
    records=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs=[(str(catalog),str(old),str(recent),str(out),r,previous[r['source']],recent_records.get(r['source'])) for r in candidates.to_dict('records')]
        for future in as_completed([pool.submit(candidate_job,j) for j in jobs]):
            record=future.result();records.append(record)
            (out/'screening_manifest.json').write_text(json.dumps(dict(parent_count=len(candidates),sources=records),indent=2)+'\n')
            print(f"[{len(records)}/{len(candidates)}] {record['source']} {record['status']} selected={record.get('selected')} {record.get('error','')}",flush=True)
    if any(r['status']!='ok' for r in records):raise RuntimeError('Some parent fits failed; sample is not complete')
    records.sort(key=lambda r:r['source']);selected=[r for r in records if r['selected']]
    manifest=dict(cohort='paschen_snr_gt5',cohort_label=f'{len(selected)} source spectra: human Good, Galaxy, believable redshift, Paschen SNR>5',
        selection='Human Good; Galaxy; human believable redshift; at least one Paschen flux/bootstrap_SD>5; coverage>=0.8',
        parent_count=len(candidates),bootstrap=100,reused_pp04_count=sum(r['reused_identical_pp04_fit'] for r in records),sources=selected)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    pd.to_pickle(load_line_results(out),out/'line_measurements_by_source.pkl')
    precise={}
    for r in selected:
        table=pd.read_csv(out/r['source']/'line_measurements_with_selection.csv');precise[r['source']]=table.loc[table.precise_feature].reset_index(drop=True)
    pd.to_pickle(precise,out/'precise_lines_by_source.pkl')
    pd.concat([t.assign(source=s) for s,t in precise.items()],ignore_index=True).to_csv(out/'precise_lines.csv',index=False)
    pd.DataFrame(selected).rename(columns={'fitted_redshift':'redshift'}).to_csv(out/'selected_sources.csv',index=False)
    write_selected_review(out);write_profile_review(out)
    script=Path(__file__).parent
    def run(name,extra):subprocess.run([sys.executable,str(script/name),str(out),'--output',str(out/extra[0]),*extra[1:]],check=True)
    run('plot_hydrogen_attenuation.py',['reddy_figure20/attenuation_snr3','--inputs-only'])
    summarize(out)
    run('compare_hydrogen_pair_attenuation.py',['hydrogen_pair_attenuation'])
    run('extend_hydrogen_limits.py',['hydrogen_profile_limits','--workers',str(args.workers),'--anchor-snr','5','--strict-anchor-snr'])
    write_report(out)
    print(f'Complete: {len(selected)} selected spectra from {len(candidates)} parents. {out}',flush=True)


if __name__=='__main__':main()
