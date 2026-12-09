#!/usr/bin/env python3
"""Compare original screening trace_sig2 with the exact masked extraction inputs.

Read-only experiment: use the extraction detector, position hint, validity masks
and edge exclusion. Do not change membership, masks, spectra or human ratings.
"""
from pathlib import Path
import argparse,collections,hashlib,json,sys
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.stats import rankdata
from nirspec_ninja.fixed_slit.spatial_diagnostics import diagnostic_trace
from nirspec_ninja.subtract_background.fs_background import SlitPixels
from nirspec_ninja.fixed_slit.redshift import read_metadata


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def extraction_slit(path):
    """Match extract_source_s2d's input validity and WHT handling exactly."""
    with fits.open(path,memmap=False) as hdus:
        hdu=hdus['SCI'];version=hdu.header.get('EXTVER',1)
        data=np.array(hdu.data,float,copy=True);err=np.array(hdus['ERR',version].data,float,copy=True)
        wave=np.array(hdus['WAVELENGTH',version].data,float,copy=True)
        dq=np.array(hdus['DQ',version].data,copy=True) if ('DQ',version) in hdus else None
        if ('WHT',version) in hdus:
            w=np.asarray(hdus['WHT',version].data);data[~np.isfinite(w)|(w<=0)]=np.nan
        slit=SlitPixels(hdu.header['SLTNAME'].upper(),data,wave,err,dq)
        exposure=hdu.header.get('XPOSURE',hdus[0].header.get('XPOSURE'))
    return slit,exposure


def measure(item):
    row,rating=item;source=Path(row['input']).stem;selection=read_metadata(row['input'])
    record=dict(source=source,catalog_rank=row['rank'],human_review=rating,origin_batch=row['origin_batch'],original_trace_sig2=row['trace_sig2'],processing_status=row['status'],stored_extraction_trace_sig2=None,remeasured_trace_sig2=None,raw_significance=None,center_row=None,fwhm_rows=None,blocks_above_3sigma=None,selected_nod_exposure_s=None,s2d=None,s2d_sha256=None,clip_nan=None,center_hint=None,status='no_selected_2d',reason='No selected across-slit-position combine; no extraction input exists',matches_fit_input_hash=None)
    path=row.get('cal_preparation',{}).get('s2d')
    if not path:return record,None
    clip=int(selection.get('clip_nan',5));hint=row['cal_preparation'].get('center_hint');digest=sha(path)
    slit,exposure=extraction_slit(path);trace=diagnostic_trace(slit,clip_nan=clip,center_hint=hint)
    if row.get('extraction'):record['stored_extraction_trace_sig2']=float(read_metadata(row['extraction'])['trace_sig2'])
    if row.get('png'):
        fit=json.loads(Path(row['png']).with_suffix('.json').read_text());record['matches_fit_input_hash']=digest==fit['s2d_sha256'];assert record['matches_fit_input_hash'],source
    record.update(remeasured_trace_sig2=trace.get('significance'),raw_significance=trace.get('raw_significance'),center_row=trace.get('center'),fwhm_rows=trace.get('fwhm'),blocks_above_3sigma=trace.get('blocks_above_3sigma'),selected_nod_exposure_s=exposure,s2d=str(path),s2d_sha256=digest,clip_nan=clip,center_hint=hint,status=trace['status'],reason=trace.get('reason',''))
    assert sha(path)==digest
    return record,trace


def auc(frame,column):
    selected=frame[frame.human_review.isin(['good','bad'])&frame[column].notna()]
    positive=selected.human_review.eq('good').to_numpy();n=int(positive.sum());m=len(selected)-n
    if not n or not m:return None
    ranks=rankdata(selected[column].to_numpy());return float((ranks[positive].sum()-n*(n+1)/2)/(n*m))


def summarize(table):
    paired=table[table.stored_extraction_trace_sig2.notna()&table.remeasured_trace_sig2.notna()]
    difference=paired.remeasured_trace_sig2-paired.stored_extraction_trace_sig2
    labels={}
    for label in ['good','bad','skipped']:
        rows=table[table.human_review==label];valid=rows[rows.remeasured_trace_sig2.notna()]
        labels[label]=dict(entries=len(rows),remeasured=len(valid),median_original=float(valid.original_trace_sig2.median()) if len(valid) else None,median_nod_aware=float(valid.remeasured_trace_sig2.median()) if len(valid) else None,above_8=int((valid.remeasured_trace_sig2>8).sum()),above_10=int((valid.remeasured_trace_sig2>10).sum()),at_or_below_8=int((valid.remeasured_trace_sig2<=8).sum()))
    common=table[table.human_review.isin(['good','bad'])&table.remeasured_trace_sig2.notna()]
    return dict(entries=len(table),statuses=table.status.value_counts().to_dict(),existing_extractions_compared=len(paired),max_abs_difference_from_stored=float(abs(difference).max()) if len(paired) else None,stored_header_precision=0.001,all_existing_extractions_agree_within_header_precision=bool((abs(difference)<.00101).all()),by_rating=labels,exploratory_good_bad_auc_same_sources=dict(entries=len(common),original=auc(common,'original_trace_sig2'),nod_aware=auc(common,'remeasured_trace_sig2')),no_membership_changes=True)


def plot(table,path):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig=Figure(figsize=(11,5),layout='constrained');FigureCanvasAgg(fig);axes=fig.subplots(1,2)
    for label,color in [('good','#28784c'),('bad','#b33a37'),('skipped','#777777')]:
        selected=table[(table.human_review==label)&table.remeasured_trace_sig2.notna()]
        axes[0].scatter(selected.original_trace_sig2,selected.remeasured_trace_sig2,s=20,c=color,label=f'{label.title()} ({len(selected)})',alpha=.75)
        paired=selected[selected.stored_extraction_trace_sig2.notna()]
        axes[1].scatter(paired.stored_extraction_trace_sig2,paired.remeasured_trace_sig2,s=20,c=color,alpha=.75)
    values=table[['original_trace_sig2','stored_extraction_trace_sig2','remeasured_trace_sig2']].to_numpy(float);maximum=float(np.nanmax(values))*1.15
    for ax in axes:
        ax.plot([0,maximum],[0,maximum],c='.6',ls='--',lw=1)
        ax.set_xscale('symlog',linthresh=1);ax.set_yscale('symlog',linthresh=1)
        ax.set(xlim=(0,maximum),ylim=(0,maximum),ylabel='Remeasured trace_sig2 on masked nod-aware 2D')
        ax.spines[['top','right']].set_visible(False);ax.grid(alpha=.15)
    axes[0].set(xlabel='Original screening trace_sig2',title='Screening versus extraction input');axes[0].legend(frameon=False,fontsize=9)
    axes[1].set(xlabel='trace_sig2 saved in extracted 1D header',title='Reproduction of the extraction measurement')
    fig.suptitle('FS_prism_sources_v1.0 · same trace detector, different input stages')
    fig.savefig(path.with_suffix('.png'),dpi=160);fig.savefig(path.with_suffix('.svg'))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('catalog',type=Path);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=3);args=parser.parse_args();p=args.catalog.resolve();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False);(out/'trace_records').mkdir()
    rows=json.loads((p/'run_summary.json').read_text());doc=json.loads((p/'human_review_decisions.json').read_text());protected={str(f):sha(f) for f in [p/'run_summary.json',p/'selected_inputs.json',p/'human_review_decisions.json',p/'reports/FS_prism_sources_v1.0.csv']}
    results=[]
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('spawn')) as pool:
        futures=[pool.submit(measure,(r,doc['decisions'][Path(r['input']).stem]['status'])) for r in rows]
        for future in as_completed(futures):
            record,trace=future.result();results.append(record)
            if trace is not None:(out/'trace_records'/(record['source']+'.json')).write_text(json.dumps(trace,indent=2,allow_nan=False)+'\n')
            if len(results)%25==0:print(f'{len(results)}/{len(rows)} inputs checked',flush=True)
    table=pd.DataFrame(results).sort_values('catalog_rank');table.to_csv(out/'trace_significance_comparison.csv',index=False);summary=summarize(table);(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');plot(table,out/'trace_significance_comparison')
    for filename,digest in protected.items():assert sha(filename)==digest
    (out/'input_protection_checksums.json').write_text(json.dumps(protected,indent=2)+'\n')
    report=['# trace_sig2 on the extraction inputs','','Recompute the existing trace statistic on the exact masked, nod-aware selected 2D files used for extraction. This is a verification and comparison of input stages, not a new detection algorithm. Sample membership, ratings, spectra and masks are unchanged.','',f"Measured {summary['statuses'].get('ok',0)} selected 2D inputs. Another {summary['statuses'].get('failed',0)} selected input has no permitted trace center; {summary['statuses'].get('no_selected_2d',0)} entries have no selected 2D input.",'',f"Compared {summary['existing_extractions_compared']} saved extraction values. Maximum absolute difference: {summary['max_abs_difference_from_stored']:.6g}; saved headers truncate to 0.001.",'','| Human rating | Entries | Measurable selected 2D | Median original* | Median nod-aware | >8 | >10 |','|---|---:|---:|---:|---:|---:|---:|']
    for label,s in summary['by_rating'].items():report.append(f"| {label.title()} | {s['entries']} | {s['remeasured']} | {s['median_original']:.3f} | {s['median_nod_aware']:.3f} | {s['above_8']} | {s['above_10']} |")
    a=summary['exploratory_good_bad_auc_same_sources'];report += ['','*Medians compare the same measurable subset. Missing values are unavailable, not zero.','',f"Exploratory Good-versus-Bad rank AUC on the same {a['entries']} measurable sources: original {a['original']:.3f}; nod-aware {a['nod_aware']:.3f}. This selected, human-reviewed sample is truncated at original trace_sig2 ≥8; these values do not establish detection completeness, calibrated false-positive rates or an optimal new cut.",'','## What was held fixed','','Use SCI/ERR/WAVELENGTH and DQ when present; WHT ≤0 or nonfinite masks SCI, matching the extraction loader. Use the same spatial validity rule, clip_nan margin (normally five rows), selected-source center hint (±2 rows), detector search and trial correction. CAL artifact rejection is already present in the selected 2D files. No additional post-extraction nod mask or wavelength fit exclusions are applied to the spatial detector: those were not part of its extraction-stage input. The trace fit precedes local sky subtraction; changing a manual sky window alone does not change this statistic.','','The extraction pipeline already made this measurement. The rerun should therefore reproduce its saved values, apart from header rounding. The original screening statistic came from earlier combined products. A better-aligned screening stage could run on these same selected 2D inputs, but that requires constructing the nod-aware products before screening and validating the resulting selection. It is not a demonstrated new statistic.','','Twenty-eight catalog entries have no selected nod-aware 2D and are explicitly unavailable. Their unselected across-slit-position combines are not substituted or scored as though they were extraction inputs. A position-constrained trace fit can also be unavailable if no allowed source center remains.','','[Comparison figure](trace_significance_comparison.png) · [Per-source CSV](trace_significance_comparison.csv) · [Summary](summary.json)']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n');(out/'method_source.py').write_bytes(Path(__file__).read_bytes());print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
