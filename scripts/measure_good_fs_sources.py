#!/usr/bin/env python3
"""Measure continuum and brightest observed emission features for Good FS sources."""
from pathlib import Path
import argparse
import hashlib
import json
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum
from nirspec_ninja.fixed_slit.redshift import read_metadata, PRISM_R
from nirspec_ninja.fixed_slit.experimental.spectral_metrics import (
    median_band_fnu,brightest_feature,line_profile_ujy,FLUX_UNIT,rest_equivalent_width_angstrom)
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path


def source_label(path):
    match=re.match(r'(\d{4}-\d{2}-\d{2})_VID(\d{11})_(s\d+[ab]\d)_',Path(path).name)
    return f'{match[1]}_V{match[2]}_{match[3].upper()}'


def measure_one(row,decision,output,min_snr,override=None):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    output=Path(output);source=Path(row['extraction']);frame=pd.read_csv(source,comment='#')
    metadata=read_metadata(source)
    if metadata.get('BUNIT')!='Jy':raise ValueError(f'Expected Jy: {source}')
    diagnostic=json.loads(Path(row['png']).with_suffix('.json').read_text())
    input_hash=hashlib.sha256(source.read_bytes()).hexdigest()
    assert input_hash==diagnostic['input_sha256']
    exclusions=tuple(tuple(interval) for interval in diagnostic['fit_exclusions_um'])
    wave,flux,error,edges,usable=prepare_spectrum(frame,exclusions)
    median,n,total=median_band_fnu(frame.wave.to_numpy(float),frame.fnu.to_numpy(float))
    resolution=np.polynomial.polynomial.polyval(wave,PRISM_R['point'][metadata['SLTNAME'].upper()])
    result=brightest_feature(wave,flux,error,edges,usable,resolution,min_snr=min_snr)
    if override and override.get('reject_line_measurement'):
        result.update(rejected_automatic_measurement=result['best'],best=None,
                      status='human_rejected',detected_features=0,human_measurement_review=override)
    best=result['best'];candidate=best or result['strongest_candidate'];label=source_label(row['input'])
    flags=[]
    if best and best['reduced_chi2']>3:flags.append('local fit residuals exceed supplied noise')
    if best and best['width_factor']>=3:flags.append('width reaches 3x instrumental limit; blend or broad line possible')
    if best and best['covered_fraction']<.995:flags.append('up to 5% Gaussian tail extrapolated across masked/missing bins')
    if override and override.get('reject_line_measurement'):flags.append(override['reason'])
    continuum=best['continuum_coefficients'][0] if best else np.nan
    ew=rest_equivalent_width_angstrom(best['flux_cgs'],continuum,best['center_um'],row['galaxy_fit_z']) if best else np.nan
    measurement=dict(source=label,median_fnu_2p5_3p5_ujy=median*1.e6,
        median_band_valid_bins=n,median_band_total_bins=total,
        brightest_line_flux_erg_s_cm2=best['flux_cgs'] if best else np.nan,
        brightest_line_flux_err_erg_s_cm2=best['error_cgs'] if best else np.nan,
        brightest_line_center_um=best['center_um'] if best else np.nan,
        brightest_line_fwhm_um=best['fwhm_um'] if best else np.nan,
        brightest_line_snr=best['snr'] if best else np.nan,
        line_status=result['status'],line_quality_notes='; '.join(flags),
        strongest_candidate_snr=candidate['snr'] if candidate else np.nan,
        brightest_line_continuum_ujy=continuum,ew_redshift_gal=row['galaxy_fit_z'],brightest_line_rest_ew_A=ew,
        human_notes=decision.get('notes',''),input_csv=str(source),input_sha256=input_hash)
    result.update(source=label,input_csv=str(source),input_sha256=input_hash,fit_exclusions_um=exclusions,
                  adopted_resolution='PRISM point-source polynomial; profile width searched over 1–3x FWHM',
                  median_fnu_ujy=median*1.e6,median_band_valid_bins=n,median_band_total_bins=total,quality_notes=flags)
    result.update(rough_rest_ew_angstrom=float(ew) if np.isfinite(ew) else None,ew_redshift=row['galaxy_fit_z'])
    (output/'measurements'/f'{label}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if candidate:
        center=candidate['center_um'];half=candidate['half_window_um'];local=np.abs(wave-center)<=half
        x=(wave-center)/half;coef=candidate['continuum_coefficients'];continuum=coef[0]+coef[1]*x+coef[2]*x*x
        profile,_=line_profile_ujy(wave,edges,center,candidate['fwhm_um'])
        model=continuum+profile*candidate['flux_cgs']/FLUX_UNIT
        fig=Figure(figsize=(9,4.5),layout='constrained');FigureCanvasAgg(fig);ax=fig.subplots()
        show=local&usable
        ax.plot(wave[local],np.where(usable,flux*1.e6,np.nan)[local],color='black',lw=1.1,label='Measured')
        ax.plot(wave[local],np.where(~usable,flux*1.e6,np.nan)[local],color='.75',lw=1)
        ax.fill_between(wave[local],np.where(show,(flux-error)*1.e6,np.nan)[local],np.where(show,(flux+error)*1.e6,np.nan)[local],color='.85')
        if result['status']!='human_rejected':
            ax.plot(wave[local],continuum[local],color='#b46a24',ls='--',label='Local continuum')
            ax.plot(wave[local],model[local],color='#286c98',lw=1.5,label='Continuum + Gaussian')
            ax.axvline(center,color='#286c98',ls=':',lw=.8)
        ax.set(xlabel='Observed wavelength (µm)',ylabel='fν (µJy)',xlim=(center-half,center+half))
        values=np.r_[((flux-error)*1.e6)[show],((flux+error)*1.e6)[show],model[show]]
        lo,hi=np.min(values),np.max(values);padding=.1*max(hi-lo,1.e-9);ax.set_ylim(lo-padding,hi+padding)
        fig.suptitle(f"{label}\n{'Human-rejected automatic feature; no line flux or EW reported' if result['status']=='human_rejected' else 'Brightest detected feature' if best else 'Highest-S/N candidate; below reporting threshold'}: {center:.4f} µm · S/N={candidate['snr']:.1f}",fontsize=11)
        fig.legend(*ax.get_legend_handles_labels(),loc='outside lower center',ncol=3,frameon=False)
        target=output/'line_checks'/f'{label}.png';fig.savefig(target,dpi=140,facecolor='white')
        measurement['line_diagnostic_png']=str(target)
    else:measurement['line_diagnostic_png']=''
    return row['rank'],measurement


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assessment',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--min-line-snr',type=float,default=5.)
    args=parser.parse_args();assessment=args.assessment.resolve();output=args.output.resolve()
    rows=json.loads((metadata_path(assessment,'run_summary.json')).read_text());decisions=json.loads((metadata_path(assessment,'human_review_decisions.json')).read_text())
    override_file=metadata_path(assessment,'line_measurement_overrides.json')
    overrides=json.loads(override_file.read_text()) if override_file.exists() else {}
    selected=[r for r in rows if decisions['decisions'].get(Path(r['input']).stem,{}).get('status')=='good']
    assert all(r['status']=='ok' for r in selected)
    output.mkdir(exist_ok=False);(output/'measurements').mkdir();(output/'line_checks').mkdir()
    (output/'selection.json').write_text(json.dumps(dict(decisions=decisions,sources=selected),indent=2)+'\n')
    results={}
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('spawn')) as pool:
        futures=[pool.submit(measure_one,row,decisions['decisions'][Path(row['input']).stem],str(output),args.min_line_snr,overrides.get(source_label(row['input']))) for row in selected]
        for future in as_completed(futures):
            rank,measurement=future.result();results[rank]=measurement
            pd.DataFrame([results[k] for k in sorted(results)]).to_csv(output/'good_source_spectral_metrics.csv',index=False)
            print(f"{len(results)}/{len(selected)}: {measurement['source']} · {measurement['line_status']}",flush=True)
    summary=dict(sources=len(results),detected=sum(v['line_status']=='detected' for v in results.values()),
                 no_detection=sum(v['line_status']!='detected' for v in results.values()),min_line_snr=args.min_line_snr,
                 units=dict(median_fnu='microJy',line_flux='erg s^-1 cm^-2'),
                 assessment=str(assessment),method='Full-band unweighted finite-bin fnu median; blind native-bin Gaussian emission-feature search with local quadratic continuum; existing fit exclusions applied to lines only.')
    # Keep the independent blind line-flux metric, then apply the EW priority.
    from measure_fs_priority_ews import update_priority_ews
    update_priority_ews(assessment,output)
    (output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
