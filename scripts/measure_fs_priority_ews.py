#!/usr/bin/env python3
"""Update Good-source rough EWs in Halpha / [O III]+Hbeta / other-line priority."""
from pathlib import Path
import argparse
import json
import shutil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.fixed_slit.experimental.priority_ew import measure_priority_ew
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum
from nirspec_ninja.fixed_slit.redshift import PRISM_R
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('assessment',type=Path)
    args=parser.parse_args();update_priority_ews(args.assessment.resolve())

def update_priority_ews(p,folder=None):
    folder=folder or p/'good_source_metrics_20261201';csv=folder/'good_source_spectral_metrics.csv'
    table=pd.read_csv(csv);backup=folder/'before_priority_ew';backup.mkdir(exist_ok=True)
    if not (backup/csv.name).exists():shutil.copy2(csv,backup/csv.name)
    rows=json.loads((metadata_path(p,'run_summary.json')).read_text());lookup={Path(r['extraction']).resolve():r for r in rows if r.get('extraction')}
    override=metadata_path(p,'line_measurement_overrides.json');overrides=json.loads(override.read_text()) if override.exists() else {}
    for index,entry in table.iterrows():
        row=lookup[Path(entry.input_csv).resolve()];d=json.loads(Path(row['png']).with_suffix('.json').read_text());frame=pd.read_csv(entry.input_csv,comment='#')
        wave,flux,error,edges,usable=prepare_spectrum(frame,tuple(map(tuple,d['fit_exclusions_um'])))
        resolution=np.polynomial.polynomial.polyval(wave,PRISM_R['point'][d['metadata']['SLTNAME'].upper()])
        result=measure_priority_ew(wave,flux,error,edges,usable,resolution,row['galaxy_fit_z'],reject=overrides.get(entry.source,{}).get('reject_line_measurement',False))
        best=result['best'];flags=[]
        if best:
            if best['reduced_chi2']>3:flags.append('poor local fit')
            if best['width_factor']>=2:flags.append('width at upper bound')
            if best['covered_fraction']<.995:flags.append('up to 5% masked tail extrapolation')
        fields=dict(ew_feature=best['feature'] if best else '',ew_status=result['status'],ew_rest_A=best['rest_ew_A'] if best and best['rest_ew_A'] is not None else np.nan,
            ew_line_flux_erg_s_cm2=best['flux_cgs'] if best else np.nan,ew_line_flux_err_erg_s_cm2=best['error_cgs'] if best else np.nan,
            ew_continuum_ujy=best['continuum_ujy'] if best else np.nan,ew_line_snr=best['snr'] if best else np.nan,
            ew_observed_wavelength_um=best['center_um'] if best else np.nan,
            ew_observed_wavelengths_um='; '.join(f'{x:.6f}' for x in best['observed_wavelengths_um']) if best else '',
            ew_rest_wavelengths_um='; '.join(f'{x:.6f}' for x in best['rest_wavelengths_um']) if best else '',
            ew_quality_notes='; '.join(flags),ew_blend_note=best.get('blend_note','') if best else '',ew_redshift_gal=row['galaxy_fit_z'])
        for key,value in fields.items():table.loc[index,key]=value
        file=folder/'measurements'/(entry.source+'.json');record=json.loads(file.read_text());record['priority_ew']=result;record['rough_rest_ew_angstrom']=best['rest_ew_A'] if best else None;file.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
        print(entry.source,fields['ew_feature'] or fields['ew_status'],flush=True)
    table=table.drop(columns=['brightest_line_rest_ew_A'],errors='ignore');table.to_csv(csv,index=False)
    summary=dict(priority=['Hα blend','[O III]+Hβ','other identified line'],feature_counts=table.ew_feature.fillna('unavailable').replace('','unavailable').value_counts().to_dict(),available_rest_ews=int(table.ew_rest_A.notna().sum()),sources=len(table),wavelength_units='observed and rest microns; multi-line complexes list each component',ew_units='angstrom',redshift='existing provisional galaxy fit',brightest_line_flux_columns_unchanged=True)
    (folder/'priority_ew_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
