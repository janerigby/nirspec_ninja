#!/usr/bin/env python3
"""Noise-correlation and sample sensitivity of empirical centroid scatter."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
from assess_fs_wavelengths import ROOT,OUT,TARGETS,MAP,local_fit
from measure_fs_wavelength_complexes import fit,COMPLEXES
from summarize_fs_wavelengths import scatter_fit
from nirspec_ninja.line_fitting import Spectrum
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse

primary=pd.read_csv(OUT/'primary_relative_residuals.csv');catalog=pd.read_csv(OUT/'screened_catalog.csv').set_index('source');target={a[0]:a for a in TARGETS};complexes={a[0]:a for a in COMPLEXES}
rows=[];summary={}
for rho in [0.,.3,.8]:
 table=[]
 for source,t in primary.groupby('source'):
  row=catalog.loc[source];previous=ROOT/'reports/paschen_selected_pp04'/source
  saved=json.loads((previous/'fit_summary.json').read_text());z=saved['redshift'];old=pd.read_csv(previous/'line_measurements.csv').set_index('feature').to_dict('index')
  spec=Spectrum.from_csv(ROOT/row.spectrum_1d,wavelength_range=(.65,5.3),exclusions=[v[:2] for v in saved['metadata'].get('exclusions_um',[])])
  response=NIRSpecPrismResponse(source.split('_')[2])
  for r in t.to_dict('records'):
   name=r['feature']
   if name in complexes:
    _,ref,groups=complexes[name];a=fit(spec,response,name,ref,groups,z,rho=rho);b=fit(spec,response,name,ref,groups,z,degree=2,rho=rho)
   else:
    _,rest,w=target[name];a=local_fit(spec,response,name,rest,w,z,r['center_um'],rho=rho,old=old);b=local_fit(spec,response,name,rest,w,z,r['center_um'],rho=rho,degree=2,old=old)
   if a is None:raise RuntimeError('Sensitivity fit unavailable')
   rec=a[0];delta=b[0]['center_um']-rec['center_um'] if b else 0.
   rec.update(source=source,center_sd_effective_um=np.hypot(rec['center_sd_um'],delta),rho=rho,
              difference_from_rho06_bins=(rec['center_um']-r['center_um'])/r['native_bin_um'])
   table.append(rec);rows.append(rec)
 d=pd.DataFrame(table);tau,_=scatter_fit(d)
 summary[str(rho)]=dict(excess_sigma_bins=tau,median_abs_centroid_change_bins=float(d.difference_from_rho06_bins.abs().median()),max_abs_centroid_change_bins=float(d.difference_from_rho06_bins.abs().max()))
# All sample alternatives retain >=2 measurements per spectrum, rather than inventing a redshift.
variants={'no_optical_complexes':~primary.feature.isin(['Hbeta_OIII','Halpha_NII_SII']),
          'snr_gt8':primary.snr.gt(8),'exclude_HeI':~primary.feature.str.startswith('HeI_'),
          'wavelength_ge1p5':primary.center_um.ge(1.5)}
for label,mask in variants.items():
 t=primary.loc[mask].copy();counts=t.groupby('source').size();t=t.loc[t.source.isin(counts[counts>=2].index)].reset_index(drop=True)
 tau,_=scatter_fit(t);summary[label]=dict(excess_sigma_bins=tau,n_spectra=t.source.nunique(),n_centroids=len(t))
los=[]
for source in primary.source.unique():
 t=primary.loc[~primary.source.eq(source)].copy().reset_index(drop=True);tau,_=scatter_fit(t);los.append(dict(excluded_source=source,excess_sigma_bins=tau))
pd.DataFrame(los).to_csv(OUT/'leave_one_source_out_scatter.csv',index=False)
pd.DataFrame(rows).to_csv(OUT/'noise_sensitivity_centroids.csv',index=False)
(OUT/'sensitivity_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
