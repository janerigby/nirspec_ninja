"""EXPERIMENTAL: redraw assessment PNGs from saved spectra and fits.

No spectral/template fitting is performed. Figures are regenerated in place.
"""
from pathlib import Path
import copy,json
from functools import partial
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from astropy.io import fits
from ..source_review import read_spatial,plot_review,initial_assessment
from ..source_extraction import _save_extraction_plot
from ..redshift import read_metadata
from ..nod_artifacts import mask_from_hdus
from ..fit_masks import FIT_EXCLUSIONS_UM
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path

def refresh_review(r, preserve_diagnostics=False):
 if r["status"]!="ok":return
 png=Path(r['png']);d=json.loads(png.with_suffix('.json').read_text());f=pd.read_csv(png.with_suffix('.csv'));fits=copy.deepcopy(d['fits'])
 for name,result in fits.items():
  result['z']=np.array(result['z']);result['score']=np.array([v if v is not None else np.nan for v in result['score']])
  if result['best']:
   result['best']['model']=f[name+'_model'].to_numpy();result['best']['used']=f[name+'_used'].to_numpy(bool)
 source=Path(d['input']);original=pd.read_csv(source,comment='#');ap=source.with_name(source.stem+'_aperture.json');geometry=json.loads(ap.read_text()) if ap.exists() else None
 max_width=max(1.,1.25*geometry['intrinsic_fwhm_arcsec']) if geometry else 1.
 spatial=read_spatial(d['s2d'],original,d['metadata'],max_width,saved_extent=d['morphology'] if preserve_diagnostics or not r.get('cal_preparation') else None,mask_nod_artifacts=not bool(r.get('cal_preparation')))
 spatial['native_wave']=original.wave.to_numpy(float)
 if r.get('cal_preparation') and not preserve_diagnostics:
  d['morphology']=spatial['extent'];d['nod_artifacts']=spatial['nod_artifacts']
  d['assessment']=initial_assessment(f.fnu.to_numpy(),f.fnu_err.to_numpy(),f.usable.to_numpy(bool),fits,spatial['extent'])
  png.with_suffix('.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
 if geometry:spatial['aperture']=geometry
 plot_review(png,f.wave.to_numpy(),f.fnu.to_numpy(),f.fnu_err.to_numpy(),f.usable.to_numpy(bool),fits,d['metadata'],spatial,None,d['settings']['minimum_coverage'],aligned_2d=True,fit_exclusions=d.get('fit_exclusions_um',FIT_EXCLUSIONS_UM))
 print('Refreshed',r['rank'],flush=True)

def refresh_extraction(r):
 source=Path(r['extraction']);m=read_metadata(source);frame=pd.read_csv(source,comment='#');bg=json.loads(source.with_name(source.stem+'_background.json').read_text());ap=source.with_name(source.stem+'_aperture.json');geometry=json.loads(ap.read_text()) if ap.exists() else None
 s2d=Path(r['s2d'])
 with fits.open(s2d) as h:
  data=h['SCI'].data.astype(float).copy();error=h['ERR'].data.astype(float);wave=h['WAVELENGTH'].data.astype(float);mask,report=(np.zeros(data.shape,bool),{}) if r.get('cal_preparation') else mask_from_hdus(h);dq=h['DQ'].data.copy() if 'DQ' in h else np.zeros(data.shape,dtype=np.uint32)
  if 'WHT' in h:data[~np.isfinite(h['WHT'].data)|(h['WHT'].data<=0)]=np.nan
  data[mask]=np.nan;dq[mask]|=1;unit=h['SCI'].header.get('BUNIT','unknown');targeted=str(h[0].header.get('FXD_SLIT','')).upper()==m['SLTNAME'].upper()
 slit=SlitPixels(m['SLTNAME'],data,wave,error,dq);good,excluded=spatial_pixel_mask(slit,int(m['clip_nan']));good&=~excluded[:,None];background_rows=np.zeros(data.shape[0],bool);background_rows[bg['background_rows']]=True
 selected=good&background_rows[:,None];ivar=np.where(selected,1/np.maximum(error,1e-100)**2,0.);den=ivar.sum(axis=0);raw=np.divide(np.sum(np.where(selected,data,0)*ivar,axis=0),den,out=np.full(data.shape[1],np.nan),where=den>0)
 frame.attrs.update(raw_background=raw,smoothing_um=float(m['background_smoothing_um']),protected_prism_feature=m['GRATING']=='PRISM',enclosed_flux=float(m['enclosed_flux']),non_flat_percent=float(m['non-flat']),native_unit=unit,nod_artifact_mask=mask,probably_targeted=targeted)
 if geometry:frame.attrs['aperture_geometry']=geometry
 trace=dict(center=float(m['trace_center']),fwhm=float(m['trace_fwhm']),significance=float(m['trace_sig2']))
 _save_extraction_plot(source.with_suffix('.png'),slit,trace,float(m['source_threshold']),float(m['aperture_lo']),float(m['aperture_hi']),good,excluded,background_rows,frame,m['BUNIT'],bool(int(m['aperture_clipped'])))
 print('Extraction strip',r['rank'],flush=True)


def refresh_assessment(output_dir,workers=3,reviews_only=False):
 output=Path(output_dir)
 rows=json.loads((metadata_path(output,'run_summary.json')).read_text())
 inputs=output/'assessment_inputs.json'
 if not inputs.exists():inputs=metadata_path(output,'selected_inputs.json')
 lookup={r['rank']:r for r in json.loads(inputs.read_text())}
 for row in rows:row['s2d']=row.get('cal_preparation',{}).get('s2d',lookup[row['rank']]['s2d'])
 rows=[r for r in rows if r.get('extraction')]
 with ProcessPoolExecutor(max_workers=workers) as pool:
  if not reviews_only:list(pool.map(refresh_extraction,rows))
  list(pool.map(partial(refresh_review,preserve_diagnostics=reviews_only),rows))
