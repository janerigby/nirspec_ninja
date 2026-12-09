"""EXPERIMENTAL: validate this 55-source assessment dataset.

Usage: python scripts/experimental/validate_source_sample.py OUTPUT_DIRECTORY
Expected dataset sizes/template counts are deliberately dataset-specific.
"""
from pathlib import Path
import json,hashlib,collections
import numpy as np
from PIL import Image
import sys
p=Path(sys.argv[1]).expanduser()
rows=json.loads((p/'run_summary.json').read_text())
ledger=json.loads((p/'screening_ledger.json').read_text())
policy=json.loads((p/'screening_policy.json').read_text())
all_rows=rows
assert len(all_rows)==55 and all(r['status'] in ('ok','skipped') for r in all_rows)
rows=[r for r in all_rows if r['status']=='ok']
assert len(rows)==54
assert len(ledger)==459
assert sum(r['visit_screening']['rejected'] for r in ledger)==67
assert sum(r['decision']=='keep' for r in ledger)==55
assert hashlib.sha256(Path(policy['file']).read_bytes()).hexdigest()==policy['sha256']
for r in ledger:
 assert hashlib.sha256(Path(r['input']).read_bytes()).hexdigest()==r['input_sha256']
for r in rows:
 assert not r['visit_screening']['rejected']
 png=Path(r['png'])
 with Image.open(png) as im: im.verify()
 d=json.loads(png.with_suffix('.json').read_text())
 assert d['visit_screening']['reject_file_sha256']==policy['sha256']
print('Verified: 54 successful review PNG/JSON products; 459 unchanged inputs; 67 screening rejects; 55 retained; reject-file hash matches.')
for key in ['morphology','best_family']:
 print(key,dict(collections.Counter(r['assessment'][key] for r in rows)))
print('aperture modes',dict(collections.Counter(r['extraction_mode'] for r in rows)))
print('JSON keys',list(d))
print('fit keys',list(d['fits']['Galaxy']))
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))
import pandas as pd
from nirspec_ninja.fixed_slit.fit_masks import fit_wavelength_mask,FIT_EXCLUSIONS_UM
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum
for r in rows:
 png=Path(r['png']);d=json.loads(png.with_suffix('.json').read_text())
 assert d['fit_exclusions_um']==[list(v) for v in FIT_EXCLUSIONS_UM]
 frame=pd.read_csv(r['extraction'],comment='#')
 wave,flux,error,edges,usable=prepare_spectrum(frame)
 allowed=fit_wavelength_mask(wave,edges)
 models=pd.read_csv(png.with_suffix('.csv'))
 for col in ['usable','Galaxy_used','Star_used','Cool dwarf_used']:
  assert not models.loc[~allowed,col].any(),(png,col)
 assert set(d['fits']['Galaxy']['score_by_lsf'])=={'point'}
print('Verified all fit-family masks, including overlapping bins, and point-source LSF for all 54 fitted sources.')
for r in rows:
 d=json.loads(Path(r['png']).with_suffix('.json').read_text())
 assert d['morphology']['fit_exclusions_um']==[list(v) for v in FIT_EXCLUSIONS_UM]
 assert d['templates']['bobcat']['count']==429
print('Verified spatial mask provenance and all 429 Bobcat templates in every review.')

assert hashlib.sha256(Path(policy['glow_file']).read_bytes()).hexdigest()==policy['glow_file_sha256']
for r in ledger:
 if r['decision']=='keep':
  assert r['visit_screening']['glow_score_med']<=10
  assert not r['visit_screening']['glow_matches']
print('Verified glow-table checksum and both glow cuts for all retained objects.')

for r in rows:
 g=r['background_guard']; bg=np.array(g['background_rows'])
 assert len(bg)>=2
 assert np.all(np.abs(bg-g['initial_center_row'])-.5>=g['initial_radius_rows'])
 assert np.all(np.abs(bg-g['final_center_row'])-.5>=g['final_radius_rows'])
 f=pd.read_csv(r['extraction'],comment='#')
 assert np.all(f.loc[f.fnu.notna(),'background_pixels']>=2)
 assert Path(r['extraction']).with_name(Path(r['extraction']).stem+'_background.json').exists()
print('Verified whole-pixel initial/final background guards, per-column counts, and all background sidecars.')

from astropy.io import fits
from nirspec_ninja.fixed_slit.nod_artifacts import mask_from_hdus
from nirspec_ninja.fixed_slit.redshift import read_metadata
count=0;source_count=0
for r in rows:
 source=Path(r['extraction']);d=json.loads(Path(r['png']).with_suffix('.json').read_text())
 with fits.open(d['s2d']) as h:mask,report=mask_from_hdus(h)
 saved=json.loads(source.with_name(source.stem+'_nod_artifacts.json').read_text())
 assert saved==dict(input=d['s2d'],**report)
 assert d['nod_artifacts']==report
 f=pd.read_csv(source,comment='#');ap=source.with_name(source.stem+'_aperture.json')
 if ap.exists():
  g=json.loads(ap.read_text());lo=np.array(g['lower_rows'],float);hi=np.array(g['upper_rows'],float)
 else:
  m=read_metadata(source);lo=np.full(len(f),float(m['aperture_lo']));hi=np.full(len(f),float(m['aperture_hi']))
 rr=np.arange(mask.shape[0])[:,None]
 aperture=(np.minimum(rr+.5,hi)-np.maximum(rr-.5,lo))>0
 lost=(mask&aperture).any(axis=0)
 assert f.fnu[lost].isna().all(),r['rank']
 count+=bool(mask.any());source_count+=bool(lost.any())
 with Image.open(source.with_suffix('.png')) as im:im.verify()
 previous=json.loads(Path(r['png']).with_name(Path(r['png']).name).with_suffix('.json').read_text())
 assert hashlib.sha256(Path(d['s2d']).read_bytes()).hexdigest()==d['s2d_sha256']
print('Verified nod mask provenance, missing aperture bins, all extraction PNGs and S2D hashes.')
print('Sources with masks:',count,'with source-aperture masking:',source_count)

for r in all_rows:
 source=Path(r['extraction'])
 with Image.open(source.with_suffix('.png')) as im:im.verify()
 assert source.with_name(source.stem+'_nod_artifacts.json').exists()
print('Verified all 55 extracted spectra/PNGs, including the below-cut object.')
