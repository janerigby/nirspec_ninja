#!/usr/bin/env python3
"""Archive superseded FS products, retaining adopted data and reproducibility records."""
from pathlib import Path
import json,hashlib,shutil,zipfile,csv,collections
import pandas as pd
from manage_fs_secondary_review import ROOT as P,DEFAULT as S
A=P.parent/'FS_prism_archive_20261203'

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def files(root):return [f for f in root.rglob('*') if f.is_file() or f.is_symlink()]
def main():
 A.mkdir(exist_ok=False);pro=P/'provenance';archive=A/'superseded_products.zip';remove=set();keep=set();copies=[]
 # Current state plus both exclusion ledgers define the products still in use.
 frames=[pd.read_csv(P/f) for f in ['reports/FS_prism_sources_v1.0.csv','excluded_significance/sources.csv','excluded_exposure/sources.csv']]
 for t in frames:
  for field in ['spectrum_1d','spectrum_2d','review_png','extraction_png','background_png']:
   for value in t[field].dropna():
    f=P/value;assert f.is_file(),f;keep.add(f)
    if f.suffix in ('.png','.csv'):
     for side in f.parent.glob(f.stem+'*'):
      if side.is_file():keep.add(side)
 metrics=pd.read_csv(P/'reports/good_source_spectral_metrics.csv')
 for column in ['input_csv','line_diagnostic_png']:
  for value in metrics[column].dropna():
   f=Path(value)
   if f.is_relative_to(P):assert f.is_file(),f;keep.add(f)
 # Input selection CSVs and all per-source metadata remain authoritative.
 for root in [P,P/'excluded_significance',P/'excluded_exposure']:
  for r in json.loads((root/'run_summary.json').read_text()):
   for k in ['input','extraction','png','extraction_png','skip_png']:
    if r.get(k) and Path(r[k]).is_relative_to(P):keep.add(Path(r[k]))
 # Preserve current secondary fit caches and full source covariance once.
 dest=pro/'secondary_extraction';dest.mkdir()
 for name in ['fits','joint_fits','primary_cofits']:
  shutil.copytree(S/name,dest/name);copies.append((str(S/name),str(dest/name)))
 (dest/'metadata').mkdir()
 for f in [S/'run_summary.json',S/'selected_inputs.json',S/'sample_policy.json',S/'CONTEXT.md',*list((S/'provenance').glob('*.json'))]:
  if f.name in ['checksums.json','protected_release_sha256.json','validation.json']:continue
  q=dest/'metadata'/f.name
  if q.exists():q=dest/'metadata'/('provenance_'+f.name)
  shutil.copy2(f,q)
 # Retain exact configuration / screening metadata, not the old duplicated plots/tables.
 baseline=pro/'initial_screening';baseline.mkdir()
 for name in ['main','pilot']:
  out=baseline/name;out.mkdir()
  for f in (pro/name).iterdir():
   if f.is_file() and not f.name.startswith('20') and f.suffix in ('.json','.csv') and f.name not in ['run_summary.json','human_review_decisions.json','selected_inputs.json']:
    shutil.copy2(f,out/f.name)
 # Adopted recovery metadata is already in current rows, overrides, and sidecars.
 # Store compact per-trial provenance before archiving the old directories.
 adopted=pro/'adopted_extractions';adopted.mkdir();rows=json.loads((P/'run_summary.json').read_text());records=[]
 for r in rows:
  if not r.get('recovered_from_skipped'):continue
  records.append(dict(source_product_id=Path(r['input']).stem,extraction=r['extraction'],background_guard=r.get('background_guard'),recovery_notes=r.get('recovery_notes'),original_trial=r.get('recovery_parent')))
 (adopted/'records.json').write_text(json.dumps(records,indent=2)+'\n')
 # Remove only old provenance generations; selection inputs and origin manifests stay.
 retain={'selection_inputs','source_code.zip','build_command.json','external_cal_inputs.json','product_origin_manifest.json','relocation_manifest.json','secondary_extraction','initial_screening','adopted_extractions'}
 for f in pro.iterdir():
  if f.name not in retain:remove.update(files(f) if f.is_dir() else [f])
 for name in ['analysis','recovery_attempts']:remove.update(files(P/name))
 for name in ['1D_spectra','2D_spectra','PNGs']:
  for f in files(P/name):
   if f not in keep:remove.add(f)
 remove.update(files(S))
 # Completed browser-import history and obsolete report versions are in the archive.
 if (P/'redshift_review/imports').exists():remove.update(files(P/'redshift_review/imports'))
 for f in (P/'reports').glob('*.csv'):
  if f.stat().st_size and len(pd.read_csv(f))==0:remove.add(f)
 for name in ['reports/CONSTRUCTION.md','reports/KNOWN_ISSUES.md','reports/BACKGROUND_CONTAMINATION.md']:
  remove.add(P/name)
 for f in P.rglob('.DS_Store'):remove.add(f)
 # Avoid retaining compatibility aliases whose referenced product is already kept.
 # Resolve protection before removing anything and record exact contents in archive.
 protected={str(f.relative_to(P)):sha(f) for f in keep if f.is_file()};planned=[]
 with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for f in sorted(remove,key=str):
   if not f.exists() and not f.is_symlink():continue
   rel=f.relative_to(P.parent).as_posix()
   if f.is_symlink():
    content=json.dumps(dict(symlink=str(f.readlink()))).encode();z.writestr(rel+'.symlink.json',content);planned.append(dict(path=str(f),member=rel+'.symlink.json',symlink=str(f.readlink()),bytes=0))
   else:
    digest=sha(f);z.write(f,rel);planned.append(dict(path=str(f),member=rel,sha256=digest,bytes=f.stat().st_size))
 with zipfile.ZipFile(archive) as z:
  assert z.testzip() is None
  for item in planned:
   if 'sha256' in item:assert hashlib.sha256(z.read(item['member'])).hexdigest()==item['sha256']
 manifest=dict(archive=str(archive),removed_files=planned,preserved_products=protected,consolidated_secondary_metadata=copies)
 (A/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
 for item in planned:Path(item['path']).unlink()
 # Remove empty obsolete directories from leaves upward.
 for root in [P,S]:
  for f in sorted([d for d in root.rglob('*') if d.is_dir()],key=lambda x:len(x.parts),reverse=True):
   if not any(f.iterdir()):f.rmdir()
 if S.exists() and not any(S.iterdir()):S.rmdir()
 for rel,h in protected.items():assert sha(P/rel)==h,rel
 (pro/'cleanup_20261203.json').write_text(json.dumps(dict(archive=str(archive),manifest=str(A/'manifest.json'),archived_files=len(planned),archived_original_bytes=sum(v['bytes'] for v in planned),archive_bytes=archive.stat().st_size,secondary_staging_removed=not S.exists(),preserved_product_count=len(protected)),indent=2)+'\n')
 (A/'README.md').write_text('# FS prism cleanup archive — 2026-12-03\n\nSuperseded analyses, trials, review generations and duplicate secondary-stage products. Current science spectra, review decisions, fit masks and exclusion ledgers remain in FS_prism_sources_v1.0. See manifest.json for original paths, ZIP members and SHA256 values. Symlink entries store their original link target in a .symlink.json member. The archive was read back and verified before the originals were removed.\n')
 print(json.dumps(json.loads((pro/'cleanup_20261203.json').read_text()),indent=2))
if __name__=='__main__':main()
