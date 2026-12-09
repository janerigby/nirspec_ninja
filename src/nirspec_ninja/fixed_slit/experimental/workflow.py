"""EXPERIMENTAL: rerun selected CAL-based source extractions and human-review fits.

No selection files or input FITS are edited. Review criteria are provisional.
"""
from pathlib import Path
import json,traceback,math
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
from ..source_review import load_review_templates,make_source_review
from ..source_extraction import extract_source_s2d
from ..redshift import read_metadata
from .assessment import write_assessment
OUT=MODELS=PROVENANCE=CAL_DIR=None


def initialize(output,cal_dir=None):
 global OUT,MODELS,PROVENANCE,CAL_DIR
 OUT=Path(output)
 CAL_DIR=Path(cal_dir) if cal_dir else None
 MODELS,PROVENANCE=load_review_templates()


def process(row):
 try:
  if row['visit_screening']['rejected']:raise ValueError('Rejected visit reached fitting stage')
  minimum=float(row.get('min_significance',20.))
  detection_threshold=min(10.,minimum)
  m=read_metadata(row['input'])
  from ..source_preparation import prepare_source_s2d
  source=Path(row['s2d'])
  if CAL_DIR is not None:
   # Pair beside staged symlinks without modifying original data or selections.
   staging=OUT/'inputs';staging.mkdir(exist_ok=True)
   paired=staging/source.name
   cal=staging/source.name.replace('_s2d.fits','_cal.fits')
   for dest,target in ((paired,source),(cal,CAL_DIR/cal.name)):
    target=target.expanduser().resolve()
    if not target.is_file():raise FileNotFoundError(f'Assessment input unavailable: {target}')
    if dest.exists() or dest.is_symlink():
     if dest.resolve()!=target:raise ValueError(f'Staged input differs: {dest}; choose a new output directory')
    else:dest.symlink_to(target)
   source=paired
  prepared=prepare_source_s2d(source,OUT/'extractions',threshold=detection_threshold,clip_nan=int(m.get('clip_nan',5)))
  if prepared['status']!='ok':
   return dict(rank=row['rank'],input=row['input'],trace_sig2=row['sig'],status='skipped',reason=prepared['reason'],cal_preparation=prepared)
  source=prepared['s2d']
  extraction_options=dict(center_hint=prepared['center_hint'],mask_nod_artifacts=False,threshold=detection_threshold)
  override_file=OUT/'source_background_overrides.json'
  if override_file.exists():
   override=json.loads(override_file.read_text()).get(Path(row['input']).stem)
   if override is not None:
    for key in ('background_max_row','background_row_indices','allow_partial_aperture'):
     if key in override:extraction_options[key]=override[key]

  smooth=float(row.get('prism_smoothing_um',.5))
  extracted=extract_source_s2d(source,OUT/'extractions',clip_nan=int(m.get('clip_nan',5)),**extraction_options,aperture_mode='psf',prism_smoothing_um=smooth)
  mode='curved';reason=None
  if extracted['status']!='ok':
   mode='fixed';reason=extracted.get('reason')
   extracted=extract_source_s2d(source,OUT/'extractions',clip_nan=int(m.get('clip_nan',5)),**extraction_options,aperture_mode='fixed',prism_smoothing_um=smooth)
   if extracted['status']!='ok':
    return dict(rank=row['rank'],input=row['input'],trace_sig2=row['sig'],status='skipped',reason='No supported aperture: '+str([reason,extracted.get('reason')]),cal_preparation=prepared,visit_screening=row['visit_screening'])
   infile=extracted['output']
  else:infile=extracted['output']
  correction=read_metadata(infile)
  from nirspec_ninja.fixed_slit.redshift import screen_spectrum
  screen_reason=screen_spectrum(correction,min_significance=minimum)
  if screen_reason:
   return dict(rank=row['rank'],input=row['input'],trace_sig2=row['sig'],corrected_trace_sig2=float(correction['trace_sig2']),status='skipped',reason=screen_reason,extraction=infile,extraction_png=str(Path(infile).with_suffix('.png')),extraction_mode=mode,background_guard=extracted['background_guard'],background_smoothing_um=smooth,nod_artifacts=extracted.get('nod_artifacts',dict(status='disabled')),cal_preparation=prepared,visit_screening=row['visit_screening'])
  review=make_source_review(infile,OUT,MODELS,PROVENANCE,s2d=source,min_significance=minimum,aligned_2d=True,mask_nod_artifacts=False)
  if review['status']!='ok':raise ValueError(str(review))
  png=Path(review['png']);d=json.loads(png.with_suffix('.json').read_text());d['cal_preparation']=prepared;d['visit_screening']=row['visit_screening'];d['background_guard']=extracted['background_guard'];d['nod_artifacts']=extracted.get('nod_artifacts',dict(status='disabled'));png.with_suffix('.json').write_text(json.dumps(d,indent=2,allow_nan=False))
  return dict(rank=row['rank'],input=row['input'],trace_sig2=row['sig'],status='ok',png=str(png),assessment=d['assessment'],galaxy_fit_z=d['fits']['Galaxy']['best']['z'],extraction_mode=mode,aperture_note=reason,extraction=infile,background_guard=extracted['background_guard'],background_smoothing_um=smooth,nod_artifacts=extracted.get('nod_artifacts',dict(status='disabled')),cal_preparation=prepared,visit_screening=row['visit_screening'])
 except Exception as exc:return dict(rank=row['rank'],input=row['input'],trace_sig2=row['sig'],status='failed',reason=f'{type(exc).__name__}: {exc}',traceback=traceback.format_exc())


def rerun_selected(selection_file,output_dir,ranks=None,workers=3,cal_dir=None,min_significance=20.):
 """Rerun all selected rows or a rank subset; keep other current results."""
 import shutil
 selection_file=Path(selection_file).expanduser().resolve()
 output=Path(output_dir).expanduser().resolve()
 if not isinstance(workers,int) or isinstance(workers,bool) or workers<1:
  raise ValueError('workers must be a positive integer')
 if not math.isfinite(min_significance) or min_significance<0:raise ValueError('Minimum significance must be finite and nonnegative')
 settings=output/'assessment_settings.json'
 configuration=dict(min_significance=min_significance)
 if settings.exists() and json.loads(settings.read_text())!=configuration:raise ValueError('Assessment threshold differs; use a fresh output directory')
 rows=json.loads(selection_file.read_text())
 selected_ranks={r['rank'] for r in rows}
 if len(selected_ranks)!=len(rows):raise ValueError('Selection contains duplicate ranks')
 if ranks is not None and not set(ranks)<=selected_ranks:
  raise ValueError('Requested ranks are absent from the selection')
 output.mkdir(parents=True,exist_ok=True)
 # Snapshot choices and screening for a self-contained report; never replace edits.
 snapshots=[(selection_file,output/'selected_inputs.json')]
 for name in ('screening_ledger.csv','screening_ledger.json','screening_policy.json','assessment_inputs.json'):
  source=selection_file.parent/name
  if source.is_file():snapshots.append((source,output/name))
 for source,dest in snapshots:
  if dest.exists() and source.read_bytes()!=dest.read_bytes():
   raise ValueError(f'Existing assessment selection/screening differs: {dest}; choose a new output directory')
 for source,dest in snapshots:
  if not dest.exists():shutil.copy2(source,dest)
 cal_dir=Path(cal_dir).expanduser().resolve() if cal_dir else None
 summary=output/'run_summary.json'
 results={r['rank']:r for r in json.loads(summary.read_text())} if summary.exists() else {}
 settings.write_text(json.dumps(configuration,indent=2)+'\n')
 pending=[dict(r,min_significance=min_significance) for r in rows if ranks is None or r['rank'] in ranks]
 with ProcessPoolExecutor(max_workers=workers,mp_context=mp.get_context('spawn'),initializer=initialize,initargs=(str(output),str(cal_dir) if cal_dir else None)) as pool:
  for future in as_completed([pool.submit(process,row) for row in pending]):
   result=future.result();results[result['rank']]=result
   current=sorted(results.values(),key=lambda r:r['rank'])
   summary.write_text(json.dumps(current,indent=2)+'\n')
   write_assessment(current,output,total=len(rows))
   print(f"Rank {result['rank']}: {result['status']} {result.get('reason','')}",flush=True)
 return list(results.values())


def main():
 """CLI used by the notebook in a separate process, outside its stage pools."""
 import argparse,sys
 parser=argparse.ArgumentParser(description='Rerun selected PRISM sources from CALs and write ASSESSMENT.md.')
 parser.add_argument('selection',type=Path,help='Existing selected_inputs.json; never edited')
 parser.add_argument('--output',type=Path,required=True)
 parser.add_argument('--cal-dir',type=Path,help='Original CAL directory; otherwise pair beside each S2D')
 parser.add_argument('--ranks',help='Comma-separated original ranks; omit for the full selection')
 parser.add_argument('--workers',type=int,default=3)
 parser.add_argument('--min-significance',type=float,default=20.,help='Corrected trace significance must exceed this value')
 parser.add_argument('--grizli-path',type=Path,default=Path.home()/'AI_experiments/References_and_Tools/grizli')
 args=parser.parse_args()
 sys.path.insert(0,str(args.grizli_path.expanduser().resolve()))
 ranks=None if args.ranks is None else {int(v) for v in args.ranks.split(',')}
 results=rerun_selected(args.selection,args.output,ranks,args.workers,cal_dir=args.cal_dir,min_significance=args.min_significance)
 from collections import Counter
 print('Assessment:',dict(Counter(r['status'] for r in results)),flush=True)
 print('Report:',args.output.expanduser().resolve()/'ASSESSMENT.md',flush=True)
 return int(any(r['status']=='failed' for r in results))


if __name__=='__main__':raise SystemExit(main())
