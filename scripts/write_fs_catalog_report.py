#!/usr/bin/env python3
"""Write a concise discrete-source catalog assessment and skipped-reason key."""
from pathlib import Path
import argparse,collections,csv,json,math,os,re
import pandas as pd
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path

REASONS={
 'A':'No across-slit-position combine passes the source-detection threshold.',
 'B':'A significant trace is present, but no positive continuum anchor is supported.',
 'C':'No across-slit-position combine places the inferred source safely inside the slit.',
 'D':'Too few usable source/background rows for the current extraction.',
 'E':'No wavelength columns have a complete usable aperture and background under the attempted method.',
 'F':'Trace significance falls below the extraction threshold.',
 'G':'Edge exclusions and the position constraint leave no allowed source center.',
 'H':'Human judged the source too far outside the slit to attempt fitting.',
 'I':'The PSF-dependent aperture width is unconstrained or reaches a fitting boundary.',
 'J':'Secondary corrected trace_sig2 does not exceed 8.',
 'K':'Secondary corrected trace_sig2 is unavailable.',
 'L':'Human marked the fitted spectrum Skipped.'}


def skip_codes(row,notes=''):
 reason=row.get('reason','');codes=[]
 if 'no supported source within a transverse group' in reason:
  data=json.loads(Path(row['cal_preparation']['manifest']).read_text())
  if data.get('status')=='no_source_anchor':
   threshold=row['cal_preparation']['provenance']['settings']['threshold']
   significant=any((g.get('trace',{}).get('significance') or 0)>threshold for g in data['groups'])
   codes.append('B' if significant else 'A')
  else:
   assert not any(g.get('coverage')=='inside' and (g.get('brightness') or 0)>0 for g in data['groups'])
   codes.append('C')
 if 'insufficient source or background rows' in reason or 'insufficient PSF coverage or background rows' in reason:codes.append('D')
 if 'no complete aperture columns with usable background' in reason:codes.append('E')
 if 'significance does not exceed threshold' in reason:codes.append('F')
 if 'allowed_source_center_rows permits no source centers' in reason:codes.append('G')
 if 'too far outside' in notes.lower():codes.append('H')
 if 'non-boundary spatial-width fit' in reason:codes.append('I')
 if not codes:raise ValueError(f'Unmapped skip: {reason}')
 return sorted(set(codes))


def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('catalog',type=Path);args=parser.parse_args();p=args.catalog.resolve();rows=json.loads((metadata_path(p,'run_summary.json')).read_text());byid={Path(r['input']).stem:r for r in rows};table=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv');dec=json.loads((metadata_path(p,'human_review_decisions.json')).read_text())['decisions'];counts=table.human_review.value_counts().to_dict();code_counts=collections.Counter();mapping={}
 for entry in table[table.human_review=='skipped'].to_dict('records'):
  r=byid[entry['source_product_id']];codes=(['L'] if r['status']=='ok' else [('J' if r.get('trace_sig2') is not None else 'K')] if r.get('origin_batch')=='secondary_20261202' else skip_codes(r,dec[entry['source_product_id']].get('notes','')));mapping[entry['source_product_id']]=codes;code_counts.update(codes)
 with (p/'reports/skipped_reason_codes.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['source_product_id','codes']);w.writeheader();w.writerows(dict(source_product_id=k,codes=', '.join(v)) for k,v in mapping.items())
 (metadata_path(p,'skip_reason_key.json')).write_text(json.dumps({k:dict(reason=v,count=code_counts[k]) for k,v in REASONS.items()},indent=2)+'\n')
 stats=json.loads((metadata_path(p,'statistics.json')).read_text());stats['skip_reason_counts']=dict(sorted(code_counts.items()));(metadata_path(p,'statistics.json')).write_text(json.dumps(stats,indent=2)+'\n')
 overrides_path=metadata_path(p,'source_background_overrides.json')
 overrides=json.loads(overrides_path.read_text()) if overrides_path.exists() else {}
 partial_ids=set()
 for ident,r in byid.items():
  partial=bool(r.get('background_guard',{}).get('partial_aperture') or overrides.get(ident,{}).get('allow_partial_aperture'))
  if r.get('extraction'):
   side=Path(r['extraction']).with_name(Path(r['extraction']).stem+'_background.json')
   if side.exists():partial=partial or bool(json.loads(side.read_text()).get('partial_aperture'))
  if partial:partial_ids.add(ident)
 background_records=[]
 for ident,r in byid.items():
  bg=r.get('background_guard',{});side=None
  if r.get('extraction'):
   side=Path(r['extraction']).with_name(Path(r['extraction']).stem+'_background.json')
   if side.exists():bg=json.loads(side.read_text())
  selected=bg.get('background_rows',overrides.get(ident,{}).get('background_row_indices'))
  background_records.append(dict(source_product_id=ident,partial_aperture=ident in partial_ids,background_rows_zero_based=json.dumps(selected) if selected is not None else '',background_sidecar=str(side.relative_to(p)) if side and side.exists() else '',override_record=ident if ident in overrides else ''))
 pd.DataFrame(background_records).to_csv(p/'reports/background_rows.csv',index=False)
 redshift_path=metadata_path(p,'redshift_review_decisions.json')
 redshift_decisions=json.loads(redshift_path.read_text())['decisions'] if redshift_path.exists() else {}
 def render(base,skipped_only=False):
  def link(path):return os.path.relpath(p/path,base).replace(os.sep,'/')
  lines=['# FS_prism_sources_v1.0','',
   'This report presents spectra of discrete sources found in JWST NIRSpec fixed-slit PRISM observations. The spectra were extracted for source science, separately from the diffuse-sky measurements for which these observations were originally reduced.','',
   'Exposures were grouped by horizontal nod position (position across the slit), so that exposures with different source coverage were not averaged together. Detector artifacts were masked, sky emission was estimated from spatial rows away from the source, and a one-dimensional spectrum was extracted from the source trace. When several traces overlapped in a slit, their light and the sky were fitted together to extract the additional sources.','',
   'Selection required the trace-significance diagnostic `trace_sig2 >8` and exposure time ≥500 s, both for the fixed-slit spectrum at the selected horizontal nod position. The first extraction batch used a stricter trace cut of >10. The initial screening statistic combined horizontal nod positions and could overestimate the evidence for a source in any one position; selection was therefore checked again on the data used for extraction.','',
   f"The quality of each spectrum was inspected by Jane Rigby in late Nov, early Dec 2026. **{counts['good']} spectra are rated Good and {counts['bad']} Bad.** Good means a usable source spectrum; it does not establish a secure redshift or spectral classification. Galaxy, star, and cool-dwarf templates were fitted to help interpret the spectra. The listed family and galaxy redshift (`z_gal`) are provisional, and the notes identify cases where the redshift is doubtful. The same astronomical source may appear in more than one observation.",'',
   f"**Partial aperture** is True for {len(partial_ids)} spectra whose extraction uses only the available part of the source aperture, for example when the source extends beyond the slit edge or some spatial pixels are unusable. These spectra were inspected and accepted using the measured light; no correction was made for light outside the slit or missing from the aperture. Additional overlapping sources were extracted using fitted spatial profiles, rather than the aperture used for the main sources. Neither method includes a slit-loss correction, and the flux conventions should be considered when comparing sources.",'',
   f"The {counts['skipped']} sources without an accepted extraction, along with {stats.get('excluded_significance',0)} candidates that failed the significance cut, are listed in [Skipped.md]({link(Path('Skipped.md'))}). Observations with known exposure below 500 s are excluded from both reports. An unknown exposure does not qualify a source for the Good sample.",'',
   f"[Interactive review]({link(Path('REVIEW.html'))}) · [Catalog CSV]({link(Path('reports/FS_prism_sources_v1.0.csv'))}) · [Spectral measurements]({link(Path('reports/good_source_spectral_metrics.csv'))}) · [Background-row selections]({link(Path('reports/background_rows.csv'))}) · [Methods]({link(Path('METHODS.md'))}) · [Known limitations]({link(Path('reports/KNOWN_ISSUES.md'))})",'']
  lines += ['**Believable redshift** is a separate human judgment: True = believable, False = not believable, blank = not reviewed, N/A = a star or cool dwarf. Spectrum-quality ratings do not imply a reviewed redshift. Earlier explicit redshift doubts and subsequent redshift reviews are recorded separately from spectrum-quality ratings; blank entries await redshift review. [Review redshifts]('+link(Path('redshift_review/review.html'))+').','']
  def number(v,fmt):return '—' if v is None or pd.isna(v) else format(float(v),fmt)
  def cell(v):return '—' if v is None or pd.isna(v) or not str(v).strip() else str(v).replace('|','/').replace('\n',' ')
  if skipped_only:lines=[]
  statuses=[('skipped','Skipped spectra')] if skipped_only else [('good','Good spectra'),('bad','Bad spectra'),('unreviewed','Pending review')]
  for status,title in statuses:
   if counts.get(status,0)==0:continue
   lines += [f'## {title} ({counts.get(status,0)})','','| Source | Fit sig2 | texp (s) | Family | z_gal | Believable redshift | Partial aperture | Notes / reasons | Products |','|---|---:|---:|---|---:|---|---|---|---|']
   subset=table[table.human_review==status].sort_values(['galaxy_fit_z','source'],na_position='last')
   for entry in subset.to_dict('records'):
    r=byid[entry['source_product_id']];note=entry.get('human_notes')
    if status=='skipped':note=', '.join(mapping[entry['source_product_id']])
    elif pd.isna(note) and entry['processing_status']!='ok':note='Extraction unavailable'
    if isinstance(note,str):
     parts=[v.strip() for v in note.split(';')]
     note='; '.join(v for v in parts if not any(term in v.lower() for term in ['background',' rows','row recovery','partial aperture']))
     if 'redshift' in str(entry.get('human_notes','')).lower() and 'redshift' not in note.lower():note=(note+'; redshift doubtful').strip('; ')
    links=[]
    for field,label in [('review_png','Review'),('extraction_png','Extract'),('background_png','Background'),('spectrum_1d','1D'),('spectrum_2d','2D')]:
     value=entry.get(field)
     if isinstance(value,str) and value:links.append(f'[{label}]({link(Path(value))})')
    lines.append('| '+' | '.join([entry['source'],number(entry['corrected_trace_sig2'],'.3g'),number(entry['selected_nod_exposure_s'],'.0f'),cell(entry['best_family']),number(entry['galaxy_fit_z'],'.4f'),('N/A' if entry.get('best_family') in ('Star','Cool dwarf') else '' if redshift_decisions.get(entry['source_product_id'],{}).get('believable_redshift') is None else str(redshift_decisions[entry['source_product_id']]['believable_redshift'])),str(entry['source_product_id'] in partial_ids),cell(note),' · '.join(links) or 'Unavailable'])+' |')
   lines.append('')
  if skipped_only:return '\n'.join(lines)+'\n'
  return '\n'.join(lines)+'\n'
 excluded_codes=p/'excluded_significance/reason_codes.csv'
 all_counts=code_counts.copy()
 if excluded_codes.exists():
  for value in pd.read_csv(excluded_codes).codes:all_counts.update(value.split(', '))
 skipped=p/'Skipped.md'
 text=skipped.read_text().split('\n## Skip-code definitions')[0].split('\n## Skipped spectra')[0]
 key=['','## Skip-code definitions','','Counts include retained Skipped entries and the separate significance exclusions. Codes can overlap.','','| Code | Reason | Entries |','|---|---|---:|']
 for code,reason in REASONS.items():key.append(f'| {code} | {reason} | {all_counts[code]} |')
 skipped.write_text(text.rstrip()+'\n\n'+render(p,skipped_only=True)+'\n'+'\n'.join(key)+'\n')
 (p/'reports/FS_prism_sources_v1.0.md').write_text(render(p/'reports'));(p/'ASSESSMENT.md').write_text(render(p))
 (p/'README.md').write_text(Path(__file__).with_name('fs_catalog_readme.md').read_text().format(good=counts.get('good',0),bad=counts.get('bad',0),skipped=counts.get('skipped',0)))
 print('Wrote concise assessments; skip-code counts:',dict(code_counts),flush=True)

if __name__=='__main__':main()
