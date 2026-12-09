#!/usr/bin/env python3
"""Freeze and organize the human-reviewed main and pilot fixed-slit samples.

Copies and checks all products before relocating original spectra/PNGs with
backward-compatible symlinks. No FITS/CSV spectral values or headers are edited.
"""
import argparse
import collections
import copy
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import sys
import zipfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import pandas as pd
from astropy.io import fits
from nirspec_ninja.fixed_slit.redshift import read_metadata
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review,review_data


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def label(source):
    m=re.match(r'(\d{4}-\d{2}-\d{2})_VID(\d{11})_(s\d+[ab]\d)_',Path(source).name)
    if not m:raise ValueError(source)
    return f'{m[1]}_V{m[2]}_{m[3].upper()}'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--main',type=Path,required=True)
    parser.add_argument('--pilot',type=Path,required=True)
    parser.add_argument('--main-metrics',type=Path,required=True)
    parser.add_argument('--pilot-metrics',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();out=args.output.absolute();out.mkdir(exist_ok=False)
    (out/'BUILD_IN_PROGRESS').write_text('Products must pass verification before original locations are replaced by compatibility links.\n')
    relocations={};copies=[];rows=[];selection=[];decisions={};catalog=[];merged_metrics=[];batch_counts={};external_cals=[]
    provenance=out/'provenance';provenance.mkdir()
    def place(source,relative,relocate=False):
        source=Path(source);canonical=source.resolve(strict=True);target=out/relative
        target.parent.mkdir(parents=True,exist_ok=True)
        if target.exists():
            if sha(target)!=sha(canonical):raise ValueError(f'Conflicting product: {target}')
        else:shutil.copy2(canonical,target)
        digest=sha(canonical)
        if sha(target)!=digest:raise RuntimeError(f'Copy mismatch: {source}')
        copies.append(dict(original=str(source),canonical_original=str(canonical),catalog_path=str(relative),sha256=digest))
        if relocate:
            prior=relocations.get(str(canonical))
            if prior and prior['target']!=str(target):raise ValueError(f'Conflicting relocation: {canonical}')
            relocations[str(canonical)]=dict(target=str(target),sha256=digest)
        return target
    for batch,parent,metrics_dir in [('main',args.main,args.main_metrics),('pilot',args.pilot,args.pilot_metrics)]:
        parent=parent.resolve();original=json.loads((parent/'run_summary.json').read_text());review=json.loads((parent/'human_review_decisions.json').read_text());selected=json.loads((parent/'selected_inputs.json').read_text());by_id={Path(s['input']).stem:s for s in selected}
        ordered=sorted(original,key=lambda r:r['rank']);ids=[Path(r['input']).stem for r in ordered]
        assert review['dataset']==hashlib.sha256(json.dumps(ids).encode()).hexdigest()
        for f in list(parent.glob('*.json'))+list(parent.glob('*.csv'))+list(parent.glob('*.md')):
            place(f,Path('provenance')/batch/f.name)
        metric_table=pd.read_csv(metrics_dir/'good_source_spectral_metrics.csv');metric_by_id=metric_table.set_index('source').to_dict('index')
        for f in metrics_dir.rglob('*'):
            if f.is_file() and f.suffix in ('.json','.csv','.md') and 'before_priority_ew' not in f.parts:
                place(f,Path('provenance')/batch/'metrics'/f.relative_to(metrics_dir))
        batch_counts[batch]=collections.Counter()
        for original_row in ordered:
            row=copy.deepcopy(original_row);stem=Path(row['input']).stem;source_label=label(stem)
            if stem in decisions:raise ValueError(f'Duplicate source: {stem}')
            decision=copy.deepcopy(review['decisions'].get(stem,dict(status='unreviewed',notes='',masks=[])))
            status=decision['status'];assert status in ('good','bad','skipped'),(stem,status)
            batch_counts[batch][status]+=1;decisions[stem]=decision
            new_rank=len(rows)+1;row.update(original_rank=row['rank'],origin_batch=batch,rank=new_rank)
            candidate=place(row['input'],Path('provenance')/'selection_inputs'/Path(row['input']).name)
            row['original_selection_input']=row['input'];row['input']=str(candidate)
            item=copy.deepcopy(by_id[stem]);item.update(original_rank=item['rank'],origin_batch=batch,rank=new_rank,input=str(candidate));selection.append(item)
            meta=read_metadata(candidate);corrected=None;exposure=None;diagnostic=None
            s2d=row.get('cal_preparation',{}).get('s2d')
            if s2d:
                target2d=place(s2d,Path('2D_spectra')/status/Path(s2d).name,True)
                row['cal_preparation']['s2d']=str(target2d)
                with fits.open(target2d) as hdus:exposure=hdus['SCI'].header.get('XPOSURE',hdus[0].header.get('XPOSURE'))
                assert exposure is not None and float(exposure)>=400
                exposure=float(exposure)
            else:target2d=None
            if row.get('png'):
                old_png=Path(row['png']);diagnostic=json.loads(old_png.with_suffix('.json').read_text())
                assert sha(row['extraction'])==diagnostic['input_sha256']==sha(diagnostic['input'])
                corrected=float(diagnostic['metadata']['trace_sig2']);meta=diagnostic['metadata']
            else:old_png=None
            target1d=None;extract_png=None
            if row.get('extraction'):
                source=Path(row['extraction']);target1d=place(source,Path('1D_spectra')/status/source.name,True)
                if diagnostic:
                    place(diagnostic['input'],target1d.relative_to(out),True)
                for suffix in ('_background.json','_aperture.json','_morphology.json'):
                    sidecar=source.with_name(source.stem+suffix)
                    if sidecar.exists():place(sidecar,Path('1D_spectra')/status/sidecar.name,True)
                if source.with_suffix('.png').exists():
                    extract_png=place(source.with_suffix('.png'),Path('PNGs')/status/'extraction'/source.with_suffix('.png').name,True)
                row.update(extraction=str(target1d),extraction_png=str(extract_png) if extract_png else None)
            target_review=None;skip_png=None
            if old_png:
                target_review=place(old_png,Path('PNGs')/status/'review'/old_png.name,True)
                place(old_png.with_suffix('.csv'),target_review.with_suffix('.csv').relative_to(out))
                place(old_png.with_suffix('.json'),Path('provenance')/batch/'original_fit_diagnostics'/old_png.with_suffix('.json').name)
                diagnostic.update(input=str(target1d),s2d=str(target2d))
                if 'cal_preparation' in diagnostic:diagnostic['cal_preparation']=row['cal_preparation']
                target_review.with_suffix('.json').write_text(json.dumps(diagnostic,indent=2,allow_nan=False)+'\n');row['png']=str(target_review)
            if row.get('skip_png'):
                skip_png=place(row['skip_png'],Path('PNGs')/status/'background'/Path(row['skip_png']).name,True);row['skip_png']=str(skip_png)
            for suffix in ('_fit_masks.json',):
                mask=parent/(stem+suffix)
                if mask.exists():place(mask,Path(mask.name))
            cal=row.get('cal_preparation',{}).get('provenance',{})
            if cal.get('cal'):external_cals.append(dict(source=source_label,path=cal['cal'],sha256=cal['cal_sha256']))
            def relative(path):return path.relative_to(out).as_posix() if path else ''
            entry=dict(source=source_label,source_product_id=stem,human_review=status,origin_batch=batch,original_rank=original_row['rank'],original_trace_sig2=original_row['trace_sig2'],corrected_trace_sig2=corrected,selected_nod_exposure_s=exposure,processing_status=row['status'],best_family=row.get('assessment',{}).get('best_family',''),galaxy_fit_z=row.get('galaxy_fit_z'),morphology=row.get('assessment',{}).get('morphology',''),ra_deg=meta.get('targ_ra'),dec_deg=meta.get('targ_dec'),human_notes=decision.get('notes',''),processing_reason=row.get('reason',''),spectrum_2d=relative(target2d),spectrum_1d=relative(target1d),review_png=relative(target_review),extraction_png=relative(extract_png),background_png=relative(skip_png))
            if status=='good':
                assert row['status']=='ok' and target1d and target2d and exposure>=400
                metric=copy.deepcopy(metric_by_id[source_label]);metric['source']=source_label;metric['input_csv']=str(target1d)
                check=metrics_dir/'line_checks'/(source_label+'.png')
                if check.exists():metric['line_diagnostic_png']=str(place(check,Path('PNGs')/'good'/'line_checks'/check.name,True))
                merged_metrics.append(metric)
                for key,value in metric.items():
                    if key not in entry and key not in ('input_csv','line_diagnostic_png'):entry[key]=value
            catalog.append(entry);rows.append(row)
    assert len(rows)==212 and collections.Counter(d['status'] for d in decisions.values())=={'good':134,'bad':30,'skipped':48}
    reports=out/'reports';reports.mkdir()
    table=pd.DataFrame(catalog)
    priority={'good':0,'skipped':1,'bad':2}
    table['_order']=table.human_review.map(priority);table=table.sort_values(['_order','galaxy_fit_z','source'],na_position='last').drop(columns='_order')
    table.to_csv(reports/'FS_prism_sources_v1.0.csv',index=False)
    for status in ['good','bad','skipped']:table[table.human_review==status].to_csv(reports/f'{status}_sources.csv',index=False)
    pd.DataFrame(merged_metrics).to_csv(reports/'good_source_spectral_metrics.csv',index=False)
    for name,value in [('run_summary.json',rows),('selected_inputs.json',selection),('human_review_decisions.json',dict(schema_version=1,dataset=hashlib.sha256(json.dumps([Path(r['input']).stem for r in rows]).encode()).hexdigest(),decisions=decisions)),('sample_policy.json',dict(name='FS_prism_sources_v1.0',minimum_original_trace_sig2=8,original_trace_comparison='>=',minimum_selected_nod_exposure_s=400,exposure_keyword='SCI.XPOSURE',exposure_comparison='>=',missing_exposure_policy='Unknown exposure retained only in unavailable/non-Good audit entries; never assigned zero',main_corrected_trace_cut_exclusive=10,pilot_corrected_trace_cut_exclusive=8))]:
        (out/name).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    # Preserve source-specific scientific overrides across the merged dataset.
    for filename in ['source_background_overrides.json','line_measurement_overrides.json']:
        merged={}
        for parent in [args.main,args.pilot]:
            if (parent/filename).exists():merged.update(json.loads((parent/filename).read_text()))
        if merged:(out/filename).write_text(json.dumps(merged,indent=2)+'\n')
    write_html_review(out)
    data=review_data(out)
    for source in data['sources']:
        for key in ('png','extraction'):
            if source[key]:assert (out/source[key]).is_file(),source[key]
    # The report groups human ratings, while retaining independent processing state.
    report=['# FS_prism_sources_v1.0','','Human-reviewed JWST/NIRSpec fixed-slit PRISM source products, assembled 2026-12-01. This catalog merges the main sample and lower-significance pilot without changing extracted spectral values or human decisions. Source products are date/visit/slit observations, not deduplicated astrophysical objects.','',
      '**Human review is complete for reviewable extractions selected down to original trace_sig2 ≥8, with selected-nod exposure texp ≥400 s (inclusive, not >400 s).** Skipped sources could not be spectrally evaluated. All Good spectra have measured selected-nod exposure ≥400 s; 28 unavailable audit entries have no selected group and unknown exposure.','',
      '| Component | Good | Bad | Skipped | Total |','|---|---:|---:|---:|---:|','| Main, original trace_sig2 ≥10 | 121 | 19 | 31 | 171 |','| Pilot, 8 ≤ original trace_sig2 <10 | 13 | 11 | 17 | 41 |','| Merged | **134** | **30** | **48** | **212** |','',
      'There are 160 successful spectral assessments and 52 processing skips, with no failures. Four processing skips were explicitly rated Bad by the human; human ratings and processing status are separate. The science sample is the 134 Good entries. Bad and Skipped entries are retained for provenance and possible future recovery. No Unreviewed or Mask requested entries remain.','',
      '[Interactive review](../REVIEW.html) · [Full catalog CSV](FS_prism_sources_v1.0.csv) · [Good CSV](good_sources.csv) · [Bad CSV](bad_sources.csv) · [Skipped CSV](skipped_sources.csv) · [Good-source measurements](good_source_spectral_metrics.csv)','',
      '## How the sample was made','',
      '1. Select cached discrete fixed-slit PRISM source products using their original trace_sig2. The main sample reached ≥10; the pilot scanned all cached products with 8 ≤ trace_sig2 <10. This detection statistic is not the wavelength-bin S/N. No sources originally selected below 8 were human-reviewed.','2. Apply the frozen visit/glow policy: hand-vetted bad visits, additional rejected visits, Neptune visit prefix V1249, median glow score >10, and vetted confirmed/weak glow. The pilot contained 60 original candidates, 15 screened out, leaving 45 for reprocessing. Full policies and available ledgers are under provenance/main and provenance/pilot.','3. Build selected nod-aware 2D source products from the cached CAL files. Group transverse positions with tolerance 0.03 arcsec; minimum group fraction 0.25; use the best supported group. CAL artifact detection precedes resampling, with exact parameters, hashes and software versions retained per source. Groups with insufficient nod evidence skip detector rejection. The separate post-extraction nod-artifact masking is disabled.','4. Extract an approximately 84%-enclosed Gaussian/PSF source aperture, using the curved aperture when supported and a fixed fallback otherwise. Background excludes the widest 3-sigma source envelope, uses inverse-variance weighting and 0.5 µm smoothing, with the 3.15–3.45 µm sky interval protected. Preserve per-source background/aperture sidecars. No slit-loss correction is applied; columns and flux units are unchanged.','5. Require corrected, re-extracted trace significance >10 for the main sample and >8 for the pilot. Earlier reused main diagnostics may retain their original higher fit threshold. Original selection significance and corrected significance are distinct catalog columns. A pilot product can rise above corrected significance 10 and remain in its original 8–10 selection bin.','6. Retain measured selected-nod SCI.XPOSURE ≥400 s; remove measured exposures below 400 s. Six main and four pilot entries were removed, ten in total. Exposure is not a visit total or a substitute from EFFEXPTM. Missing selected groups have unknown exposure and remain unavailable audit entries. Their absence is not evidence of short exposure.','7. Fit provisional Galaxy, Star and Cool dwarf templates and inspect extraction/background, 2D structure and 1D spectra by human review. Galaxy fits use nonnegative Grizli FSPS continuum mixtures and line complexes with the point-source PRISM LSF, z=0–12 and dlog(1+z)=0.002. Apply default 1.03–1.14 and 3.15–3.45 µm fit exclusions plus all human mask requests; refit affected spectra. Latest pilot export is fs_review_decisions (14).json; the main decisions were imported through export 9.','8. Merge by full source-product identity; verify no overlap between the main and pilot IDs. Preserve original batch/rank in the catalog, and assign unique merged ranks only for review navigation. Preserve original source IDs, human notes, masks and scientific overrides.','',
      '## Human corrections and interpretation','',
      '- For 2023-11-14_V02028001002_S200A2, the human identified a contaminating source near the sky region. The upper background boundary was lowered by eight pixels: zero-based inclusive rows 7–29 became 7–21. The spectrum and fits were recomputed and explicitly confirmed Good. The persistent override is in source_background_overrides.json.','- For 2023-05-05_V01181011001_S200A1, mask 5.2–5.3 µm (edge artifact), refit, then human-rated Bad for low S/N. The applied mask remains preserved.','- For 2025-01-05_V06368027001_S400A1 (former rank 157), the automatic emission feature was rejected by the human. Its line flux and EW remain suppressed by line_measurement_overrides.json; spectrum and Good rating are retained.','- 2026-01-28_V05105011002_S1600A1 is Good with an explicit human warning that the fitted redshift is not believed. Good is a spectrum-quality rating, not redshift confirmation. All fitted redshifts, family preferences and spatial classifications remain provisional.','',
      '## Measurements and files','',
      'Good-source measurements cover all 134 Good spectra. Median fν uses finite bins over the full observed 2.5–3.5 µm band and is stored only in µJy. The brightest-line flux is an independent blind observed-feature measurement in erg s⁻¹ cm⁻², with a local quadratic continuum, bin-integrated Gaussian, formal S/N ≥5, two-sided peak and ≥95% usable profile coverage. Widths span 1–3 times the point-source LSF. Broad continuum structure can mimic a line; inspect quality flags.','',
      'Rough rest EW follows Hα blend → combined [O III]+Hβ → another named detected line, requiring usable coverage and formal S/N ≥5. It uses the local continuum and provisional galaxy redshift. Hα may include unresolved [N II]; [O III]5008/4960 is fixed to 2.98 for the complex. Feature identity, rest/observed component wavelengths, flux, continuum and flags are saved; no EW is reported for nonpositive continuum. EW₀ = (Fline/fλ) × 10⁴/(1+z_gal) Å with fλ per µm. These are exploratory measurements without a calibrated blind-search false-positive probability or EW uncertainty.','',
      '- `../2D_spectra/{good,bad,skipped}/`: 184 selected nod-aware FITS source products, including ERR/DQ and their original headers. No selected 2D exists for the remaining 28 entries.','- `../1D_spectra/{good,bad,skipped}/`: 160 extracted CSV spectra with original metadata headers, column order, flux values and units, plus original background/aperture/morphology sidecars.','- `../PNGs/{good,bad,skipped}/`: review, extraction, available skipped-background and Good-source line-check PNGs. Review CSV/JSON fit diagnostics sit alongside the review PNGs; only catalog-copy paths are remapped. Original diagnostics are preserved under provenance.','- `../provenance/`: frozen parent selections, decisions, settings, policies, masks, original fit diagnostics, original candidate-selection spectra, measurement records and source-code archive. This report and the machine-readable catalogs are in reports/.','',
      'Spectra and PNGs were verified byte-for-byte before relocation. Old product locations now contain compatibility symlinks to this catalog, so previous reports remain usable. Do not remove those links while earlier assessments are needed. All data referenced by this catalog\'s review and source tables live within this directory. Raw CAL inputs, additional nod cache products and stellar/template libraries remain external reprocessing dependencies; their original paths and saved hashes are retained, so this is not a full raw-data archive.','',
      '## Reproduction','',
      'The catalog builder and source code are archived in provenance/source_code.zip. From the repository and the recorded JWST Python environment, rerun scripts/build_fs_prism_catalog.py with the two parent assessment paths, their metrics directories and a fresh --output path. The exact invocation is saved in provenance/build_command.json. Do not overwrite a released catalog; create a new version for scientific changes.','',
      'For exact recovery of the released spectra, verify reports/checksums.json. The manifest includes every released regular file except itself and the transient build marker. Existing FITS/CSV contents were preserved; the original input headers can retain historical paths. Deliberate re-extraction instead requires the recorded cached CALs, software/template dependencies, batch-specific significance thresholds, masks and background overrides. Reapply the selected-nod exposure cut and restore human decisions by source identity; never infer ratings from fits. Exact old code hashes are recorded per product and can differ from the current archived builder.','',
      'The main sample\'s manual strong/other emission groups are preserved under provenance/main; no unreviewed group assignments have been invented for the 13 pilot Good spectra. Any future grouped overview plot must explicitly extend those assignments.','']
    def cell(value):
        if value is None or (isinstance(value,float) and math.isnan(value)):return '—'
        return str(value).replace('|','/').replace('\n',' ')
    for status,title in [('good','Good spectra — science sample'),('bad','Bad spectra — excluded'),('skipped','Skipped spectra — unavailable for spectral review')]:
        report.extend([f'## {title}','','| Source | Original sig2 | Corrected sig2 | Selected-nod texp (s) | Preferred family | z_gal | Processing | Notes / reason | Products |','|---|---:|---:|---:|---|---:|---|---|---|'])
        for entry in table[table.human_review==status].to_dict('records'):
            links=[]
            for field,display in [('review_png','Review'),('extraction_png','Extract'),('background_png','2D/background'),('spectrum_1d','1D'),('spectrum_2d','2D')]:
                value=entry[field]
                if isinstance(value,str) and value:links.append(f'[{display}](../{value})')
            def number(key,fmt):
                value=entry[key]
                return '—' if value is None or pd.isna(value) else format(float(value),fmt)
            note='; '.join(str(entry[k]) for k in ['human_notes','processing_reason'] if isinstance(entry[k],str) and entry[k]) or '—'
            report.append('| '+' | '.join([entry['source'],number('original_trace_sig2','.3f'),number('corrected_trace_sig2','.3f'),number('selected_nod_exposure_s','.1f'),cell(entry['best_family']) or '—',number('galaxy_fit_z','.4f'),entry['processing_status'],cell(note),' · '.join(links) or 'Unavailable'])+' |')
        report.append('')
    (reports/'FS_prism_sources_v1.0.md').write_text('\n'.join(report)+'\n')
    (out/'README.md').write_text('# FS_prism_sources_v1.0\n\n134 Good science spectra; 30 Bad and 48 Skipped audit entries.\nOriginal trace_sig2 ≥8; selected-nod exposure ≥400 s, inclusive.\n\n[Sample report and source tables](reports/FS_prism_sources_v1.0.md) · [Interactive review](REVIEW.html) · [Catalog CSV](reports/FS_prism_sources_v1.0.csv)\n')
    (out/'ASSESSMENT.md').write_text('# FS_prism_sources_v1.0 assessment\n\n[Open the merged sample report, with separate Good, Bad and Skipped tables](reports/FS_prism_sources_v1.0.md).\n')
    (provenance/'build_command.json').write_text(json.dumps(dict(python=sys.executable,argv=sys.argv),indent=2)+'\n')
    (provenance/'external_cal_inputs.json').write_text(json.dumps(external_cals,indent=2)+'\n')
    (provenance/'product_origin_manifest.json').write_text(json.dumps(copies,indent=2)+'\n')
    repo=Path(__file__).resolve().parents[1]
    with zipfile.ZipFile(provenance/'source_code.zip','w',zipfile.ZIP_DEFLATED) as archive:
        for folder in ['src','scripts','tests']:
            for f in (repo/folder).rglob('*'):
                if f.is_file() and (f.suffix in ('.py','.cjs','.html')):archive.write(f,f.relative_to(repo))
        for name in ['pyproject.toml','USER_PREFERENCES.md','FS_SAMPLE_CONTEXT.md']:
            if (repo/name).exists():archive.write(repo/name,name)
    # Preflight every relocation before changing any old path.
    for source,record in relocations.items():
        assert sha(source)==record['sha256']==sha(record['target'])
    (provenance/'relocation_manifest.json').write_text(json.dumps(relocations,indent=2)+'\n')
    for source,record in relocations.items():
        original=Path(source);temporary=original.with_name(original.name+'.catalog-link')
        if temporary.exists() or temporary.is_symlink():raise FileExistsError(temporary)
        temporary.symlink_to(record['target']);temporary.replace(original)
    for source,record in relocations.items():
        assert Path(source).is_symlink() and sha(source)==record['sha256']
    (out/'BUILD_IN_PROGRESS').unlink()
    checksums={str(f.relative_to(out)):sha(f) for f in out.rglob('*') if f.is_file() and f.name!='checksums.json'}
    (reports/'checksums.json').write_text(json.dumps(checksums,indent=2)+'\n')
    print(json.dumps(dict(output=str(out),human_ratings=dict(collections.Counter(d['status'] for d in decisions.values())),products_2d=len(list((out/'2D_spectra').rglob('*.fits'))),products_1d=len(list((out/'1D_spectra').rglob('*.csv'))),relocated_files=len(relocations),checksummed_files=len(checksums)),indent=2))


if __name__=='__main__':main()
