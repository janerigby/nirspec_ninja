#!/usr/bin/env python3
"""Replace audit-flagged automatic-sky spectra with frozen-aperture re-extractions.

Stage and validate every product before publishing. Keep all human decisions,
redshifts, masks, protected overrides, source apertures and S2Ds unchanged.
The old template fits remain explicitly identified as pre-revision references.
"""
from pathlib import Path
import argparse, copy, hashlib, json, shutil, warnings
from datetime import datetime,timezone
import numpy as np
import pandas as pd
from astropy.io import fits as fitsio
from scipy.special import ndtri
from nirspec_ninja.fixed_slit.redshift import read_metadata
from nirspec_ninja.fixed_slit.source_extraction import smooth_source_background, _save_extraction_plot
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum,read_spatial,plot_review
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask
from measure_good_fs_sources import measure_one
from measure_fs_priority_ews import update_priority_ews
from PIL import Image,ImageDraw,ImageFont
from matplotlib import font_manager


def label_reference_plot(path):
    image=Image.open(path).convert('RGB')
    labeled=Image.new('RGB',(image.width,image.height+48),'white')
    labeled.paste(image,(0,48))
    draw=ImageDraw.Draw(labeled)
    font=ImageFont.truetype(font_manager.findfont('DejaVu Sans'),24)
    draw.text((20,10),'Sky revised 2026-12-03 | Prior template fits and reviewed redshift retained',font=font,fill='#26394d')
    labeled.save(path)


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,v):
    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def sky(data,error,good,rows):
    m=good&np.isin(np.arange(len(data)),rows)[:,None]
    iv=np.zeros_like(error);np.divide(1.,error**2,out=iv,where=m)
    sw=iv.sum(axis=0);count=m.sum(axis=0)
    raw=np.divide((np.where(m,data,0)*iv).sum(axis=0),sw,out=np.full(data.shape[1],np.nan),where=(count>=2)&(sw>0))
    return raw,sw,count


def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('release',type=Path);a.add_argument('audit',type=Path);a.add_argument('--stage',type=Path,required=True);a.add_argument('--apply',action='store_true');args=a.parse_args()
    p=args.release;stage=args.stage;stage.mkdir(parents=True,exist_ok=False)
    audit=pd.read_csv(args.audit/'sources.csv');selected=audit[audit.screen_flag==True]
    overrides=json.loads((p/'source_background_overrides.json').read_text());assert not set(selected.source_product_id)&set(overrides)
    rows=json.loads((p/'run_summary.json').read_text());lookup={Path(r['input']).stem:r for r in rows}
    protected=[p/'human_review_decisions.json',p/'redshift_review_decisions.json',p/'source_background_overrides.json',p/'line_measurement_overrides.json',*p.glob('*fit_masks.json'),*p.glob('1D_spectra/*/*fit_masks.json')]
    protected += [Path(r['extraction']) for r in rows if r.get('extraction') and Path(r['input']).stem in overrides]
    frozen={str(f):sha(f) for f in protected if f.is_file()}
    catalog=pd.read_csv(p/'reports/FS_prism_sources_v1.0.csv');metrics=pd.read_csv(p/'reports/good_source_spectral_metrics.csv')
    # Stage metadata inputs for the existing measurement tools; these copies are not published.
    for name in ['human_review_decisions.json','line_measurement_overrides.json','selected_inputs.json']:
        shutil.copy2(p/name,stage/name)
    publish=[];changes=[];metricrows=[];stagerows=[]
    def dest(f):
        q=stage/f.relative_to(p);q.parent.mkdir(parents=True,exist_ok=True);publish.append(f.relative_to(p));return q
    for _,entry in selected.iterrows():
        ident=entry.source_product_id;r=lookup[ident];f=Path(r['extraction']);old=pd.read_csv(f,comment='#');md=read_metadata(f)
        side=f.with_name(f.stem+'_background.json');bg=json.loads(side.read_text());oldrows=bg['background_rows']
        newrows=sorted(map(int,str(entry.trial_far_rows).split(',')));assert len(newrows)>=2 and set(newrows)<set(oldrows)
        assert oldrows==list(map(int,str(entry.sky_rows).split(','))),ident
        s2d=Path(r['cal_preparation']['s2d'])
        with fitsio.open(s2d) as h:
            sci=next(x for x in h if x.name=='SCI');v=sci.header.get('EXTVER',1)
            data=np.array(sci.data,float);error=np.array(h['ERR',v].data,float);wv=np.array(h['WAVELENGTH',v].data,float);dq=h['DQ',v].data if ('DQ',v) in h else None
            if ('WHT',v) in h:
                wht=h['WHT',v].data;data[~np.isfinite(wht)|(wht<=0)]=np.nan
        slit=SlitPixels(md['SLTNAME'],data,wv,error,dq);good,excluded=spatial_pixel_mask(slit,int(md['clip_nan']));good&=~excluded[:,None]
        rr=np.arange(len(data))[:,None];apfile=f.with_name(f.stem+'_aperture.json');geo=json.loads(apfile.read_text()) if apfile.exists() else None
        if geo:
            lo=np.asarray(geo['lower_rows'],float);hi=np.asarray(geo['upper_rows'],float);coverage=np.isfinite(lo)&np.isfinite(hi)
            aperture=np.where(coverage[None,:],np.maximum(0,np.minimum(rr+.5,hi)-np.maximum(rr-.5,lo)),0)
        else:
            half=bg['initial_radius_rows']/3*ndtri((1+float(md['enclosed_flux']))/2)
            lo=bg['initial_center_row']-half;hi=bg['initial_center_row']+half
            aperture=np.broadcast_to(np.maximum(0,np.minimum(rr+.5,hi)-np.maximum(rr-.5,lo)),data.shape)
        source=aperture>0;weights=aperture*good;total=weights.sum(axis=0);count=(good&source).sum(axis=0)
        assert np.array_equal(count,old.source_pixels.to_numpy()),ident
        factor=1e6*float(md['PIXAR_SR']);wave=old.wave.to_numpy(float)
        source_sum=(weights*np.where(good,data,0)).sum(axis=0);source_var=(weights**2*np.where(good,error**2,0)).sum(axis=0)
        rawold,swold,nold=sky(data,error,good,oldrows)
        oldbg=smooth_source_background(wave,rawold,'PRISM',float(bg['smoothing_um']))
        baseline=(source_sum-total*oldbg)*factor
        validold=np.isfinite(old.fnu.to_numpy())
        np.testing.assert_allclose(baseline[validold],old.fnu.to_numpy()[validold],rtol=2e-8,atol=1e-15,err_msg=ident)
        np.testing.assert_allclose(np.sqrt(source_var[validold]+total[validold]**2/swold[validold])*factor,old.fnu_err.to_numpy()[validold],rtol=2e-8,atol=1e-15)
        raw,sw,n=sky(data,error,good,newrows);newbg=smooth_source_background(wave,raw,'PRISM',float(bg['smoothing_um']))
        valid=(count==source.sum(axis=0))&(count>0)&(n>=2)&np.isfinite(newbg)&np.isfinite(wave)
        # No new wavelength coverage: preserve the original accepted-column mask.
        valid &= validold
        new=old.copy();new['background']=newbg;new['background_pixels']=n
        new['fnu']=np.where(valid,(source_sum-total*newbg)*factor,np.nan)
        new['fnu_err']=np.where(valid,np.sqrt(source_var+np.divide(total**2,sw,out=np.full_like(sw,np.nan),where=sw>0))*factor,np.nan)
        for col in ['fnu','fnu_err']:new[col.replace('fnu','fnu_extrapolated')]=new[col]/new.aperture_model_fraction
        q=dest(f);header=''.join(line for line in f.read_text().splitlines(keepends=True) if line.startswith('#'))
        with q.open('w') as handle:handle.write(header);new.to_csv(handle,index=False)
        revised=copy.deepcopy(bg);revised.update(background_rows=newrows,requested_background_rows=newrows,
            revision=dict(date='2026-12-03',reason='Audit-flagged sky proximity: remove five source-facing sky rows per side',previous_background_rows=oldrows,frozen_source_aperture=True))
        dump(dest(side),revised);r['background_guard'].update(background_rows=newrows,requested_background_rows=newrows)
        r['sky_revision']=revised['revision']
        if geo:
            geo['background_rows']=newrows;dump(dest(apfile),geo)
        new.attrs.update(raw_background=raw,smoothing_um=float(bg['smoothing_um']),protected_prism_feature=True,enclosed_flux=float(md['enclosed_flux']),native_unit='MJy/sr',non_flat_percent=float(md.get('non-flat',np.nan)))
        if geo:new.attrs['aperture_geometry']=geo
        trace=dict(center=bg['initial_center_row'],fwhm=bg['initial_radius_rows']/3*np.sqrt(8*np.log(2)),significance=float(md['trace_sig2']))
        png=Path(r['extraction_png']);_save_extraction_plot(dest(png),slit,trace,float(md['source_threshold']),float(np.nanmin(lo)),float(np.nanmax(hi)),good,excluded,np.isin(np.arange(len(data)),newrows),new,'Jy',bool(int(md['aperture_clipped'])))
        # Refresh the measured spectrum while retaining the reviewed template/redshift reference.
        review=Path(r['png']);d=json.loads(review.with_suffix('.json').read_text());models=pd.read_csv(review.with_suffix('.csv'))
        wavefit,flux,err,edges,usable=prepare_spectrum(new,tuple(map(tuple,d['fit_exclusions_um'])))
        np.testing.assert_allclose(wavefit,models.wave.to_numpy(),rtol=0,atol=1e-14)
        models['fnu']=flux;models['fnu_err']=err;models['usable']=usable;models.to_csv(dest(review.with_suffix('.csv')),index=False)
        fitrefs={}
        for name,result in d['fits'].items():
            ref=copy.deepcopy(result);ref['z']=np.asarray(ref['z'],float);ref['score']=np.asarray(ref['score'],float)
            if ref['best']:
                ref['best']['model']=models[name+'_model'].to_numpy(float);ref['best']['used']=models[name+'_used'].to_numpy(bool)
            fitrefs[name]=ref
        spatial=read_spatial(s2d,new,md,saved_extent=d['morphology'],mask_nod_artifacts=False);spatial['native_wave']=wave
        if geo:spatial['aperture']=geo
        plot_review(dest(review),wavefit,flux,err,usable,fitrefs,md,spatial,None,minimum_coverage=d['settings'].get('minimum_coverage',.5),fit_exclusions=tuple(map(tuple,d['fit_exclusions_um'])))
        label_reference_plot(stage/review.relative_to(p))
        d['sky_revision']=dict(**revised['revision'],previous_input_sha256=d['input_sha256'],template_fits='Retained pre-revision reference fits; no new redshift search or coefficient fit',human_reviews='Spectrum and redshift reviews remain valid by explicit user instruction')
        d['input_sha256']=sha(q);d['background_guard']=r['background_guard'];dump(dest(review.with_suffix('.json')),d)
        sr=copy.deepcopy(r);sr['extraction']=str(q);sr['png']=str(stage/review.relative_to(p));stagerows.append(sr)
        if entry.human_review=='good':
            for sub in ['measurements','line_checks']:(stage/'reports'/sub).mkdir(parents=True,exist_ok=True)
            decisions=json.loads((p/'human_review_decisions.json').read_text())['decisions'];ov=json.loads((p/'line_measurement_overrides.json').read_text())
            _,m=measure_one(sr,decisions[ident],stage/'reports',5.,ov.get(entry.source));metricrows.append(m)
        changes.append(dict(source=entry.source,source_product_id=ident,human_review=entry.human_review,old_rows=oldrows,new_rows=newrows,old_sha256=sha(f),new_sha256=sha(q),old_valid_bins=int(validold.sum()),new_valid_bins=int(valid.sum()),max_flux_change_uJy=float(np.nanmax(abs(new.fnu-old.fnu)))*1e6,median_error_ratio=float(np.nanmedian(new.fnu_err/old.fnu_err))))
        print('Staged',entry.source,flush=True)
    # Remeasure priority EWs at the same reviewed redshift, applying existing rejection overrides.
    dump(stage/'run_summary.json',stagerows);pd.DataFrame(metricrows).to_csv(stage/'reports/good_source_spectral_metrics.csv',index=False)
    update_priority_ews(stage,stage/'reports')
    updated=pd.read_csv(stage/'reports/good_source_spectral_metrics.csv')
    for _,m in updated.iterrows():
        source=m.source;mi=metrics.index[metrics.source==source];ci=catalog.index[catalog.source==source];assert len(mi)==len(ci)==1
        for key,value in m.items():
            if key=='input_csv':value=str(p/Path(value).relative_to(stage))
            if key=='line_diagnostic_png' and isinstance(value,str) and value:value=str(p/Path(value).relative_to(stage))
            if key in metrics:metrics.loc[mi[0],key]=value
            if key in catalog:catalog.loc[ci[0],key]=value
    for sub in ['measurements','line_checks']:
        for q in (stage/'reports'/sub).glob('*'):
            if q.suffix=='.json':
                d=json.loads(q.read_text());d['input_csv']=str(p/Path(d['input_csv']).relative_to(stage));dump(q,d)
            publish.append(q.relative_to(stage))
    metrics.to_csv(dest(p/'reports/good_source_spectral_metrics.csv'),index=False)
    catalog.to_csv(dest(p/'reports/FS_prism_sources_v1.0.csv'),index=False)
    for status in ['good','bad','skipped']:catalog[catalog.human_review==status].to_csv(dest(p/'reports'/f'{status}_sources.csv'),index=False)
    br=pd.read_csv(p/'reports/background_rows.csv')
    for change in changes:br.loc[br.source_product_id==change['source_product_id'],'background_rows_zero_based']=json.dumps(change['new_rows'])
    br.to_csv(dest(p/'reports/background_rows.csv'),index=False);dump(dest(p/'run_summary.json'),rows)
    methods=(p/'METHODS.md').read_text();methods=methods.replace('Re-fitting a source requires reviewing its new redshift again.','A new redshift fit normally requires review. For the background-only revision below, Jane explicitly retained the existing spectrum and redshift reviews; no new redshift fit was performed.')
    methods+='''\n## Sky-window revision — 2026-12-03\n\nA spatial/spectral audit compared the source-facing five sky rows on each side with the remaining distant rows. It flagged line-coincident near-minus-far excesses with formal S/N ≥3 at source features with S/N ≥5. These are provisional screening criteria: correlated resampling noise, continuum curvature, neighboring objects and detector structure can mimic source wings. The audit did not establish a contamination fraction for the full sample.\n\nAt Jane Rigby’s request, all 16 flagged automatic-window spectra (12 Good, four Bad) were re-extracted and replaced using the distant subsets: remove the five source-facing sky rows per side, retaining at least two rows overall. All 16 user-specified background overrides were preserved exactly. Source apertures, fractional pixel weights, selected S2Ds and detector masks, wavelength grids, fit masks, and Gaussian extrapolation fractions were held fixed. The original flux and uncertainty were reproduced from the saved aperture before changing each sky estimate. The revised extraction recomputes inverse-variance sky means, the existing 0.5 µm spline/3.15–3.45 µm unsmoothed treatment, integrated source flux and source-plus-sky statistical errors. No missing aperture light or slit loss is corrected. Existing accepted wavelength coverage was retained unless the revised sky lacks two usable pixels.\n\nThe five-row setback is a conservative targeted intervention, not a validated new global default or proof that the remaining sky is clean. It removes identified nearby contamination, with increased sky noise and unresolved sky-selection/resampling systematics. Original spectra and plots are retained in the dated sky_revision provenance backup. Exact old/new rows, hashes and flux/error changes are recorded in provenance/sky_revision_20261203/changes.json and reports/background_rows.csv.\n\nHuman spectrum-quality ratings, redshift judgments, adopted redshifts, source identities and selection were retained by explicit user instruction. There was no new redshift search or template-coefficient fit. Review PNGs and model CSVs show the revised measured spectrum with the prior reviewed template models; saved template scan scores and model coefficients remain pre-revision references, as explicitly recorded in each review JSON. Continuum, blind-feature and priority-EW measurements were recomputed for the 12 Good spectra using their existing fit masks and adopted redshifts, retaining human line-measurement rejections.\n\n'''
    methods+='| Source | Rating | Previous sky rows (zero-based) | Revised sky rows |\n|---|---|---|---|\n'
    for c in changes:methods+=f"| {c['source']} | {c['human_review']} | {c['old_rows']} | {c['new_rows']} |\n"
    dest(p/'METHODS.md').write_text(methods)
    note='\n\nOn 2026-12-03, 16 audit-flagged automatic sky windows were moved farther from their sources and spectra replaced; human spectrum/redshift reviews and all user sky overrides remain valid and unchanged. Review models remain the pre-revision reference fits. See [METHODS.md](../METHODS.md#sky-window-revision--2026-12-03) for exact scope and limitations.\n'
    for name in ['BACKGROUND_CONTAMINATION.md','KNOWN_ISSUES.md']:dest(p/'reports'/name).write_text((p/'reports'/name).read_text()+note)
    prov=Path('provenance/sky_revision_20261203');assert not (p/prov).exists()
    dump(stage/prov/'changes.json',changes);publish.append(prov/'changes.json')
    dump(stage/prov/'protected_sha256.json',frozen);publish.append(prov/'protected_sha256.json')
    shutil.copy2(Path(__file__),stage/prov/Path(__file__).name);publish.append(prov/Path(__file__).name)
    dump(stage/'publication_plan.json',dict(files=list(map(str,sorted(set(publish)))),changes=changes))
    assert all(sha(f)==h for f,h in frozen.items())
    if not args.apply:print('Staged only:',stage);return
    # Save every replaced product before publishing; protect against changed inputs.
    backup=p/prov/'before';backup.mkdir(parents=True)
    existing={str(rel):sha(p/rel) for rel in set(publish) if (p/rel).exists()}
    for rel in set(publish):
        if (p/rel).exists():
            q=backup/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p/rel,q)
    dump(p/prov/'before_sha256.json',existing)
    for rel in sorted(set(publish)):
        q=p/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(stage/rel,q)
    assert all(sha(f)==h for f,h in frozen.items())
    assert all(sha(p/rel)==sha(stage/rel) for rel in set(publish))
    # Rebuild the release integrity manifest, including the recovery backup.
    manifest={str(f.relative_to(p)):sha(f) for f in p.rglob('*') if f.is_file() and f!=p/'reports/checksums.json'}
    dump(p/'reports/checksums.json',manifest)
    dump(stage/'validation.json',dict(replaced_spectra=len(changes),good=sum(c['human_review']=='good' for c in changes),bad=sum(c['human_review']=='bad' for c in changes),protected_files_verified=len(frozen),published_files=len(set(publish)),all_original_extractions_reproduced=True))
    print((stage/'validation.json').read_text())

if __name__=='__main__':
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',category=RuntimeWarning)
        main()
