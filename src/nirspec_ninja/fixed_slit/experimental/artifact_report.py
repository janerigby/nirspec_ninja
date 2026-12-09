"""EXPERIMENTAL: build a visual nod-artifact review report from current products.

Uses original S2D data for inspection. Never edits spectra, masks, or fits.
"""
from pathlib import Path
import json
import re
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import median_filter
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import AsinhNorm
from ..nod_artifacts import mask_from_hdus, find_nod_artifacts
from ..redshift import read_metadata


def _mask_for_group(group, shape):
    mask = np.zeros(shape, bool)
    for spot in group['spots']:
        y,x = spot['row'],spot['column']
        if group.get('method') == 'three_copy_joint':
            mask[max(0,y-2):min(shape[0],y+3),max(0,x-2):min(shape[1],x+3)] = True
        else:
            y0,y1,x0,x1 = spot['bounds']
            mask[max(0,y0-1):min(shape[0],y1+1),max(0,x0-1):min(shape[1],x1+1)] = True
    return mask


def draw_case(row, output, title, group=None, column=None, control=False):
    """Original spectral excess, spatial profile and current extracted flux."""
    source = Path(row['extraction']);frame = pd.read_csv(source,comment='#')
    meta = read_metadata(source);ap = source.with_name(source.stem+'_aperture.json')
    geometry = json.loads(ap.read_text()) if ap.exists() else None
    with fits.open(row['s2d']) as h:
        data = h['SCI'].data.astype(float);error = h['ERR'].data.astype(float)
        wave2d = h['WAVELENGTH'].data.astype(float)
        mask,report = mask_from_hdus(h)
        valid = np.isfinite(data)&np.isfinite(error)&(error>0)
        if 'WHT' in h:valid &= h['WHT'].data>0
        # A local spectral median is used only to expose compact excess in
        # original SCI, independent of the extraction's subtracted background.
        filled = np.where(np.isfinite(data),data,0.)
        excess = data-median_filter(filled,size=(1,9),mode='nearest')
        sn = np.divide(excess,error,out=np.full(data.shape,np.nan),where=valid)
    if group is not None:
        column = int(round(np.median([s['column'] for s in group['spots']])))
        centers = [s['row'] for s in group['spots']]
    else:
        centers = [int(round(float(meta['trace_center'])))]
    column = int(column)
    ymin = max(0,min(centers)-6);ymax = min(data.shape[0],max(centers)+7)
    x0 = max(0,column-5);x1 = min(data.shape[1],column+6)
    center = int(round(float(meta['trace_center'])))
    wavelength = float(wave2d[center,column])
    proposed = _mask_for_group(group,data.shape) if control else np.zeros(data.shape,bool)
    if geometry:
        lower=np.asarray(geometry['lower_rows'],float);upper=np.asarray(geometry['upper_rows'],float)
        # A fully masked aperture can also lose its wavelength/geometry entries.
        # Infer its smooth boundaries through those holes for this display and
        # overlap check only; never alter the saved extraction or geometry.
        for boundary in (lower,upper):
            finite=np.flatnonzero(np.isfinite(boundary))
            if len(finite):
                boundary[:]=np.interp(np.arange(len(boundary)),finite,boundary[finite])
    else:
        lower=np.full(data.shape[1],float(meta['aperture_lo']));upper=np.full(data.shape[1],float(meta['aperture_hi']))
    rr=np.arange(data.shape[0])[:,None]
    aperture=(np.minimum(rr+.5,upper)-np.maximum(rr-.5,lower))>0
    on_source=bool((_mask_for_group(group,data.shape)&aperture).any()) if group else False
    fig=Figure(figsize=(14,4.6),layout='constrained');FigureCanvasAgg(fig)
    image,profile,spectrum=fig.subplots(1,3,gridspec_kw={'width_ratios':[1.15,.9,1.25]})
    image.imshow(np.ma.masked_invalid(sn[ymin:ymax,x0:x1]),origin='lower',aspect='auto',
                 extent=[x0-.5,x1-.5,ymin-.5,ymax-.5],cmap='Greys',
                 norm=AsinhNorm(linear_width=2.,vmin=-3.,vmax=20.))
    if mask.any():
        image.contour(np.arange(data.shape[1]),np.arange(data.shape[0]),mask.astype(float),levels=[.5],colors=['hotpink'],linewidths=1.4)
    if control:
        image.contour(proposed.astype(float),levels=[.5],colors=['teal'],linestyles='--',linewidths=1.4)
    for edge in (lower,upper):image.plot(np.arange(data.shape[1]),edge,color='darkorange',ls='--',lw=1.)
    image.set(xlim=(x0-.5,x1-.5),ylim=(ymin-.5,ymax-.5),xlabel='Native S2D column',ylabel='Spatial row',title=f'Original spectral excess / ERR\n{wavelength:.4f} µm')
    ys=np.arange(ymin,ymax)
    profile.errorbar(excess[ymin:ymax,column],ys,xerr=error[ymin:ymax,column],fmt='k.',ms=4)
    profile.axvline(0,color='.6',lw=.7)
    for y in centers:profile.axhline(y,color='teal' if control else 'purple',ls=':',lw=.9)
    for edge in (lower[column],upper[column]):profile.axhline(edge,color='darkorange',ls='--',lw=1.)
    profile.set(ylim=(ymin-.5,ymax-.5),xlabel='Excess SCI (MJy/sr)',title='Spatial profile at feature')
    finite=np.isfinite(frame.wave);w=frame.wave.to_numpy(float)
    spectrum.plot(w,frame.fnu.to_numpy()*1.e6,'k.-',lw=1.,ms=3)
    spectrum.fill_between(w,(frame.fnu-frame.fnu_err).to_numpy()*1.e6,(frame.fnu+frame.fnu_err).to_numpy()*1.e6,color='.85')
    lost=(mask&aperture).any(axis=0)
    mapping=np.interp(np.arange(len(w)),np.flatnonzero(finite),w[finite])
    edges=np.r_[mapping[0]-(mapping[1]-mapping[0])/2,(mapping[:-1]+mapping[1:])/2,mapping[-1]+(mapping[-1]-mapping[-2])/2]
    for c in np.flatnonzero(lost):spectrum.axvspan(edges[c],edges[c+1],color='hotpink',alpha=.22,zorder=0)
    spectrum.axvline(wavelength,color='.4',ls=':',lw=.8)
    spectrum.set(xlim=(wavelength-.065,wavelength+.065),xlabel='Wavelength (µm)',ylabel='Extracted flux (µJy)',title='Current extraction\nPink bands: aperture bins lost to mask')
    local=np.isfinite(frame.fnu)&np.isfinite(frame.fnu_err)&(np.abs(w-wavelength)<.065)
    if local.any():
        low=float(((frame.fnu-frame.fnu_err)[local]*1.e6).min())
        high=float(((frame.fnu+frame.fnu_err)[local]*1.e6).max())
        margin=max(.15*(high-low),.02*max(abs(low),abs(high)),1.e-6)
        spectrum.set_ylim(low-margin,high+margin)
    score=(f"joint score {group['joint_score']:.2f}; copies "+', '.join(f'{v:.1f}' for v in group['copy_scores'])) if group and 'joint_score' in group else 'Original strong rule' if group else 'Not a three-copy match'
    fig.suptitle(f'{title}\n{score}'+(' · CONTROL ONLY, not applied' if control else ''),fontsize=12)
    output=Path(output);fig.savefig(output,dpi=140);fig.clear()
    return dict(wavelength_um=wavelength,on_source=on_source,image=str(output),score=group.get('joint_score') if group else None)


def build_report(output_dir):
    output=Path(output_dir);figures=output/'nod_artifact_examples';figures.mkdir(exist_ok=True)
    rows=json.loads((output/'run_summary.json').read_text());lookup={r['rank']:r for r in rows}
    all_groups=[]
    for row in rows:
        for index,group in enumerate(row['nod_artifacts']['groups']):
            if group.get('method')!='three_copy_joint':continue
            stem=f'rank_{row["rank"]}_group_{index}'
            info=draw_case(row,figures/(stem+'.png'),Path(row['input']).name.removesuffix('_s2d_source_extract.csv'),group)
            all_groups.append(dict(rank=row['rank'],group=group,**info))
    # Known CAL-confirmed reference, left unaltered by this report.
    reference=next(r for r in rows if 'VID06368040001_s200a1' in r['input'])
    strong=next(g for g in reference['nod_artifacts']['groups'] if g['method']=='strong_repeated')
    draw_case(reference,figures/'cal_confirmed_reference.png','CAL-confirmed detector defect: VID06368040001 / S200A1',strong)
    # Pick the native column nearest expected [O III] rather than a fixed index.
    with fits.open(reference['s2d']) as h:
        target=.500824*(1+reference['galaxy_fit_z']);y=int(round(float(read_metadata(reference['extraction'])['trace_center'])))
        col=int(np.nanargmin(abs(h['WAVELENGTH'].data[y]-target)))
    draw_case(reference,figures/'plausible_source_line.png','Plausible source emission control (not confirmed): VID06368040001 / S200A1',column=col)
    feb=next(r for r in rows if 'VID01176311001_s200a2' in r['input'])
    draw_case(feb,figures/'unresolved_four_dither.png','Unresolved four-dither feature: VID01176311001 / S200A2',column=385)
    controls=[]
    for rank,spacing in [(2,.735),(34,.945)]:
        row=lookup[rank]
        with fits.open(row['s2d']) as h:
            valid=np.isfinite(h['SCI'].data)&(h['WHT'].data>0)
            _,r=find_nod_artifacts(h['SCI'].data,h['ERR'].data,h['WAVELENGTH'].data,[0,spacing,2*spacing],valid)
        for i,group in enumerate(r['groups']):
            if group.get('method')!='three_copy_joint':continue
            filename=figures/f'wrong_spacing_rank_{rank}_{i}.png'
            info=draw_case(row,filename,f'Wrong-spacing control: rank {rank}, artificial step {spacing/.105:.0f} rows',group,control=True)
            controls.append(dict(rank=rank,spacing_arcsec=spacing,group=group,**info))
    report=output/'NOD_ARTIFACT_REPORT.md'
    lines=['# Nod-artifact score: visual review report','',
           'We are testing whether compact detector defects can be recognized by their repeated positions after nodded exposures are combined. '
           'The new score searches three-copy patterns jointly, so weak individual spots can be flagged. '
           'This report is for human review of the masks, including possible mistakes—not a claim that every flagged feature is instrumental.','',
           f'**Current result:** {len(all_groups)} newly recorded three-copy groups in {len({g["rank"] for g in all_groups})} files among55 selected sources. '
           'Affected spectra were re-extracted and eligible sources refitted. Two wrong-spacing controls each produced one candidate; false matches remain possible. '
           'A score of7 is not a calibrated7σ detection. Some groups complete patterns partly caught by the strong rule; these counts are not counts of distinct physical detector defects.','',
           'Each example shows **original S2D spectral excess**, its spatial profile, and the **current extracted spectrum**. '
           'Pink outlines are masks actually applied; orange lines mark the extraction aperture. Pink bands in the spectrum mark bins excluded because the aperture intersects a mask. '
           'Teal dashed outlines appear only in wrong-spacing controls and were never applied. '
           'Orange aperture boundaries are interpolated through missing geometry entries for display and overlap checks only. '
           'The local spectral-median subtraction in the left/middle panels is a display diagnostic, not a new extraction background.','',
           'When reviewing, check whether the three spots have similar compact footprints and quiet gaps between them; whether the mask covers their wings; '
           'and whether a source feature or smooth extended emission is being removed. Masks outside the source aperture can still affect the background estimate.','',
           '## Start with these examples','',
           '### Confirmed reference: original4.99µm defect','',
           'VID06368040001/S200A1 was traced through18 CAL exposures to the same NRS1 detector pixel. The S2D shows its three nod copies. '
           'NRS1 pixel(1464,1075), one-based, was bright in all18 exposures;11 carried only JUMP_DET and7 were unflagged, with no HOT/DO_NOT_USE flag. '
           'This is the positive reference; the original strict rule already detected it.','',
           f'![CAL-confirmed reference]({figures/"cal_confirmed_reference.png"})','']
    for rank,target,label in [(39,4.225,'Clear recovery: December4.225µm'),(19,5.109,'Weak recovery: April5.109µm'),(19,4.216,'Near-threshold recovery: April4.216µm'),(25,4.99,'Unconfirmed near-threshold candidate'),(16,3.0,'Stellar-fit source: inspect for over-masking'),(13,5.1,'Near-edge detection: check usefulness of the mask')]:
        choices=[g for g in all_groups if g['rank']==rank]
        if not choices:continue
        g=min(choices,key=lambda g:abs(g['wavelength_um']-target));row=lookup[rank]
        lines += [f'### {label}','',f'Rank{rank}, {Path(row["input"]).name.removesuffix("_s2d_source_extract.csv")}. '
                  f'Wavelength{g["wavelength_um"]:.4f}µm; joint score{g["score"]:.2f}; copy scores '
                  +', '.join(f'{v:.1f}' for v in g['group']['copy_scores'])+'. '
                  +('Mask overlaps the source aperture.' if g['on_source'] else 'Mask is outside the source aperture.')
                  +' These S2D patterns have not individually been confirmed through CAL files.','',f'![{label}]({g["image"]})','']
    lines += ['## Retained-source and unresolved controls','',
              '### Plausible source line retained','',
              'The feature near the proposed[O III] position in VID06368040001/S200A1 follows the source trace without three separated replicas. '
              'The detector leaves it unmasked. This illustrates intended behavior; the line identification itself remains provisional.','',
              f'![Plausible source line retained]({figures/"plausible_source_line.png"})','',
              '### Four-dither feature remains unresolved','',
              'The5.005µm feature in VID01176311001/S200A2 is blended across spatial rows in a four-point-dither observation. '
              'It is narrower spectrally than the adopted point-source LSF and remains suspicious, but is not proven instrumental. '
              'The three-copy extension deliberately does not handle this geometry, so this is an explicit limitation, not a successful rejection.','',
              f'![Unresolved four-dither feature]({figures/"unresolved_four_dither.png"})','',
              '## Wrong-spacing controls: evidence of remaining risk','',
              'We rescanned the55 S2Ds using artificial7-row and9-row steps instead of their true nod geometry. Each scan returned one candidate. '
              'These are not automatically confirmed false positives—other structures could also repeat—but they demonstrate why the score must not be interpreted as a Gaussian probability. '
              'Teal control proposals below were not applied to the extraction.','']
    for g in controls:
        lines += [f'### Control rank{g["rank"]}: score{g["score"]:.2f}','',f'![Wrong-spacing control]({g["image"]})','']
    lines += ['## Complete new-match list','', '| Source rank | Wavelength (µm) | Score | Aperture overlap | Inspect |','|---:|---:|---:|---|---|']
    for g in sorted(all_groups,key=lambda g:(g['rank'],g['wavelength_um'])):
        row=lookup[g['rank']];review=f'[Review]({row["png"]})' if row['status']=='ok' else 'Below cut'
        lines.append(f'| {g["rank"]} | {g["wavelength_um"]:.4f} | {g["score"]:.2f} | {"Yes" if g["on_source"] else "No"} | [Detail]({g["image"]}) · {review} |')
    lines += ['', '## Rule being tested','',
              'The signed2×2-footprint copy scores combine as Z=(z1+z2+z3)/√3. Require joint≥7, all copies≥2, at least two≥3, '
              'amplitude ratio≤4, a common spectral column, positions within0.6row of the nod prediction, valid coverage, and low signal between replicas. '
              'A small footprint/position search and resampling covariance invalidate a simple Gaussian significance interpretation. '
              'The stricter strong/two-copy detector remains in use. Accepted weak-pattern masks cover a5×5 region around each peak to include resampling wings.','',
              'Synthetic tests retain isolated lines and smooth extended emission, and reject missing/negative copies, extreme amplitude imbalance and wrong spacings. '
              'Those checks do not establish a real-data false-positive rate. Weak or blended defects can still be missed; compact real structures can be falsely flagged. '
              'CAL-assisted extraction remains deferred.','',
              f'[Current assessment]({output/"ASSESSMENT.md"}) · [Numerical evaluation]({output/"joint_score_evaluation.json"}) · [Example records]({output/"nod_artifact_example_records.json"})']
    text='\n'.join(lines)+'\n'
    # Keep generated prose legible; filenames/URLs retain their exact spelling.
    text=text.replace('among55','among 55').replace('calibrated7σ','calibrated 7σ')
    text=text.replace('through18','through 18').replace('all18','all 18').replace(';11','; 11').replace('and7','and 7')
    text=text.replace('artificial7-row and9-row','artificial 7-row and 9-row').replace('the55 S2Ds','the 55 S2Ds')
    text=text.replace('across55 files','across 55 files').replace('signed2×2','signed 2×2')
    text=re.sub(r'\b(Rank|rank|score|Wavelength)(\d)',r'\1 \2',text)
    text=re.sub(r'(\d)µm',r'\1 µm',text)
    text=text.replace('original4.99','original 4.99').replace('December4.225','December 4.225').replace('April5.109','April 5.109').replace('April4.216','April 4.216')
    text=text.replace('The5.005','The 5.005').replace('pixel(1464,1075)','pixel (1464, 1075)')
    text=text.replace('joint≥7','joint score ≥7').replace('copies≥2','copies ≥2').replace('two≥3','two ≥3').replace('ratio≤4','ratio ≤4').replace('within0.6row','within 0.6 row')
    text=text.replace('a5×5','a 5×5').replace('exposures.11','exposures. 11').replace('one candidate.','one candidate.')
    report.write_text(text)
    (output/'nod_artifact_example_records.json').write_text(json.dumps(dict(examples=all_groups,controls=controls),indent=2))
    return report
