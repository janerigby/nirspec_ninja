"""Test narrow, annotation-guided IFU edge strips without claiming clean sky.

Selections follow user-drawn native-field edge directions on the PRISM image;
brightness is measured from existing L3 cubes, not original detector pixels.
"""
from pathlib import Path
import json
import numpy as np
from astropy.io import fits
from astropy import units as u
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import ListedColormap
from nirspec_ninja.subtract_background.ifu_background import spatial_median, _median
from nirspec_ninja.subtract_background.source_free_background import source_mask
from nirspec_ninja.subtract_background.fs_background import cube_wavelengths
from nirspec_ninja.diagnostics.fs_gradients import background_smoothing_for_grating,smooth_background_spline

ROOT=Path('/Users/jrrigby1/AI_experiments/Scratch')
OUT=Path(__file__).resolve().parent/'edge_strips'
OUT.mkdir(exist_ok=True)
# Centerlines read approximately from the user's illustrative annotations.
REGIONS={'P1 top':((17.,73.),(44.,64.)),
         'P1 bottom':((6.,47.),(29.,38.)),
         'P2 top':((71.,47.),(96.,39.)),
         'P2 bottom':((62.,18.),(82.,12.))}
WIDTH=3.

def strip(shape,start,end,width):
    y,x=np.indices(shape);a=np.asarray(start);v=np.asarray(end)-a
    length=np.hypot(*v);v=v/length
    along=(x-a[0])*v[0]+(y-a[1])*v[1]
    across=-(x-a[0])*v[1]+(y-a[1])*v[0]
    return (along>=0)&(along<=length)&(abs(across)<=width/2)

for path in sorted(ROOT.glob('Level3_SGAS1050_NOBG*s3d.fits')):
    wave=cube_wavelengths(path)
    with fits.open(path) as h:
        grating=h[0].header['GRATING'];filt=h[0].header['FILTER'];config=f'{grating}_{filt}'
        scale=u.Unit(h['SCI'].header['BUNIT']).to(u.MJy/u.sr)
        data=h['SCI'].data*scale;dq=h['DQ'].data;weight=h['WMAP'].data if 'WMAP' in h else None
        excluded,white,score,coverage,lines=source_mask(data,dq,weight,return_details=True)
        covered=np.isfinite(data)
        if weight is not None:covered&=np.isfinite(weight)&(weight>0)
        footprint=covered.any(axis=0)
        _,_,_,masked=spatial_median(data,dq,weight)
    interior=coverage>0
    candidates={name:strip(data.shape[1:],*ends,WIDTH)&interior for name,ends in REGIONS.items()}
    selections={name:m&~excluded for name,m in candidates.items()}
    candidates['All strips']=np.logical_or.reduce(list(candidates.values()))
    selections['All strips']=np.logical_or.reduce(list(selections.values()))
    report=dict(cube=str(path),units='MJy/sr',measurement='saved L3 spaxels; annotation-guided native-field directions',
        width_spaxels=WIDTH,centerlines=REGIONS,threshold=4,padding_pixels=2,regions={})
    results={}
    for name,mask in selections.items():
        raw,scatter,counts,_=spatial_median(data,dq,weight,mask)
        smooth_um=background_smoothing_for_grating(grating,wave,raw,prism_smoothing_fraction=.02,
                                                  high_smoothing_fraction=.4,medium_smoothing_fraction=.2)
        smooth,gaps=smooth_background_spline(wave,raw,smooth_um)
        results[name]=(raw,smooth,counts,gaps)
        report['regions'][name]=dict(candidate_pixels=int(candidates[name].sum()),
            retained_pixels=int(mask.sum()),rejected_pixels=int((candidates[name]&excluded).sum()),
            min_spaxels_per_measured_plane=int(counts[counts>0].min()) if (counts>0).any() else 0,
            max_spaxels_per_plane=int(counts.max()),empty_planes=int((counts==0).sum()),smoothing_um=float(smooth_um))
        stem=OUT/f'{config}_{name.replace(" ","_")}'
        np.savetxt(str(stem)+'_median_bkg.csv',np.column_stack((wave,raw)),delimiter=',',
                   header='wavelength_um,median_bkg_MJy_sr',comments='')
        np.savetxt(str(stem)+'_smoothed_bkg.csv',np.column_stack((wave,smooth,gaps.astype(int))),delimiter=',',
                   header='wavelength_um,median_bkg_MJy_sr,interpolated',comments='')
        np.savetxt(str(stem)+'_spatial_stats.csv',np.column_stack((wave,scatter,counts)),delimiter=',',
                   header='wavelength_um,spatial_scatter_MJy_sr,n_spaxels',comments='')
        np.save(str(stem)+'_inclusion_mask.npy',mask)
    # Compare target-line residuals to the existing unrestricted masked spectrum.
    old=np.genfromtxt(path.parent/(path.stem+'_source_free_background')/f'{config}_median_bkg.csv',delimiter=',',names=True)
    comparisons=[]
    for lam in [2.24966,2.29431,2.31663,3.03675]:
        peak=int(np.argmin(abs(wave-lam)));radius=3 if grating!='PRISM' else 1
        side_lo,side_hi=(7,20) if grating!='PRISM' else (3,6)
        side=np.r_[max(0,peak-side_hi):max(0,peak-side_lo),min(len(wave),peak+side_lo):min(len(wave),peak+side_hi+1)]
        row=dict(wavelength_um=float(wave[peak]))
        for name,raw in [('all_field',old['median_bkg_MJy_sr'])]+[(name,r[0]) for name,r in results.items()]:
            row[name]=float(np.nanmax(raw[max(0,peak-radius):peak+radius+1])-np.nanmedian(raw[side]))
        comparisons.append(row)
    report['local_peak_excess_MJy_sr']=comparisons
    fig=Figure(figsize=(14,17),layout='constrained');FigureCanvasAgg(fig);axes=fig.subplots(4,2)
    colors=['tab:purple','tab:green','tab:orange','tab:blue']
    finite=white[np.isfinite(white)];vmax=max(float(np.percentile(abs(finite),95)),1e-12)
    ax=axes[0,0];im=ax.imshow(white,origin='lower',cmap='gray_r',vmin=0,vmax=vmax)
    ax.set_title('White light; candidate strip outlines')
    for (name,mask),color in zip(list(candidates.items())[:4],colors):
        ax.contour(mask.astype(float),levels=[.5],colors=[color],linewidths=1)
        ax.plot([],[],color=color,label=f'{name}: {int(mask.sum())} candidates')
    ax.legend(fontsize=8,loc='lower left');fig.colorbar(im,ax=ax,label='MJy/sr')
    ax=axes[0,1];sel=np.full(interior.shape,np.nan);sel[interior]=0
    sel[candidates['All strips']&excluded]=1;sel[selections['All strips']]=2
    ax.imshow(sel,origin='lower',cmap=ListedColormap(['lightgrey','tomato','mediumseagreen']),vmin=0,vmax=2)
    info=report['regions']['All strips']
    ax.set_title(f'Strips: {info["retained_pixels"]} retained; {info["rejected_pixels"]} rejected\nGreen: retained; red: rejected; grey: outside strips')
    ax=axes[1,0];line_finite=lines['image'][np.isfinite(lines['image'])]
    limit=max(float(np.percentile(abs(line_finite),95)),1e-12)
    im=ax.imshow(lines['image'],origin='lower',cmap='gray_r',vmin=0,vmax=limit)
    ax.contour(selections['All strips'].astype(float),levels=[.5],colors=['mediumseagreen'],linewidths=.9)
    ax.set_title('Continuum-subtracted line image; retained strips')
    fig.colorbar(im,ax=ax,label='Mean line excess (MJy/sr)')
    for ax in (axes[0,0],axes[0,1],axes[1,0]):
        ny,nx=footprint.shape
        ax.contour(np.arange(-1,nx+1),np.arange(-1,ny+1),np.pad(footprint.astype(float),1),levels=[.5],colors=['royalblue'],linewidths=.8)
        ax.set(xlabel='L3 x (spaxel)',ylabel='L3 y (spaxel)')
    def spectrum_panel(ax,name,color):
        raw,smooth,counts,gaps=results[name]
        ax.plot(wave,raw,color=color,lw=.65,label='Unsmoothed')
        ax.plot(wave,smooth,color='black',lw=1.2,label='Smoothed')
        for lam in [2.24966,2.29431,2.31663,3.03675]:ax.axvline(lam,color='grey',lw=.5,ls=':')
        info=report['regions'][name]
        ax.set(title=f'{name}: {info["retained_pixels"]} retained spatial pixels; {info["rejected_pixels"]} rejected',
               xlabel='Wavelength (μm)',ylabel='MJy/sr')
        ax.legend(fontsize=8)
    spectrum_panel(axes[1,1],'All strips','grey')
    for ax,(name,color) in zip(axes[2:].flat,zip(REGIONS,colors)):spectrum_panel(ax,name,color)
    fig.suptitle(f'{config}: background estimated from unmasked edge-strip pixels\n3-spaxel widths; white light + 16 bands + two emission lines; threshold 4; padding 2\nApproximate user annotations in native-field directions; extraction uses saved L3 cubes',fontsize=11)
    fig.savefig(OUT/f'{config}_edge_strip_diagnostics.png',dpi=150)
    (OUT/f'{config}_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
