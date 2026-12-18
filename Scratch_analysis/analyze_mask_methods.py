"""Attribute current science-IFU masks without changing extraction products."""
from pathlib import Path
import csv
import json
import warnings
import numpy as np
from scipy.ndimage import binary_dilation, label
from scipy.signal import find_peaks
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import ListedColormap
from nirspec_ninja.subtract_background.ifu_background import spatial_median, _median
from nirspec_ninja.subtract_background.fs_background import cube_wavelengths
from nirspec_ninja.subtract_background.source_free_background import emission_line_image, source_mask

ROOT = Path('/Users/jrrigby1/AI_experiments/Scratch')
OUT = Path(__file__).resolve().parent / 'mask_attribution'
OUT.mkdir(exist_ok=True)

def detection(image):
    good = np.isfinite(image)
    if not good.any():
        return np.zeros(image.shape, bool)
    center = np.median(image[good])
    scatter = 1.4826 * np.median(abs(image[good] - center))
    floor = np.finfo(float).eps * max(1., float(np.max(abs(image[good]))))
    return good & ((image-center)/max(scatter, floor) > 4)

def dilate(mask):
    return binary_dilation(mask, structure=np.ones((3,3), bool), iterations=2)

summary = []
for path in sorted(ROOT.glob('Level3_SGAS1050_NOBG*s3d.fits')):
    wave = cube_wavelengths(path)
    with fits.open(path) as h:
        data, dq = h['SCI'].data, h['DQ'].data
        weight = h['WMAP'].data if 'WMAP' in h else None
        med, _, counts, masked = spatial_median(data, dq, weight)
        expected, _, _, _ = source_mask(data, dq, weight)
        config = h[0].header['GRATING'] + '_' + h[0].header['FILTER']
    footprint = np.isfinite(masked).any(axis=0)
    residual = masked-med[:,None,None]
    white = _median(residual,0)
    lines = emission_line_image(residual)
    chunks = np.array_split(np.arange(len(wave)),16)
    band_images = [_median(residual[idx],0) for idx in chunks]
    band_seeds = [detection(im) for im in band_images]
    seeds = [detection(white), np.logical_or.reduce(band_seeds),
             np.logical_or.reduce([detection(lines['image'])]+[detection(im) for im in lines['images']])]
    padded = [dilate(m) for m in seeds]
    union = np.logical_or.reduce(padded)
    np.testing.assert_array_equal(union,expected)
    baseline = padded[0] | padded[2]
    report = dict(cube=str(path),config=config,threshold=4,padding=2,
                  eligible_spatial_pixels=int(footprint.sum()),masked_total=int((union&footprint).sum()),methods={})
    for stage, masks in [('seeds',seeds),('padded',padded)]:
        report[stage+'_overlap'] = {}
        for code in range(1,8):
            selected=footprint.copy()
            for j,m in enumerate(masks): selected &= m if code&(1<<j) else ~m
            report[stage+'_overlap']['+'.join(n for j,n in enumerate(['white','bands','lines']) if code&(1<<j))]=int(selected.sum())
    for i,name in enumerate(['white','bands','lines']):
        other=np.logical_or.reduce([m for j,m in enumerate(padded) if j!=i])
        other_seed=np.logical_or.reduce([m for j,m in enumerate(seeds) if j!=i])
        unique=footprint&padded[i]&~other
        unique_seed=footprint&seeds[i]&~other_seed
        _,n=label(unique_seed,structure=np.ones((3,3),bool))
        report['methods'][name]=dict(seed_pixels=int((seeds[i]&footprint).sum()),
            unique_seed_pixels=int(unique_seed.sum()),padded_pixels=int((padded[i]&footprint).sum()),
            unique_padded_pixels=int(unique.sum()),unique_seed_components=n)
    band_rows=[]
    for i,(idx,m) in enumerate(zip(chunks,band_seeds)):
        row=dict(band=i+1,min_um=float(wave[idx[0]]),max_um=float(wave[idx[-1]]),
                 seeds=int((m&footprint).sum()),seeds_outside_white_lines=int((m&footprint&~(seeds[0]|seeds[2])).sum()),
                 padded_outside_white_lines=int((dilate(m)&footprint&~baseline).sum()))
        band_rows.append(row)
    report['bands']=band_rows
    with (OUT/f'{config}_bands.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(band_rows[0]));writer.writeheader();writer.writerows(band_rows)
    raw_all=_median(np.where(~union[None],masked,np.nan),(1,2))
    raw_no_bands=_median(np.where(~baseline[None],masked,np.nan),(1,2))
    report['sky_without_bands']=int((footprint&~baseline).sum())
    report['sky_with_bands']=int((footprint&~union).sum())
    spectral_excess=lines['spectrum']-lines['continuum']
    peaks,props=find_peaks(spectral_excess,prominence=0,distance=5)
    strongest=peaks[np.argsort(spectral_excess[peaks])[-4:]]
    measurements=[]
    for peak in sorted(strongest):
        lo,hi=max(0,peak-3),min(len(wave),peak+4)
        side=np.r_[max(0,peak-20):max(0,peak-6),min(len(wave),peak+7):min(len(wave),peak+21)]
        measurements.append(dict(wavelength_um=float(wave[peak]),
            peak_with_bands=float(np.nanmax(raw_all[lo:hi])-np.nanmedian(raw_all[side])),
            peak_without_bands=float(np.nanmax(raw_no_bands[lo:hi])-np.nanmedian(raw_no_bands[side]))))
    report['line_residuals_SCI_units']=measurements
    fig=Figure(figsize=(15,10),layout='constrained');FigureCanvasAgg(fig)
    axes=fig.subplots(2,3)
    vmax=np.percentile(abs(white[np.isfinite(white)]),95)
    for i,name in enumerate(['white','bands','lines']):
        for row in range(2):
            ax=axes[row,i]
            ax.imshow(white,origin='lower',cmap='gray_r',vmin=0,vmax=vmax)
            selected=padded[i] if row==0 else padded[i]&~np.logical_or.reduce([m for j,m in enumerate(padded) if j!=i])
            selected = selected & footprint
            overlay=np.where(selected,1.,np.nan)
            ax.imshow(overlay,origin='lower',cmap=ListedColormap(['tomato']),vmin=0,vmax=1,alpha=.8)
            ax.contour(footprint.astype(float),levels=[.5],colors=['royalblue'],linewidths=.7)
            ax.set_title(f'{name}: {int(selected.sum())} '+('masked' if row==0 else 'unique additions'))
            ax.set(xlabel='x (spaxel)',ylabel='y (spaxel)')
    fig.suptitle(f'{config}: red = padded exclusion; blue = eligible interior\nTop: each method alone; bottom: pixels restored if that method is removed')
    fig.savefig(OUT/f'{config}_attribution.png',dpi=150)
    fig=Figure(figsize=(13,6),layout='constrained');FigureCanvasAgg(fig);ax=fig.subplots()
    ax.plot(wave,raw_no_bands,label='White + lines (bands removed)',lw=.8)
    ax.plot(wave,raw_all,label='White + lines + bands',lw=.8)
    ax.set(xlabel='Wavelength (μm)',ylabel='SCI units (MJy/sr)',title=f'{config}: effect of the 16 bands on extracted sky')
    ax.legend();fig.savefig(OUT/f'{config}_band_effect.png',dpi=150)
    np.savez_compressed(OUT/f'{config}_masks.npz',footprint=footprint,seeds=np.array(seeds),padded=np.array(padded),band_seeds=np.array(band_seeds),wavelength=wave,sky_all=raw_all,sky_no_bands=raw_no_bands)
    (OUT/f'{config}_report.json').write_text(json.dumps(report,indent=2)+'\n')
    summary.append(report)
    print(json.dumps({k:v for k,v in report.items() if k!='bands'},indent=2))
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
