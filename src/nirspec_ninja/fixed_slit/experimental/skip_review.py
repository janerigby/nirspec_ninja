"""Show background/aperture extraction skips without inventing a 1D spectrum."""
from pathlib import Path
import textwrap
import warnings
import numpy as np
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import AsinhNorm
from ..redshift import read_metadata
from ..source_extraction import source_background_rows
from ..spatial_diagnostics import diagnostic_trace
from nirspec_ninja.subtract_background.fs_background import SlitPixels, spatial_pixel_mask


def write_skip_review(record, output):
    """Return an unsubtracted diagnostic PNG for an unsupported background."""
    if record['status'] != 'skipped' or 'background' not in record.get('reason', '').lower():
        return None
    prepared = record.get('cal_preparation', {})
    if prepared.get('status') != 'ok':
        return None
    source = Path(prepared['s2d'])
    metadata = read_metadata(record['input'])
    clip = int(metadata.get('clip_nan', 5))
    with fits.open(source) as hdus:
        data = np.asarray(hdus['SCI'].data, float)
        error = np.asarray(hdus['ERR'].data, float)
        wave = np.asarray(hdus['WAVELENGTH'].data, float)
        dq = np.asarray(hdus['DQ'].data) if 'DQ' in hdus else None
        unit = hdus['SCI'].header.get('BUNIT', 'SCI units')
    slit = SlitPixels(metadata.get('SLTNAME', ''), data, wave, error, dq)
    good, excluded = spatial_pixel_mask(slit, clip)
    good &= ~excluded[:, None]
    trace = diagnostic_trace(slit, clip_nan=clip, center_hint=prepared.get('center_hint'))
    rows = np.arange(data.shape[0])
    center, width = trace.get('center'), trace.get('fwhm')
    background = np.zeros(len(rows), bool)
    radius = None
    if center is not None and width is not None:
        background, radius = source_background_rows(rows, excluded, center, width / np.sqrt(8*np.log(2)))
    values = np.where(good, data, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        profile = np.nanmedian(values, axis=1)
        wavelength = np.nanmedian(np.where(np.isfinite(wave) & (wave > 0), wave, np.nan), axis=0)
    finite = values[np.isfinite(values)]
    if not finite.size:
        raise ValueError(f'No usable SCI samples for background diagnostic: {source}')
    lower, upper = np.percentile(finite, [2, 98])
    if upper <= lower:
        upper = lower + 1.
    fig = Figure(figsize=(12, 7), layout='constrained')
    FigureCanvasAgg(fig)
    grid = fig.add_gridspec(2, 2, width_ratios=[3, 1], height_ratios=[3, 1])
    image = fig.add_subplot(grid[0, 0]); spatial = fig.add_subplot(grid[0, 1], sharey=image)
    counts = fig.add_subplot(grid[1, 0]); info = fig.add_subplot(grid[1, 1]); info.axis('off')
    shown = image.imshow(values, origin='lower', aspect='auto', cmap='viridis',
                         norm=AsinhNorm(linear_width=max((upper-lower)/20,1.e-12),vmin=lower,vmax=upper))
    fig.colorbar(shown, ax=image, label=unit, fraction=.03)
    image.set(xlabel='S2D column', ylabel='Spatial row', title='Unsubtracted SCI · unusable pixels blank')
    spatial.plot(profile, rows, color='#173a50', lw=1.5)
    spatial.set(xlabel=f'Median SCI ({unit})', title='Spatial profile')
    for i in rows[excluded]:
        spatial.axhspan(i-.5,i+.5,color='.88',zorder=0)
    for i in rows[background]:
        spatial.axhspan(i-.5,i+.5,color='#b4ddca',alpha=.65,zorder=0)
    if center is not None:
        for axis in (image, spatial):
            axis.axhline(center,color='#e77c22',ls='--',lw=1)
            if radius is not None:
                for bound in (center-radius,center+radius):axis.axhline(bound,color='#e77c22',ls=':',lw=1)
    count = (good & background[:,None]).sum(axis=0)
    counts.plot(wavelength, count, color='#173a50', lw=1)
    counts.axhline(2,color='#b54728',ls='--',label='Minimum: 2')
    counts.set(xlabel='Observed wavelength (µm)', ylabel='Usable background rows', ylim=(-.2,max(3,int(count.max())+1)))
    counts.legend(fontsize=8)
    info.text(0,1,'Orange: initial trace center / 3σ wings\nGreen: initial background rows\nGrey: excluded edge rows\n\nNo background subtraction or\nspectral fit is attempted here.\nPSF-dependent guards may be wider.',va='top',fontsize=9)
    name = Path(record['input']).stem
    fig.suptitle(f"#{record['rank']} {name}\n"+'\n'.join(textwrap.wrap(record['reason'],120)),fontsize=11)
    target = Path(output) / (name + '_background_skip.png')
    fig.savefig(target,dpi=150,facecolor='white')
    return str(target)
