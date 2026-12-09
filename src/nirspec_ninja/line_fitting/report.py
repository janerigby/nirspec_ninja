"""One wavelength-sorted measurement table and plots from saved fit products."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

def write_report(output,*,title=None):
    """Refresh REPORT.md and the labeled overview without rerunning the fit.

    Reads only model.csv, line_measurements.csv and fit_summary.json. Labels
    group crowded features; labels identify modeled features, not detections.
    """
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    output=Path(output);summary=json.loads((output/'fit_summary.json').read_text())
    data=pd.read_csv(output/'model.csv');table=pd.read_csv(output/'line_measurements.csv').sort_values('sort_wavelength_um',kind='stable')
    table.to_csv(output/'line_measurements.csv',index=False)
    x=data.wave_um.to_numpy();f=data.fnu_ujy.to_numpy();e=data.error_ujy.to_numpy();continuum=data.continuum_ujy.to_numpy()
    fig=Figure(figsize=(14,6));FigureCanvasAgg(fig)
    ax,rx=fig.subplots(2,1,sharex=True,gridspec_kw={'height_ratios':[4,1]})
    ax.fill_between(x,f-e,f+e,color='.83',alpha=.7,label='Extracted ±1σ')
    ax.step(x,f,where='mid',color='.25',lw=.8,label='Spectrum')
    ax.plot(x,data.model_ujy,color='tab:red',label='Total model');ax.plot(x,continuum,color='tab:blue',lw=1,label='Continuum')
    if 'foreground_ujy' in data:
        ax.fill_between(x,continuum,continuum+data.foreground_ujy,facecolor='#FFD700',edgecolor='#A88700',lw=.5,alpha=.75,label='Foreground emission')
    finite=f[np.isfinite(f)];low=min(0,float(np.nanpercentile(finite,1))) if len(finite) else 0
    high=max(float(np.nanpercentile(finite,99.5)),float(np.nanmax(data.model_ujy)),low+.1)
    span=high-low;ax.set_ylim(low-.1*span,high+.55*span)
    # Cluster by observed wavelength so undersampled neighboring features share labels.
    clusters=[];spacing=(x[-1]-x[0])*.035
    for _,row in table.iterrows():
        center=float(str(row.modeled_observed_um).split(';')[0])
        if clusters and center-clusters[-1][-1][0]<spacing:clusters[-1].append((center,str(row.label)))
        else:clusters.append([(center,str(row.label))])
    for i,cluster in enumerate(clusters):
        center=float(np.mean([v[0] for v in cluster]));label=' / '.join(dict.fromkeys(v[1] for v in cluster))
        if len(label)>65:label=label[:62]+'…'
        ax.annotate(label,xy=(center,float(np.interp(center,x,data.model_ujy))),
          xytext=(center,high+span*(.08+.13*(i%3))),ha='center',va='bottom',fontsize=7,
          rotation=35,bbox=dict(facecolor='white',edgecolor='none',alpha=.8,pad=1),
          arrowprops=dict(arrowstyle='-',lw=.5,color='.5'))
    ax.set_ylabel('fν (µJy)');ax.legend(fontsize=8,ncol=3,loc='upper left')
    title=title or summary.get('metadata',{}).get('title','Emission-line fit')
    ax.set_title(f"{title} · z = {summary['redshift']:.6f}")
    residual=np.where(data.used,(f-data.model_ujy)/e,np.nan)
    rx.step(x,residual,where='mid',color='.25',lw=.8);rx.axhline(0,color='k',lw=.5)
    rx.set(ylabel='Residual / ERR',xlabel='Observed wavelength (µm)')
    fig.tight_layout();fig.savefig(output/'fit_overview.png',dpi=160);fig.clear()
    lines=['# '+title,'',f"Best-fit redshift: **{summary['redshift']:.6f}**. Every source and foreground feature has a nonnegative integrated flux.",'',
      '![Labeled fit](fit_overview.png)','',
      'Labels show modeled features, including weak components. Gray shading is the input per-bin ±1σ uncertainty; yellow is the fitted foreground component.','',
      'Fluxes and bootstrap standard deviations are in **10⁻¹⁷ erg s⁻¹ cm⁻²**. Rows are sorted by their first modeled observed wavelength. Multi-component fluxes are totals, not individual transition fluxes. Upper limits are approximate conditional 95% robust-profile values; bootstrap quantiles are not calibrated upper limits.','',
      '| Feature | Modeled λ (µm) | Flux | Bootstrap SD | Approx. 95% limit | Notes |',
      '|---|---:|---:|---:|---:|---|']
    def fmt(v):return '—' if pd.isna(v) else f'{v/1e-17:.3f}'
    for _,row in table.iterrows():
        waves=[float(v) for v in str(row.modeled_observed_um).split(';')];wave=f'{min(waves):.4f}' if len(waves)==1 else f'{min(waves):.4f}–{max(waves):.4f}'
        lines.append(f"| {row.label} | {wave} | {fmt(row.flux_cgs)} | {fmt(row.bootstrap_sd_cgs)} | {fmt(row.conditional_approx95_upper_limit_cgs)} | {row.notes} |")
    lines+=['','[Machine-readable table](line_measurements.csv) · [Fit settings and provenance](fit_summary.json)','',
      f"{summary['bootstrap_replicates']} conditional bootstrap refits; noise correlation ρ = {summary['noise_rho']:.3f}. These estimator distributions are not posterior samples.",'']
    lines+=['- '+note for note in summary['limitations']]
    lines+=['','Refresh this report using the same command with `--refresh --output DIR`; no extraction or refit is performed.','']
    (output/'REPORT.md').write_text('\n'.join(lines))
    return output/'REPORT.md'
