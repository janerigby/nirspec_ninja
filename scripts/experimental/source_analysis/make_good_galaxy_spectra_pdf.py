#!/usr/bin/env python3
"""Make a paginated spectral atlas from saved FS review spectra, without refitting."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse,csv,json,math,sys,shutil
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfPages
from nirspec_ninja.fixed_slit.source_review import spectrum_display_limits,galaxy_line_guides

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('catalog',type=Path);a=p.parse_args();root=a.catalog
 out=root/'reports/good_galaxy_spectra_atlas';out.mkdir(exist_ok=True)
 rows=list(csv.DictReader((root/'reports/FS_prism_sources_v1.0.csv').open()))
 rows=[r for r in rows if r['human_review']=='good' and r['best_family']=='Galaxy' and r['human_notes'].strip().lower()!='this is a star']
 decisions=json.loads((root/'metadata/redshift_review_decisions.json').read_text())['decisions']
 precise_path=root/'reports/precise_galaxy_lines/precise_lines.csv'
 precise_sources={r['source'] for r in csv.DictReader(precise_path.open())}
 assert precise_sources <= {r['source'] for r in rows}, 'Precise sample contains sources outside selected Good galaxies'
 groups={'multiple good emission lines':[],'Other, w secure redshift':[],'everthing else':[]};manifest=[]
 for r in rows:
  diag_path=(root/r['review_png']).with_suffix('.json')
  if diag_path.exists():
   diag=json.loads(diag_path.read_text());table=pd.read_csv(diag_path.with_suffix('.csv'))
  else:
   diag_path=root/'provenance/secondary_extraction/fits'/(r['source_product_id']+'.json')
   diag=json.loads(diag_path.read_text());table=pd.read_csv(diag_path.with_name(diag_path.stem+'_models.csv'))
  r['_table']=table;r['_diag']=diag
  if r['source'] in precise_sources:
   category='multiple good emission lines';basis='Source appears in reports/precise_galaxy_lines/precise_lines.csv'
  elif decisions[r['source_product_id']]['believable_redshift'] is True:
   category='Other, w secure redshift';basis='Not in precise_lines.csv; recorded believable_redshift=True'
  else:
   category='everthing else';basis='Not in precise_lines.csv; recorded believable_redshift is not True'
  r['_basis']=basis;groups[category].append(r)
 for category in ['multiple good emission lines','Other, w secure redshift']:
  groups[category].sort(key=lambda r:(float(r['galaxy_fit_z']),r['source']))
 groups['everthing else'].sort(key=lambda r:(-float(r['median_fnu_2p5_3p5_ujy']),r['source']))
 total=sum(math.ceil(len(g)/4) for g in groups.values());page=0
 pdfpath=out/'good_galaxy_spectra.pdf'
 # Keep the previous EW-based export for provenance before replacing it.
 archive=out/'previous_ew_split'
 if pdfpath.exists() and not archive.exists():
  archive.mkdir()
  for filename in ['good_galaxy_spectra.pdf','contents.csv','README.md']:
   if (out/filename).exists():shutil.copy2(out/filename,archive/filename)
 for old in out.glob('page_*.png'):old.unlink()
 with PdfPages(pdfpath) as pdf:
  pdf.infodict().update(Title='Good FS PRISM galaxy spectra',Subject='Categories: precise_lines.csv membership; other believable redshifts; everything else')
  for category,subset in groups.items():
   for offset in range(0,len(subset),4):
    page+=1;fig=Figure(figsize=(11,14));FigureCanvasAgg(fig)
    fig.subplots_adjust(left=.085,right=.98,top=.875,bottom=.065,hspace=.58)
    axes=fig.subplots(4,1,squeeze=False).ravel()
    fig.text(.085,.975,category,fontsize=16,weight='bold');order='Increasing best-fit redshift' if category!='everthing else' else 'Decreasing median fν over 2.5–3.5 µm'
    fig.text(.085,.951,f'{len(subset)} spectra · {order} · {offset+1}–{min(offset+4,len(subset))}',fontsize=10)
    fig.text(.085,.933,{'multiple good emission lines':'Sources in the earlier precise_lines.csv sample.', 'Other, w secure redshift':'Other sources with recorded believable_redshift=True.', 'everthing else':'Remaining Good galaxy spectra.'}[category],fontsize=8,color='.3')
    for slot,ax in enumerate(axes):
     if offset+slot>=len(subset):ax.set_visible(False);continue
     r=subset[offset+slot];t=r['_table'];w=t.wave.to_numpy(float);f=t.fnu.to_numpy(float)*1e6;e=t.fnu_err.to_numpy(float)*1e6;u=t.usable.to_numpy(bool);display=np.isfinite(f)&np.isfinite(e)&(e>0)&(w>=.6)&(w<=5.3)
     shown=np.where(display,f,np.nan);err=np.where(display,e,np.nan)
     for lo,hi,*rest in r['_diag']['fit_exclusions_um']:ax.axvspan(lo,hi,color='.8',alpha=.4,zorder=0)
     ax.fill_between(w,shown-err,shown+err,color='.85',zorder=1)
     for family,color in [('Galaxy','tab:blue'),('Star','tab:green'),('Cool dwarf','tab:purple')]:
      col=family+'_model'
      if col in t:ax.plot(w,t[col].to_numpy(float)*1e6,color=color,lw=.65,alpha=.8,zorder=3)
     ax.plot(w,shown,color='k',lw=.8,zorder=4)
     limits=spectrum_display_limits(shown,err,u)
     if limits:ax.set_ylim(*limits)
     z=float(r['galaxy_fit_z']);guides=galaxy_line_guides(z,.6,5.3);clusters=[]
     for name,pos in guides:
      ax.axvline(pos,color='#174a7e',ls='--',lw=.65,alpha=.75,zorder=2)
      if clusters and pos-clusters[-1][-1][1]<.17:clusters[-1].append((name,pos))
      else:clusters.append([(name,pos)])
     for j,c in enumerate(clusters):ax.text(np.mean([x[1] for x in c]),1.015+.065*(j%2),' / '.join(dict.fromkeys(x[0] for x in c)),transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=6.2)
     for label,rest in [('Balmer break',.3646),('Lyman limit',.0912),('Lyα break',.1216)]:
      pos=rest*(1+z)
      if .6<=pos<=5.3:
       ax.axvline(pos,color='tab:orange',ls='--',lw=.7);ax.text(pos,.6,label,rotation=90,transform=ax.get_xaxis_transform(),ha='right',va='top',fontsize=6,bbox=dict(facecolor='white',edgecolor='none',alpha=.75,pad=.3))
     credible=decisions[r['source_product_id']]['believable_redshift'];fnu=float(r['median_fnu_2p5_3p5_ujy'])
     label=f"{r['source']}   |   z = {z:.4f}   |   believable: {credible}   |   fν(~3 µm) = {fnu:.3g} µJy"
     ax.text(0,1.22,label,transform=ax.transAxes,fontsize=8.1,weight='bold')
     ax.set(xlim=(.6,5.3),xlabel='Observed wavelength (µm)',ylabel='fν (µJy)');ax.tick_params(labelsize=7);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
     manifest.append(dict(source=r['source'],category=category,page=page,row=slot+1,best_fit_redshift=z,median_fnu_2p5_3p5_ujy=fnu,believable_redshift=credible,classification_basis=r['_basis'],review_png=r['review_png']))
    fig.text(.085,.028,'Black: measured ±1σ (gray). Models: galaxy (blue), star (green), cool dwarf (purple). Dashed: expected galaxy lines.',fontsize=7)
    fig.text(.085,.016,'Gray spans: fit exclusions. Independent flux scales. Spectrum Good does not imply a believable redshift.',fontsize=7)
    fig.text(.98,.018,f'{page} / {total}',ha='right',fontsize=8)
    pdf.savefig(fig)
    fig.savefig(out/f'page_{page:02d}.png',dpi=110)
    fig.clear()
 assert len(manifest)==len(rows) and len({r['source'] for r in manifest})==len(rows)
 with (out/'contents.csv').open('w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(manifest[0]));writer.writeheader();writer.writerows(manifest)
 (out/'README.md').write_text(f"""# Good galaxy spectral atlas

{len(rows)} spectra, four per page, {page} pages. Includes all catalog Good/Galaxy spectra except the source explicitly described as a star in its human notes. Repeated observations retained.

Categories, assigned in this order:

1. multiple good emission lines: source appears in reports/precise_galaxy_lines/precise_lines.csv. Membership uses the unique source IDs in that table, with no new emission-line selection. Sorted by increasing catalog best-fit redshift.
2. Other, w secure redshift: remaining sources with believable_redshift=True in metadata/redshift_review_decisions.json. Sorted by increasing catalog best-fit redshift.
3. everthing else: all remaining sources. Retains decreasing catalog median fν over 2.5–3.5 µm ordering.

The first category has precedence over the second. Secure redshift here means the existing human believable-redshift judgment; no new judgment is made. No EW or S/N threshold assigns categories. Plotted fluxes, uncertainties, and models come directly from saved review tables; no refitting. contents.csv records category, ordering, page, row, confidence, and classification basis. Previous EW-based export retained in previous_ew_split/.
""")
 print(json.dumps(dict(pdf=str(pdfpath),pages=page,counts={k:len(v) for k,v in groups.items()})))
if __name__=='__main__':main()
