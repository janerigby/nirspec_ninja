"""Inspect native CAL exposures at a saved source position, without modifying inputs."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from stdatamodels.jwst import datamodels
from scipy.ndimage import map_coordinates


def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('review',type=Path);p.add_argument('cal',type=Path);p.add_argument('--crf',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
 d=json.loads(a.review.read_text())
 with datamodels.open(d['s2d']) as s,datamodels.open(a.cal) as m:
  xx=np.arange(s.data.shape[1]);ww=np.array(s.meta.wcs(xx,np.full_like(xx,34))[2]);cols=np.flatnonzero((ww>=3.3)&(ww<=4.5));xs=xx[cols];ws=ww[cols]
  yy,xx2=np.meshgrid(np.arange(s.data.shape[0]),xs,indexing='ij');sky=s.meta.wcs(xx2,yy)
  fig,axs=plt.subplots(3,3,figsize=(15,10),layout='constrained');fig2,ax2=plt.subplots(3,3,figsize=(15,10),layout='constrained');fig3,ax3=plt.subplots(2,1,figsize=(12,8),layout='constrained')
  records=[];stack=[]
  for i,e in enumerate(m.exposures):
   nx,ny=e.meta.wcs.invert(*sky);data=np.array(e.data,float);err=np.array(e.err,float);dq=np.array(e.dq);good=np.isfinite(data)&np.isfinite(err)&(err>0)&((dq&1)==0)
   bg=np.nanmedian(np.where(good,data,np.nan),axis=0);res=np.where(good,data-bg,np.nan)
   ax=axs.flat[i];ax.imshow(res,origin='lower',vmin=-.05,vmax=.15,cmap='RdBu_r',aspect='auto');ax.set_xlim(np.nanmin(nx)-4,np.nanmax(nx)+4)
   for row in [30.449,34,37.542]:
    ra,dec,w=s.meta.wcs(xs,np.full_like(xs,row,dtype=float));tx,ty=e.meta.wcs.invert(ra,dec,w);ax.plot(tx,ty,color='lime' if row==34 else 'orange',lw=1)
   ax.set_title(f"{i+1}: {e.meta.filename[16:29]} nod {e.meta.dither.position_number}",fontsize=9);ax.set(xlabel='Native cutout x (zero-based)',ylabel='Native cutout y (zero-based)')
   # Display interpolation only; a diagnostic, not a new extraction.
   aligned=map_coordinates(res,[ny,nx],order=1,mode='constant',cval=np.nan,prefilter=False);stack.append(aligned)
   ax=ax2.flat[i];ax.imshow(aligned,origin='lower',aspect='auto',extent=[ws[0],ws[-1],-.5,s.data.shape[0]-.5],vmin=-.05,vmax=.15,cmap='RdBu_r');ax.axhline(34,color='lime',lw=.8);ax.set_title(f"{i+1}: nod {e.meta.dither.position_number}",fontsize=9);ax.set(xlabel='Wavelength (µm)',ylabel='S2D spatial row')
   row=34;ra,dec,w=s.meta.wcs(xs,np.full_like(xs,row));tx,ty=e.meta.wcs.invert(ra,dec,w)
   spec=np.nanmean(aligned[31:38],axis=0);ax3[0].plot(ws,spec,label=f'{i+1} / nod {e.meta.dither.position_number}',lw=.8)
   bands={}
   for lo,hi in [(3.5,3.7),(3.85,4.05),(4.05,4.2),(4.3,4.5)]:
    mask=(ws>=lo)&(ws<hi);bands[f'{lo}-{hi}']=float(np.nanmean(spec[mask]))
   source=(ny>=0)&(ny<data.shape[0]-1)&(yy>=31)&(yy<=37)
   sample_y=np.clip(np.rint(np.nan_to_num(ny,nan=0)).astype(int),0,data.shape[0]-1);sample_x=np.clip(np.rint(np.nan_to_num(nx,nan=0)).astype(int),0,data.shape[1]-1)
   flags=dq[sample_y,sample_x];region=source&(ww[cols][None,:]>=3.5)&(ww[cols][None,:]<=4.2)
   records.append(dict(extension=i+1,filename=e.meta.filename,nod=int(e.meta.dither.position_number),center_native_y=[float(np.nanmin(ty)),float(np.nanmax(ty))],band_excess_MJy_sr=bands,source_flag_fractions={str(bit):float(np.mean((flags[region]&bit)!=0)) for bit in [1,2,4,32768,33554432]}))
  for nod in [1,2,3]:
   v=[stack[i] for i,r in enumerate(records) if r['nod']==nod];med=np.nanmedian(v,axis=0);ax3[1].plot(ws,np.nanmean(med[31:38],axis=0),label=f'nod {nod}')
  for ax in ax3:
   ax.set(xlabel='Wavelength (µm)',ylabel='Mean aperture excess (MJy/sr)');ax.legend(fontsize=8,ncol=3);ax.axhline(0,color='.5',lw=.5)
  fig.suptitle('Native CAL: column-median subtracted; green = source center, orange = aperture')
  fig2.suptitle('CAL exposures mapped to S2D sky coordinates — display interpolation only')
  fig3.suptitle('Independent CAL check: column-median background; rows 31–37 in sky coordinates')
  for f,name in [(fig,'native_cal'),(fig2,'aligned_cal'),(fig3,'cal_spectra')]:f.savefig(a.output/(name+'.png'),dpi=150);plt.close(f)
  (a.output/'cal_region_metrics.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))
  if a.crf:
   with datamodels.open(a.crf) as crf:
    assert len(crf.exposures)==len(m.exposures)
    fig,axes=plt.subplots(2,1,figsize=(12,6),layout='constrained',sharex=True);stats=[]
    for index,ax in zip([1,3],axes):
     e=m.exposures[index];c=crf.exposures[index]
     assert e.data.shape==c.data.shape
     assert e.meta.filename==c.meta.filename
     nx,ny=e.meta.wcs.invert(*sky)
     flags=map_coordinates(((c.dq&16)!=0).astype(float),[ny,nx],order=0,mode='constant',cval=np.nan,prefilter=False)
     ax.pcolormesh(ws,np.arange(s.data.shape[0]),flags,shading='nearest',cmap='Reds',vmin=0,vmax=1)
     ax.set(ylim=(29,40),xlim=(3.3,4.5),ylabel='S2D spatial row',title=f"CAL {index+1}: {e.meta.filename} — red = CRF OUTLIER")
     ax.axhline(34,color='black',lw=.7)
     bands={}
     for lo,hi in [(3.5,3.7),(3.85,4.05),(4.05,4.2)]:
      selected=(ws>=lo)&(ws<hi);bands[f'{lo}-{hi}']=float(np.nanmean(flags[31:38,selected]))
     stats.append(dict(extension=index+1,filename=e.meta.filename,outlier_fraction_mapped_aperture=bands))
    axes[-1].set_xlabel('Wavelength (µm)');fig.savefig(a.output/'crf_rejection.png',dpi=160);plt.close(fig)
    (a.output/'crf_rejection_metrics.json').write_text(json.dumps(stats,indent=2)+'\n');print('CRF',json.dumps(stats,indent=2))
 # The context bit plane records which exposures actually contributed to each output pixel.
 from astropy.io import fits
 with fits.open(d['s2d']) as h:
  wave=h['WAVELENGTH'].data[34];context=h['CON'].data[0];wht=h['WHT'].data
  fig,axes=plt.subplots(3,1,figsize=(12,9),layout='constrained',sharex=True)
  for i in [1,3]:
   fraction=np.mean((context[31:38]&(1<<i))!=0,axis=0)
   axes[0].plot(wave,fraction,label=f"CAL {i+1}: {records[i]['filename'][13:26]}")
  axes[0].set(ylabel='Fraction of aperture pixels\nwith exposure contributing',ylim=(-.05,1.05));axes[0].legend()
  axes[1].imshow(context[29:40],origin='lower',aspect='auto',extent=[wave[0],wave[-1],28.5,39.5],interpolation='none')
  # Use explicit wavelength sampling for the bit images rather than a linear image axis.
  axes[1].clear()
  axes[1].pcolormesh(wave,np.arange(29,40),(context[29:40]&2)!=0,shading='nearest',cmap='Greys',vmin=0,vmax=1)
  axes[1].set(ylabel='S2D spatial row',title='Bright CAL 2 contributes: black=yes, white=no')
  import pandas as pd
  f=pd.read_csv(d['input'],comment='#');axes[2].plot(f.wave,f.fnu*1e6,color='black');axes[2].set(xlabel='Wavelength (µm)',ylabel='Saved extraction (µJy)',xlim=(3.3,4.5))
  for ax in axes:ax.axvline(3.8,color='tab:red',ls=':',lw=1)
  fig.suptitle('S2D contribution changes coincide with the apparent continuum onset')
  fig.savefig(a.output/'contribution_transition.png',dpi=160);plt.close(fig)
if __name__=='__main__':main()
