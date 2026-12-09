"""Show native exposure pixels rejected by competing outlier references.

Uses the archived rank10 comparison and verifies its masks before visualization.
Decomposes flux differences at fixed extraction geometry; no inputs are edited.
"""
from contextlib import ExitStack
from pathlib import Path
import json
import csv as csvlib
import hashlib
import warnings
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import AsinhNorm
from matplotlib.lines import Line2D
from stdatamodels.jwst import datamodels as dm
from scipy.ndimage import map_coordinates
import compare_outlier_reference_weights as test
from nirspec_ninja.fixed_slit.source_cal import footprint_geometry
from nirspec_ninja.fixed_slit.cal_artifacts import apply_cal_artifacts
from nirspec_ninja.fixed_slit.source_extraction import smooth_source_background
from nirspec_ninja.subtract_background.fs_background import SlitPixels,spatial_pixel_mask

ROOT=Path('/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL')
COMPARISON=ROOT/'weight_comparison_registered'
MANIFEST=ROOT/'sample_calv2/2023-10-14_VID01212008001_s400a1_s000000003/source_rank10_cal_extraction.json'
OUTPUT=COMPARISON/'rank10_pixel_rejection'


def terms(model,geometry,excluded,smoothing):
    data=np.asarray(model.data,float);err=np.asarray(model.err,float)
    y=np.arange(data.shape[0])[:,None]
    lo=np.asarray(geometry['lower_rows'],float);hi=np.asarray(geometry['upper_rows'],float)
    aperture=np.nan_to_num(np.maximum(0,np.minimum(y+.5,hi)-np.maximum(y-.5,lo)))
    good=np.isfinite(data)&np.isfinite(model.wavelength)&np.isfinite(err)&(err>0)&(model.wht>0)&~excluded[:,None]
    source=aperture>0;weights=aperture*good;area=weights.sum(axis=0)
    b=np.zeros(data.shape[0],bool);b[geometry['background_rows']]=True;bg=good&b[:,None]
    ivar=np.divide(1.,err**2,out=np.zeros_like(err),where=bg);den=ivar.sum(axis=0)
    raw=np.divide((np.where(bg,data,0)*ivar).sum(axis=0),den,out=np.full(data.shape[1],np.nan),where=(bg.sum(axis=0)>=2)&(den>0))
    wave=np.nanmedian(np.where(good&source,np.asarray(model.wavelength,float),np.nan),axis=0)
    smooth=smooth_source_background(wave,raw,'PRISM',smoothing)
    return wave,(weights*np.where(good,data,0)).sum(axis=0),area*smooth


def main():
    OUTPUT.mkdir(exist_ok=True)
    d=json.loads(MANIFEST.read_text());group=next(g for g in d['groups'] if g['selected'])
    cal=Path(group['members'][0]['input'])
    assert hashlib.sha256(cal.read_bytes()).hexdigest()==d['input_sha256'][str(cal)]
    csv=Path(group['extraction']['output']);geometry=json.loads(csv.with_name(csv.stem+'_aperture.json').read_text())
    stats=[];pixels=[];policies=['ivm_no_cutoff','exptime'];flags={}
    with ExitStack() as stack:
        base=test.load_group(cal,group,stack)
        native_original_flags=[m.dq.copy() for m in base]
        geo=footprint_geometry([m.meta.wcsinfo.s_region for m in base])
        cal_report=apply_cal_artifacts(list(base))
        baseline=test.resample(base);stack.callback(baseline.close)
        slit=SlitPixels(base[0].name,baseline.data,baseline.wavelength,baseline.err,None)
        _,excluded=spatial_pixel_mask(slit,d['settings']['clip_nan'])
        wave,baseline_flux,baseline_error=test.frozen_spectrum(baseline,geometry,excluded,d['settings']['prism_smoothing_um'])
        parts={}
        for policy in policies:
            archived=np.load(COMPARISON/f'real_10_{policy}_flags.npz')
            flags[policy]=[archived[f'e{i}'] for i in range(len(base))]
            models=test.clone(base)
            _,_,_,fresh=test.reject(models,policy)
            for before,after in zip(flags[policy],fresh):np.testing.assert_array_equal(before,after)
            result=test.resample(models)
            w,flux,error=test.frozen_spectrum(result,geometry,excluded,d['settings']['prism_smoothing_um'])
            saved=np.load(COMPARISON/f'real_10_{policy}_spectra.npz')
            np.testing.assert_allclose(flux,saved['flux'],rtol=1e-8,atol=1e-12,equal_nan=True)
            parts[policy]=terms(result,geometry,excluded,d['settings']['prism_smoothing_um'])
            result.close();models.close()
        # Native pixel centers mapped to fixed extraction aperture/background.
        mapped=[];display=[]
        lower=np.asarray(geometry['lower_rows'],float);upper=np.asarray(geometry['upper_rows'],float)
        background=np.zeros(baseline.data.shape[0],bool);background[geometry['background_rows']]=True
        for i,m in enumerate(base):
            yy,xx=np.indices(m.data.shape);world=m.meta.wcs(xx,yy);ox,oy=baseline.meta.wcs.invert(*world)
            lo=np.interp(ox,np.arange(len(lower)),lower,left=np.nan,right=np.nan)
            hi=np.interp(ox,np.arange(len(upper)),upper,left=np.nan,right=np.nan)
            source=(oy>=lo)&(oy<=hi)
            rr=np.clip(np.rint(np.nan_to_num(oy,nan=-1)).astype(int),0,len(background)-1)
            bg=background[rr]&np.isfinite(oy)&(oy>=0)&(oy<len(background))
            band=np.isfinite(m.wavelength)&(m.wavelength>=2.5)&(m.wavelength<=4.)
            f1,f2=flags['ivm_no_cutoff'][i],flags['exptime'][i]
            record=dict(exposure=m.meta.filename,nod=int(m.meta.dither.position_number),
                shared_source_pixels=int((band&source&f1&f2).sum()),
                ivm_only_source_pixels=int((band&source&f1&~f2).sum()),
                exptime_only_source_pixels=int((band&source&f2&~f1).sum()),
                shared_background_pixels=int((band&bg&f1&f2).sum()),
                ivm_only_background_pixels=int((band&bg&f1&~f2).sum()),
                exptime_only_background_pixels=int((band&bg&f2&~f1).sum()))
            stats.append(record);mapped.append((ox,oy,source,bg))
            for y,x in zip(*np.where((f1|f2)&band)):
                pixels.append(dict(exposure=m.meta.filename,nod=int(m.meta.dither.position_number),
                    detector_x_one_based=int(x+m.xstart),detector_y_one_based=int(y+m.ystart),
                    wavelength_um=float(m.wavelength[y,x]),
                    region='source' if source[y,x] else 'background' if bg[y,x] else 'other',
                    rejected_ivm=bool(f1[y,x]),rejected_exptime=bool(f2[y,x])))
            valid=np.isfinite(m.data)&((m.dq&1)==0)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore',RuntimeWarning)
                column_background=np.nanmedian(np.where(valid,m.data,np.nan),axis=0)
            signal=m.data-column_background
            cols=np.flatnonzero(np.any((m.wavelength>=2.3)&(m.wavelength<=4.15),axis=0))
            x0,x1=cols.min(),cols.max()+1
            display.append((signal,x0,x1))
        # One row per exposure. All mask views use exactly the same raw CAL image.
        fig=Figure(figsize=(18,11),layout='constrained');FigureCanvasAgg(fig);axes=fig.subplots(3,3)
        fig2=Figure(figsize=(16,10),layout='constrained');FigureCanvasAgg(fig2);diffaxes=fig2.subplots(3,1)
        order=sorted(range(len(base)),key=lambda i:base[i].meta.filename)
        display_values=np.concatenate([signal[:,x0:x1][np.isfinite(signal[:,x0:x1])]
                                       for signal,x0,x1 in display])
        norm=AsinhNorm(linear_width=.08,vmin=-.05,vmax=float(np.percentile(display_values,99.5)))
        core=Figure(figsize=(16,8),layout='constrained');FigureCanvasAgg(core);coreaxes=core.subplots(3,1)
        labels=['CAL before generic rejection','IVM reference, cutoff disabled','Exposure-time reference, cutoff 0.7']
        for row,i in enumerate(order):
            m=base[i];signal,x0,x1=display[i];xs=np.arange(x0,x1);ox,oy,source,bg=mapped[i]
            f1,f2=flags['ivm_no_cutoff'][i],flags['exptime'][i]
            # Source boundaries in native detector coordinates, evaluated through the sky WCS.
            column_wave=np.nanmedian(baseline.wavelength,axis=0);indices=np.flatnonzero((column_wave>=2.3)&(column_wave<=4.15))
            bounds=[]
            for curve in [lower,upper]:
                sky=baseline.meta.wcs(indices,curve[indices]);bx,by=m.meta.wcs.invert(*sky);bounds.append((bx,by))
            for col,ax in enumerate(axes[row]):
                ax.imshow(signal[:,x0:x1],origin='lower',aspect='auto',extent=(x0-.5,x1-.5,-.5,m.data.shape[0]-.5),cmap='gray_r',norm=norm,interpolation='none')
                ax.contour(bg[:,x0:x1].astype(float),levels=[.5],colors=['#139b51'],linewidths=.6,origin='lower',extent=(x0-.5,x1-.5,-.5,m.data.shape[0]-.5))
                for bx,by in bounds:ax.plot(bx,by,color='#ff9d00',lw=1)
                if col:
                    mask=(f1 if col==1 else f2).copy();mask[:,:x0]=False;mask[:,x1:]=False
                    y,x=np.where(mask);ax.scatter(x,y,s=17,marker='s',facecolors='none',edgecolors='#e52836',linewidths=.7)
                if row==0:ax.set_title(labels[col],fontsize=12)
                ax.set(xlim=(x0-.5,x1-.5),ylim=(-.5,m.data.shape[0]-.5),xlabel='Detector X (one-based)',ylabel=f"Nod {m.meta.dither.position_number} · {m.meta.filename[13:26]}\nDetector Y (one-based)")
                xt=np.linspace(x0,x1-1,5);ax.set_xticks(xt,labels=[str(int(round(x+m.xstart))) for x in xt])
                yt=np.arange(0,m.data.shape[0],10);ax.set_yticks(yt,labels=[str(int(y+m.ystart)) for y in yt])
                # Top scale gives wavelength at the source center; CAL pixels are not resampled.
                if row==0:
                    secondary=ax.secondary_xaxis('top');center=float(np.nanmedian(oy[source])) if source.any() else m.data.shape[0]/2
                    # Derive native source row from the trace rather than sky-grid row.
                    trace_y=np.nanmedian(np.where(source,np.indices(source.shape)[0],np.nan))
                    native_wave=m.wavelength[int(round(trace_y))]
                    ticks=[float(np.interp(w,native_wave[np.isfinite(native_wave)],np.flatnonzero(np.isfinite(native_wave)))) for w in [2.5,3.,3.5,4.]]
                    secondary.set_xticks(ticks,labels=['2.5','3.0','3.5','4.0']);secondary.set_xlabel('Approx. wavelength (µm)')
            ax=diffaxes[row];ax.imshow(signal[:,x0:x1],origin='lower',aspect='auto',extent=(x0-.5,x1-.5,-.5,m.data.shape[0]-.5),cmap='gray_r',norm=norm,interpolation='none')
            for mask,color,label in [(f1&f2,'#8a8a8a','Both'),(f1&~f2,'#1376b5','IVM only'),(f2&~f1,'#ed7400','Exposure time only')]:
                y,x=np.where(mask&(np.indices(mask.shape)[1]>=x0)&(np.indices(mask.shape)[1]<x1));ax.scatter(x,y,s=22,marker='s',facecolors='none',edgecolors=color,linewidths=.9,label=label)
            for bx,by in bounds:ax.plot(bx,by,color='#ff9d00',lw=1)
            ax.set(xlim=(x0-.5,x1-.5),ylim=(-.5,m.data.shape[0]-.5),title=f"{m.meta.filename} — nod {m.meta.dither.position_number}",xlabel='Detector X (one-based)',ylabel='Detector Y (one-based)')
            xt=np.linspace(x0,x1-1,6);ax.set_xticks(xt,labels=[str(int(round(x+m.xstart))) for x in xt]);yt=np.arange(0,m.data.shape[0],10);ax.set_yticks(yt,labels=[str(int(y+m.ystart)) for y in yt]);ax.legend(loc='lower left',fontsize=9,ncol=3)
            ax=coreaxes[row]
            ax.imshow(signal[:,x0:x1],origin='lower',aspect='auto',extent=(x0-.5,x1-.5,-.5,m.data.shape[0]-.5),cmap='gray_r',norm=norm,interpolation='none')
            for mask,color,label in [(f1&f2,'#d82835','Both methods'),(f1&~f2,'#1376b5','IVM only'),(f2&~f1,'#ed7400','Exposure time only')]:
                y,x=np.where(mask&(np.indices(mask.shape)[1]>=x0)&(np.indices(mask.shape)[1]<x1));ax.scatter(x,y,s=28,marker='s',facecolors='none',edgecolors=color,linewidths=1,label=label)
            finite_bounds=np.concatenate([by[np.isfinite(by)] for bx,by in bounds])
            ylo,yhi=float(finite_bounds.min()-2),float(finite_bounds.max()+2)
            for bx,by in bounds:ax.plot(bx,by,color='#109b51',lw=1,ls='--')
            ax.set(xlim=(x0-.5,x1-.5),ylim=(ylo,yhi),title=f"{m.meta.filename} — nod {m.meta.dither.position_number}",xlabel='Approx. wavelength (µm)',ylabel='Detector Y (one-based)')
            native_row=int(np.nanmedian(np.where(source,np.indices(source.shape)[0],np.nan)))
            native_wave=m.wavelength[native_row];finite=np.isfinite(native_wave)&(native_wave>0)
            ticks=[float(np.interp(w,native_wave[finite],np.flatnonzero(finite))) for w in [2.5,3.,3.5,4.]]
            ax.set_xticks(ticks,labels=['2.5','3.0','3.5','4.0'])
            yt=np.arange(np.ceil(ylo),np.floor(yhi)+1,2);ax.set_yticks(yt,labels=[str(int(y+m.ystart)) for y in yt]);ax.legend(loc='upper right',fontsize=8,ncol=3)
        fig.suptitle('Rank 10 / S400A1 — red squares: generic rejection; orange lines: source aperture; green: background regions\nSame native CAL signal in every column; column median subtracted for display only',fontsize=13)
        fig.savefig(OUTPUT/'native_rejection_by_exposure.png',dpi=160);fig.clear()
        fig2.suptitle('Which pixels differ between methods? Same native CAL pixels, no display resampling',fontsize=14)
        fig2.savefig(OUTPUT/'differential_rejection.png',dpi=160);fig2.clear()
        core.suptitle('Source-core pixels rejected in each exposure — dashed green lines bound the extraction aperture',fontsize=14)
        core.savefig(OUTPUT/'source_core_rejection.png',dpi=160);core.clear()
        w,s1,b1=parts['ivm_no_cutoff'];_,s2,b2=parts['exptime']
        source_delta=s1-s2;bg_delta=-(b1-b2);total=source_delta+bg_delta
        archived1=np.load(COMPARISON/'real_10_ivm_no_cutoff_spectra.npz');archived2=np.load(COMPARISON/'real_10_exptime_spectra.npz')
        np.testing.assert_allclose(total,archived1['flux']-archived2['flux'],rtol=1e-8,atol=1e-10,equal_nan=True)
        fig3=Figure(figsize=(13,7),layout='constrained');FigureCanvasAgg(fig3);ax=fig3.subplots(2,1,sharex=True)
        ax[0].plot(w,100*total/baseline_flux,color='black',label='Net extracted-flux difference')
        ax[0].plot(w,100*source_delta/baseline_flux,color='#1376b5',label='Source-aperture sum contribution')
        ax[0].plot(w,100*bg_delta/baseline_flux,color='#139b51',label='Subtracted-background contribution')
        ax[0].set(ylabel='IVM minus exposure time\n(% of baseline)',title='Where does the extracted-flux difference come from?');ax[0].legend(fontsize=9);ax[0].axhline(0,color='.5',lw=.5)
        for policy,color in [('ivm_no_cutoff','#1376b5'),('exptime','#ed7400')]:
            counts=np.zeros(len(w))
            for i,m in enumerate(base):
                mask=flags[policy][i]&mapped[i][2];x,y=mapped[i][:2]
                valid=mask&np.isfinite(x)&(x>=0)&(x<len(w))
                np.add.at(counts,np.clip(np.rint(x[valid]).astype(int),0,len(w)-1),1)
            ax[1].step(w,counts,where='mid',color=color,label=policy)
        ax[1].set(xlabel='Wavelength (µm)',ylabel='Rejected source pixel centers\n(all three exposures)',xlim=(2.3,4.15));ax[1].legend(fontsize=9)
        fig3.savefig(OUTPUT/'flux_difference_components.png',dpi=160);fig3.clear()
        selected=(w>=2.5)&(w<=4.)&np.isfinite(total)&np.isfinite(baseline_flux)
        summary=dict(source='VID01212008001/S400A1',transverse_span_arcsec=float(np.ptp(geo['centers'])),
            slit_width_arcsec=float(np.mean(geo['widths'])),input_sha256=d['input_sha256'],
            masks_reproduced_exactly=True,aperture_and_background_frozen=True,cal_detector=cal_report['status'],
            native_counts_2p5_4_um=stats,
            rms_difference_percent=dict(source=float(np.sqrt(np.mean((100*source_delta[selected]/baseline_flux[selected])**2))),
                background=float(np.sqrt(np.mean((100*bg_delta[selected]/baseline_flux[selected])**2)))),
            maximum_difference_percent=float(np.max(abs(100*total[selected]/baseline_flux[selected]))))
        (OUTPUT/'metrics.json').write_text(json.dumps(summary,indent=2)+'\n')
        if pixels:
            with (OUTPUT/'rejected_pixels_2p5_4um.csv').open('w',newline='') as handle:
                writer=csvlib.DictWriter(handle,fieldnames=list(pixels[0]));writer.writeheader();writer.writerows(pixels)
        np.savez_compressed(OUTPUT/'flux_difference_components.npz',wave=w,source=source_delta,background=bg_delta,total=total,baseline=baseline_flux)
        print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
