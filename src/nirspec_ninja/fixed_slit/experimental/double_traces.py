"""Experimental two-trace spatial fits; no changes to released extractions.

Gaussian PSF-plus-intrinsic-width profiles with independent amplitudes and a
linear spatial background per wavelength channel. Model preference is a search
heuristic, not a calibrated probability of a second astrophysical object.
"""
import warnings
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize
from nirspec_ninja.fixed_slit.psf import psf_fwhm_arcsec


def profiles(rows,wave,geometry):
    psf=psf_fwhm_arcsec(np.asarray(wave),'PRISM')
    result=[]
    for center,width in np.asarray(geometry).reshape(-1,2):
        sigma=np.hypot(psf,width)/(.1*np.sqrt(8*np.log(2)))
        result.append(ndtr((rows[:,None]+.5-center)/sigma)-ndtr((rows[:,None]-.5-center)/sigma))
    return result


def linear_fit(data,error,good,wave,geometry):
    rows=np.arange(data.shape[0]);templates=profiles(rows,wave,geometry)
    design=np.stack([np.ones_like(data),np.broadcast_to(((rows-rows.mean())/max(1,len(rows)-1))[:,None],data.shape),*templates],axis=-1).transpose(1,0,2)
    valid=good&np.isfinite(data)&np.isfinite(error)&(error>0)
    weight=np.where(valid,1/np.where(valid,error,1)**2,0.).T
    values=np.where(valid,data,0.).T
    normal=np.einsum('cri,cr,crj->cij',design,weight,design)
    rhs=np.einsum('cri,cr,cr->ci',design,weight,values)
    available=(valid.sum(axis=0)>=len(templates)+4)&np.all(np.isfinite(normal),axis=(1,2))
    covariance=np.full_like(normal,np.nan);coef=np.full(rhs.shape,np.nan);model=np.full_like(data,np.nan)
    indices=np.flatnonzero(available)
    if len(indices):
        # Singular sky/source geometries are excluded rather than regularized.
        condition=np.linalg.cond(normal[indices]);indices=indices[np.isfinite(condition)&(condition<1e10)]
        covariance[indices]=np.linalg.inv(normal[indices]);coef[indices]=np.einsum('cij,cj->ci',covariance[indices],rhs[indices]);model[:,indices]=np.einsum('cri,ci->rc',design[indices],coef[indices])
    chi=np.nansum(np.where(valid,(data-model)/np.where(valid,error,1),0.)**2,axis=0)
    available=np.all(np.isfinite(coef),axis=1)
    return dict(coef=coef,cov=covariance,model=model,chi2=chi,available=available,good=valid,templates=templates,used_pixels=int(valid[:,available].sum()))


def bin_spectrum(data,error,wave,good,native_bin=15):
    images=[];errors=[];waves=[];masks=[]
    for start in range(0,data.shape[1],native_bin):
        sl=slice(start,min(data.shape[1],start+native_bin));g=good[:,sl]&np.isfinite(data[:,sl])&np.isfinite(error[:,sl])&(error[:,sl]>0)
        weights=np.where(g,1/np.where(g,error[:,sl],1)**2,0.);total=weights.sum(axis=1)
        images.append(np.divide(np.sum(np.where(g,data[:,sl],0)*weights,axis=1),total,out=np.full(len(total),np.nan),where=total>0))
        errors.append(np.divide(1.,np.sqrt(total),out=np.full(len(total),np.nan),where=total>0))
        waves.append(float(np.nanmedian(wave[sl])));masks.append((g.sum(axis=1)>=max(2,(sl.stop-start)//3))&(total>0))
    d=np.asarray(images).T;e=np.asarray(errors).T;w=np.asarray(waves);g=np.asarray(masks).T
    keep=np.isfinite(w)&(w>=.65)&(w<=5.3)&(g.sum(axis=0)>=8)
    return d[:,keep],e[:,keep],w[keep],g[:,keep]


def fit_geometry(data,error,wave,good,center_hint):
    b,e,w,g=bin_spectrum(data,error,wave,good);rows=np.flatnonzero(g.any(axis=1))
    if len(rows)<10 or len(w)<8:return dict(status='insufficient_support')
    lo=max(float(rows.min()),center_hint-2.);hi=min(float(rows.max()),center_hint+2.)
    def objective(parameters):
        if len(parameters)==4 and abs(parameters[2]-parameters[0])<2.5:return 1e40
        fit=linear_fit(b,e,g,w,parameters)
        if fit['available'].sum()<8:return 1e40
        return float(fit['chi2'][fit['available']].sum())
    single=minimize(objective,[np.clip(center_hint,lo,hi),.15],method='Nelder-Mead',bounds=[(lo,hi),(0.,1.5)],options=dict(maxiter=100,xatol=.015,fatol=.02))
    one=np.asarray(single.x);coarse=[]
    for center in rows[::1]:
        if abs(center-one[0])<3:continue
        for width in [0.,.15,.4]:
            geo=np.r_[one,float(center),width];coarse.append((objective(geo),geo))
    if not coarse:return dict(status='no_secondary_location')
    best=min(coarse,key=lambda item:item[0]);starts=sorted(coarse,key=lambda item:item[0])[:3];solutions=[]
    for _,geo in starts:
        bounds=[(lo,hi),(0.,1.5),(max(float(rows.min()),geo[2]-1.5),min(float(rows.max()),geo[2]+1.5)),(0.,1.)]
        result=minimize(objective,geo,method='Nelder-Mead',bounds=bounds,options=dict(maxiter=160,xatol=.025,fatol=.03));solutions.append(result)
    two=min(solutions,key=lambda r:r.fun);geometry=np.asarray(two.x);f1=linear_fit(b,e,g,w,one);f2=linear_fit(b,e,g,w,geometry)
    used=f1['available']&f2['available'];npixels=int(g[:,used].sum());nchannels=int(used.sum());chi1=float(f1['chi2'][used].sum());chi2=float(f2['chi2'][used].sum());dof=max(1,npixels-(4*nchannels+4));scale=max(1.,chi2/dof)
    amp=f2['coef'][:,3];variance=f2['cov'][:,3,3]*scale;valid=used&np.isfinite(amp)&(variance>0)
    weight=1/variance[valid];snr=float(np.sum(amp[valid]*weight)/np.sqrt(weight.sum())) if len(weight) else 0.
    perbin=np.divide(amp,np.sqrt(variance),out=np.zeros_like(amp),where=variance>0)
    delta=chi1-chi2;penalty=(nchannels+2)*np.log(max(2,npixels));delta_scaled=delta/scale-penalty
    # Amplitude sign, geometry and persistence guard against arbitrary residual fits.
    candidate=bool(delta_scaled>10 and snr>=5 and (perbin[used]>3).sum()>=3 and abs(geometry[2]-geometry[0])>=2.5)
    return dict(status='ok',single_geometry=one.tolist(),double_geometry=geometry.tolist(),chi2_single=chi1,chi2_double=chi2,noise_scale=scale,delta_bic=delta-penalty,scaled_delta_bic=delta_scaled,secondary_mean_snr=snr,secondary_bins_above_3=int((perbin[used]>3).sum()),secondary_bins_positive=int((amp[used]>0).sum()),wavelength_channels=nchannels,separation_rows=float(abs(geometry[2]-geometry[0])),candidate=candidate,secondary_width_boundary=bool(geometry[3]>.98),primary_width_boundary=bool(geometry[1]>1.48),secondary_at_edge=bool(geometry[2]<rows.min()+1 or geometry[2]>rows.max()-1),optimizer_success=bool(two.success))
