"""Rough rest EWs with Halpha, then [O III]+Hbeta, then other identified lines.

Identifications are conditional on the existing galaxy-fit redshift. These
measurements do not alter the independent blind brightest-feature flux table.
"""
import numpy as np
from .spectral_metrics import (_solve,line_profile_ujy,fit_feature,
    rest_equivalent_width_angstrom,FLUX_UNIT)

HALPHA=.656461
COMPLEX=(.486268,.4960295,.500824)
OTHER_LINES=(('[O III] 5008',(.500824,)),('Hβ',(.486268,)),
    ('[O II] blend',(.37285,)),('[S III] 9533',(.95332,)),('[S III] 9071',(.90711,)),
    ('He I 10833',(1.08333,)),('Paβ',(1.28216,)),('Paα',(1.87561,)),
    ('[S II] blend',(.67262,)),('Brγ',(2.16612,)),('Brα',(4.05226,)),('Lyα',(.121567,)))


def choose_priority(halpha,complex_fit,others):
    if halpha is not None:return halpha
    if complex_fit is not None:return complex_fit
    return max(others,key=lambda r:r['flux_cgs']) if others else None


def _complex_fit(wave,flux,error,edges,usable,centers,nominal,factor):
    """Fit independent Hbeta and a fixed-ratio [O III] doublet."""
    centers=np.asarray(centers);fwhm=nominal*factor
    lower=float(np.min(centers-5*fwhm));upper=float(np.max(centers+5*fwhm))
    local=usable&(wave>=lower)&(wave<=upper)
    if local.sum()<14:return None
    probabilities=[];profiles=[];peak_present=False
    for center,width in zip(centers,fwhm):
        profile,prob=line_profile_ujy(wave,edges,center,width)
        if prob[usable].sum()<.95:return None
        profiles.append(profile);probabilities.append(prob)
        peak=usable&(abs(wave-center)<=.5*width)
        left=usable&(wave>=center-2*width)&(wave<=center-width)
        right=usable&(wave>=center+width)&(wave<=center+2*width)
        if peak.any() and left.any() and right.any():
            peak_present |= np.average(flux[peak],weights=1/error[peak]**2)>max(np.median(flux[left]),np.median(flux[right]))
    if not peak_present:return None
    reference=float(np.mean(centers));half=(upper-lower)/2;x=(wave-reference)/half
    continuum=np.column_stack((np.ones_like(wave),x,x*x))
    core=np.any([abs(wave-center)<=1.5*width for center,width in zip(centers,fwhm)],axis=0)
    side=local&~core
    if (side&(wave<centers.min())).sum()<3 or (side&(wave>centers.max())).sum()<3:return None
    accepted=side.copy()
    for _ in range(4):
        base=_solve(continuum[accepted],flux[accepted],error[accepted])
        if base is None:return None
        residual=flux-continuum@base[0];scatter=1.4826*np.median(abs(residual[accepted]-np.median(residual[accepted])))
        keep=side&(abs(residual)<=np.maximum(3*error,3*scatter))
        if keep.sum()<6:break
        if np.array_equal(keep,accepted):break
        accepted=keep
    design=np.column_stack((continuum,profiles[0],profiles[2]+profiles[1]/2.98))
    used=local&(core|accepted);solved=_solve(design[used],flux[used],error[used])
    if solved is None:return None
    coef,cov=solved
    # Allow absent Hbeta; refit with it fixed to zero, rather than subtracting it.
    if coef[3]<0:
        reduced_design=design[:,[0,1,2,4]];solved=_solve(reduced_design[used],flux[used],error[used])
        if solved is None:return None
        reduced_coef,reduced_cov=solved;coef=np.insert(reduced_coef,3,0.);cov=np.zeros((5,5));cov[np.ix_([0,1,2,4],[0,1,2,4])]=reduced_cov
    if coef[4]<=0:return None
    weights=np.array([0.,0.,0.,1.,1+1/2.98]);total=float(weights@coef)
    chi=float(np.sum(((flux[used]-design[used]@coef)/error[used])**2)/max(1,used.sum()-5))
    uncertainty=float(np.sqrt(max(0,weights@cov@weights)*max(1,chi)))
    if uncertainty<=0:return None
    component_fluxes=np.array([coef[3],coef[4]/2.98,coef[4]])
    center=float(np.sum(centers*component_fluxes)/total);xx=(center-reference)/half
    cont=float(coef[0]+coef[1]*xx+coef[2]*xx*xx)
    return dict(flux_cgs=total*FLUX_UNIT,error_cgs=uncertainty*FLUX_UNIT,snr=total/uncertainty,
        center_um=center,continuum_ujy=cont,reduced_chi2=chi,width_factor=float(factor),
        observed_wavelengths_um=centers.tolist(),component_fluxes_cgs=(component_fluxes*FLUX_UNIT).tolist(),
        covered_fraction=float(min(p[usable].sum() for p in probabilities)))


def measure_priority_ew(wave,flux_jy,error_jy,edges,usable,resolving_power,redshift,min_snr=5.,reject=False):
    if reject:return dict(status='human_rejected',best=None,trials=[])
    flux,error=flux_jy*1e6,error_jy*1e6
    usable=usable&np.isfinite(flux)&np.isfinite(error)&(error>0)
    def single(name,rest):
        target=rest*(1+redshift)
        if not wave.min()<=target<=wave.max():return None
        nominal=target/np.interp(target,wave,resolving_power);results=[]
        for offset in (-.3,0.,.3):
            for factor in (1.,1.5,2.):
                r=fit_feature(wave,flux,error,edges,usable,target+offset*nominal,nominal,factor)
                if r and r['flux_cgs']>0 and r['snr']>=min_snr:
                    r.update(feature=name,rest_wavelengths_um=[rest],observed_wavelengths_um=[r['center_um']],
                             continuum_ujy=r['continuum_coefficients'][0]);results.append(r)
        return max(results,key=lambda r:r['snr']) if results else None
    trials=[];h=single('Hα blend',HALPHA)
    if h:
        h['blend_note']='Halpha region may include unresolved [N II]; not a deblended Halpha flux'
        trials.append(h);best=h
    else:
        centers=np.array(COMPLEX)*(1+redshift);candidates=[]
        if centers.min()>=wave.min() and centers.max()<=wave.max():
            nominal=centers/np.interp(centers,wave,resolving_power)
            for shift in (-.3,0.,.3):
                for factor in (1.,1.5,2.):
                    c=_complex_fit(wave,flux,error,edges,usable,centers+shift*nominal[2],nominal,factor)
                    if c and c['snr']>=min_snr:
                        c.update(feature='[O III]+Hβ',rest_wavelengths_um=list(COMPLEX),blend_note='Combined Hbeta and [O III] doublet flux; [O III] 5008/4960 fixed to 2.98');candidates.append(c)
        complex_fit=max(candidates,key=lambda r:r['snr']) if candidates else None
        if complex_fit:trials.append(complex_fit);best=complex_fit
        else:
            # Other doublets are marked blends and use one rough Gaussian.
            others=[]
            for name,rests in OTHER_LINES:
                r=single(name,float(np.mean(rests)))
                if r:others.append(r)
            trials.extend(others);best=choose_priority(None,None,others)
    if not best:return dict(status='no_qualifying_priority_line',best=None,trials=trials)
    best=dict(best);best['rest_ew_A']=rest_equivalent_width_angstrom(best['flux_cgs'],best['continuum_ujy'],best['center_um'],redshift)
    if not np.isfinite(best['rest_ew_A']):best['rest_ew_A']=None
    return dict(status='measured' if best['rest_ew_A'] is not None else 'continuum_unavailable',best=best,trials=trials)
