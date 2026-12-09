"""Exploratory 1D continuum and blind emission-feature measurements.

Line fluxes use bin-integrated Gaussian F_lambda profiles plus a local quadratic
F_nu continuum. Unresolved blends are measured together, without redshift input.
"""
import numpy as np
from scipy.special import ndtr
from scipy.signal import find_peaks

C_UM_S = 2.99792458e14
FLUX_UNIT = 1.e-17  # erg s^-1 cm^-2
FWHM_SIGMA = np.sqrt(8*np.log(2))


def line_profile_ujy(wave, edges, center, fwhm):
    """Native-bin mean F_nu for an integrated Gaussian flux of 1e-17 cgs."""
    sigma = fwhm/FWHM_SIGMA
    probability = ndtr((edges[:,1]-center)/sigma)-ndtr((edges[:,0]-center)/sigma)
    flambda = FLUX_UNIT*probability/(edges[:,1]-edges[:,0])
    return flambda*wave**2/C_UM_S/1.e-23*1.e6, probability


def median_band_fnu(wave, flux_jy, lo=2.5, hi=3.5):
    band = np.isfinite(wave)&(wave>=lo)&(wave<=hi)
    valid = band&np.isfinite(flux_jy)
    return (float(np.median(flux_jy[valid])) if valid.any() else np.nan,
            int(valid.sum()), int(band.sum()))


def rest_equivalent_width_angstrom(line_flux_cgs, continuum_ujy, observed_um, redshift):
    """Approximate rest EW using the continuum at the observed feature center."""
    if (not np.isfinite([line_flux_cgs,continuum_ujy,observed_um,redshift]).all()
            or line_flux_cgs<=0 or continuum_ujy<=0 or observed_um<=0 or redshift<0):
        return np.nan
    continuum_per_um = continuum_ujy*1.e-6*1.e-23*C_UM_S/observed_um**2
    return float(line_flux_cgs/continuum_per_um*1.e4/(1+redshift))


def _solve(design, values, errors):
    weighted = design/errors[:,None]
    scales = np.linalg.norm(weighted,axis=0)
    if np.any(scales<=0):
        return None
    normalized = weighted/scales
    solution,_,rank,_ = np.linalg.lstsq(normalized,values/errors,rcond=None)
    if rank!=design.shape[1]:
        return None
    covariance = np.linalg.inv(normalized.T@normalized)/np.outer(scales,scales)
    return solution/scales, covariance


def fit_feature(wave, flux_ujy, error_ujy, edges, usable, center, nominal_fwhm, width_factor):
    fwhm = nominal_fwhm*width_factor
    half = max(6*nominal_fwhm,4*fwhm)
    local = usable&(np.abs(wave-center)<=half)
    core = np.abs(wave-center)<=1.5*fwhm
    side = local&~core
    if (local.sum()<12 or (side&(wave<center)).sum()<3
            or (side&(wave>center)).sum()<3):
        return None
    peak = usable&(np.abs(wave-center)<=.5*fwhm)
    left = usable&(wave>=center-2*fwhm)&(wave<=center-fwhm)
    right = usable&(wave>=center+fwhm)&(wave<=center+2*fwhm)
    if not peak.any() or not left.any() or not right.any():
        return None
    peak_level = np.average(flux_ujy[peak],weights=1/error_ujy[peak]**2)
    if peak_level<=max(np.median(flux_ujy[left]),np.median(flux_ujy[right])):
        return None
    profile, probability = line_profile_ujy(wave,edges,center,fwhm)
    coverage = float(probability[usable].sum())
    if coverage<.95:
        return None
    x = (wave-center)/half
    continuum = np.column_stack((np.ones_like(wave),x,x*x))
    accepted = side.copy()
    # Clip sideband contaminants only; the candidate's core is never clipped.
    for _ in range(4):
        solved = _solve(continuum[accepted],flux_ujy[accepted],error_ujy[accepted])
        if solved is None:
            return None
        residual = flux_ujy-continuum@solved[0]
        scatter = 1.4826*np.median(np.abs(residual[accepted]-np.median(residual[accepted])))
        keep = side&(np.abs(residual)<=np.maximum(3*error_ujy,3*scatter))
        if (keep&(wave<center)).sum()<3 or (keep&(wave>center)).sum()<3:
            return None
        if np.array_equal(keep,accepted):
            break
        accepted = keep
    used = local&(core|accepted)
    design = np.column_stack((continuum,profile))
    solved = _solve(design[used],flux_ujy[used],error_ujy[used])
    if solved is None:
        return None
    coefficients,covariance = solved
    model = design@coefficients
    dof = int(used.sum())-4
    chi2 = float(np.sum(((flux_ujy[used]-model[used])/error_ujy[used])**2))
    reduced = chi2/dof
    uncertainty = float(np.sqrt(max(0.,covariance[3,3])*max(1.,reduced)))
    if uncertainty<=0 or not np.isfinite(uncertainty):
        return None
    return dict(center_um=float(center),fwhm_um=float(fwhm),width_factor=float(width_factor),
                flux_cgs=float(coefficients[3]*FLUX_UNIT),error_cgs=uncertainty*FLUX_UNIT,
                snr=float(coefficients[3]/uncertainty),reduced_chi2=reduced,
                covered_fraction=coverage,fit_bins=int(used.sum()),half_window_um=float(half),
                continuum_coefficients=coefficients[:3].tolist())


def brightest_feature(wave, flux_jy, error_jy, edges, usable, resolving_power, min_snr=5.):
    """Search all usable native bins, then select the brightest detected feature.

    Formal S/N includes a local reduced-chi-square error inflation. It is not a
    blind-search false-positive probability. A two-sided observed peak and at
    least 95% unmasked profile coverage are required. Widths span 1–3 times the
    adopted point-source instrumental FWHM.
    """
    flux,error = flux_jy*1.e6,error_jy*1.e6
    usable = usable&np.isfinite(flux)&np.isfinite(error)&(error>0)
    nominal = wave/np.asarray(resolving_power)
    factors = (1.,1.5,2.,3.)
    bank = [None]*len(wave)
    for index in np.flatnonzero(usable):
        if not np.isfinite(nominal[index]) or nominal[index]<=0:
            continue
        results = [fit_feature(wave,flux,error,edges,usable,wave[index],nominal[index],factor)
                   for factor in factors]
        results = [r for r in results if r is not None and r['flux_cgs']>0]
        if results:
            bank[index] = max(results,key=lambda r:r['snr'])
    scores = np.array([r['snr'] if r else -np.inf for r in bank])
    peaks = find_peaks(scores)[0]
    if np.isfinite(scores).any():
        peaks = np.unique(np.r_[peaks,int(np.argmax(scores))])
    candidates = []
    for index in peaks:
        if bank[index] is None:
            continue
        best = bank[index]
        spacing = edges[index,1]-edges[index,0]
        # Refine sub-bin centroid and width only for local search maxima.
        for offset in (-.4,-.2,0.,.2,.4):
            for factor in sorted(set([best['width_factor'],*factors])):
                trial = fit_feature(wave,flux,error,edges,usable,wave[index]+offset*spacing,nominal[index],factor)
                if trial and trial['flux_cgs']>0 and trial['snr']>best['snr']:
                    best = trial
        candidates.append(best)
    detections = [r for r in candidates if r['snr']>=min_snr]
    # Suppress repeated fits to the same observed feature.
    distinct = []
    for candidate in sorted(detections,key=lambda r:-r['snr']):
        if not any(abs(candidate['center_um']-r['center_um'])<max(candidate['fwhm_um'],r['fwhm_um']) for r in distinct):
            distinct.append(candidate)
    chosen = max(distinct,key=lambda r:r['flux_cgs']) if distinct else None
    return dict(status='detected' if chosen else 'no_detection_above_threshold',best=chosen,
                strongest_candidate=max(candidates,key=lambda r:r['snr']) if candidates else None,
                detected_features=len(distinct),min_snr=float(min_snr),searched_native_bins=int(usable.sum()))
