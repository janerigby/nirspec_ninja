"""Flux-conserving profiles; response providers are instrument-independent."""
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
from scipy.ndimage import gaussian_filter1d

C_UM_S = 2.99792458e14
FLUX_UNIT = 1.e-17  # erg s^-1 cm^-2
FWHM_SIGMA = np.sqrt(8*np.log(2))

class GaussianResponse:
    """A scalar/callable resolving power for spectra from any instrument.

    Custom responses implement kernel(center_um, scale, illumination) returning
    Gaussian sigma_um, wavelength offsets_um, and nonnegative normalized weights.
    """
    def __init__(self, resolving_power):
        self.resolving_power = resolving_power
    def kernel(self, center_um, scale=1., illumination='source'):
        r = self.resolving_power(center_um) if callable(self.resolving_power) else self.resolving_power
        if not np.isfinite(r) or r <= 0 or not np.isfinite(scale) or scale <= 0:
            raise ValueError('Resolving power and LSF scale must be positive')
        return center_um/float(r)/FWHM_SIGMA*scale, np.array([0.]), np.array([1.])

def response_kernel(response, center, scale, illumination):
    sigma, shifts, weights = response.kernel(center, scale, illumination)
    shifts, weights = np.asarray(shifts, float), np.asarray(weights, float)
    if (not np.isfinite(sigma) or sigma <= 0 or shifts.ndim != 1
            or weights.shape != shifts.shape or not len(weights)
            or np.any(~np.isfinite(shifts)) or np.any(~np.isfinite(weights))
            or np.any(weights < 0) or weights.sum() <= 0):
        raise ValueError('Invalid spectral-response kernel')
    return float(sigma), shifts, weights/weights.sum()

def gaussian_probability(edges, center, kernel):
    sigma, shifts, weights = kernel
    return (ndtr((edges[:,1,None]-center-shifts)/sigma)
            - ndtr((edges[:,0,None]-center-shifts)/sigma)) @ weights

def probability_to_ujy(edges, probability):
    """Bin mean fnu for a unit integrated flux of 1e-17 cgs.

    Exact frequency-bin widths preserve integral fnu dnu = integral flam dlambda.
    """
    delta_nu = C_UM_S*(1/edges[:,0]-1/edges[:,1])
    return probability*1.e12/delta_nu

def drude_probability(edges, center, width, asymmetry, grid, kernel,
                      normalization_bounds=(1e-6,100.)):
    """Asymmetric I_nu Drude converted to unit-integral F_lambda, then convolved.

    Donnan et al. (2024), equations 16--17. Width is the gamma0 parameter in
    microns; it is not a Gaussian sigma. Normalization bounds are configurable.
    """
    def shape(wave):
        gamma = 2*width/(1+np.exp(np.clip(asymmetry*(wave-center),-700,700)))
        q = (gamma/center)**2
        return q/((wave/center-center/wave)**2+q)/wave**2
    if center <= 0 or width <= 0:
        raise ValueError('Drude center and width must be positive')
    lo, hi = normalization_bounds
    points = [v for v in (center-.1,center,center+.1) if lo < v < hi]
    norm = quad(shape,lo,hi,points=points,epsabs=1e-9)[0]
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError('Unable to normalize Drude profile')
    sigma, shifts, weights = kernel
    dx = float(grid[1]-grid[0])
    smooth = gaussian_filter1d(shape(grid)/norm,sigma/dx,mode='constant',truncate=6.)
    convolved = np.zeros_like(grid)
    for shift, weight in zip(shifts,weights):
        convolved += weight*np.interp(grid-shift,grid,smooth,left=0,right=0)
    cdf = np.r_[0,np.cumsum((convolved[1:]+convolved[:-1])*.5*dx)]
    return np.interp(edges[:,1],grid,cdf)-np.interp(edges[:,0],grid,cdf)
