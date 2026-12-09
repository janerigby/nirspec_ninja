"""Measured PRISM spectral resolution and illumination-dependent kernels.

A kernel is (Gaussian sigma in microns, wavelength offsets, normalized weights).
It can be consumed by line_fitting or another spectral forward model.
"""
from functools import lru_cache
from importlib.resources import files
import json
import numpy as np
from .dispersion import prism_dispersion

FWHM_SIGMA = np.sqrt(8*np.log(2))

@lru_cache(maxsize=1)
def calibration():
    return json.loads(files(__package__).joinpath('data/prism_resolution.json').read_text())

# Retain exact legacy coefficients/import behavior for existing redshift callers.
PRISM_R = {case: {slit: tuple(coeff) for slit, coeff in table.items()}
           for case, table in calibration()['legacy_fixed_slit'].items()}

def prism_resolving_power(wavelength_um, *, slit='S200A2', illumination='point',
                          point_calibration='msa_and_fs'):
    """Dimensionless R; NaN outside the documented 0.6--5.3 micron range.

    The MSA+FS point-source fit is the verified full-precision empirical fit.
    ``point_calibration='slit'`` selects the older slit-specific polynomials.
    Uniform curves are Gaussian-fit summaries of notebook convolutions.
    """
    wave = np.asarray(wavelength_um, float)
    if illumination == 'point' and point_calibration == 'msa_and_fs':
        coeff = calibration()['point_msa_and_fs']
    elif illumination == 'point' and point_calibration == 'slit':
        coeff = PRISM_R['point'][slit.upper()]
    elif illumination == 'uniform':
        coeff = PRISM_R['uniform'][slit.upper()]
    else:
        raise ValueError('Unsupported illumination or point calibration')
    value = np.polynomial.polynomial.polyval(wave, coeff)
    lo, hi = calibration()['valid_range_um']
    return np.where((wave >= lo) & (wave <= hi) & np.isfinite(wave), value, np.nan)

class NIRSpecPrismResponse:
    """Gaussian point LSF convolved with a slit-truncated source distribution.

    Intrinsic source sigmas are angular standard deviations, not FWHMs and not
    PSF-convolved widths. Mapping along-slit size across the slit assumes the
    supplied axis ratio. No extraction or slit-loss correction is performed.
    ``kernel(..., illumination='uniform')`` is appropriate for diffuse sky.
    Defaults reproduce the pilot's 21-node quadrature and unresolved threshold;
    increase quadrature_order for precision checks on narrow intrinsic sizes.
    """
    def __init__(self, slit, *, size_wavelength_um=None, intrinsic_sigma_arcsec=None,
                 axis_ratio=1., center_arcsec=0., illumination='point',
                 point_calibration='msa_and_fs', quadrature_order=21):
        slit = slit.upper()
        if slit not in calibration()['slit_widths_arcsec']:
            raise ValueError(f'No supported slit geometry for {slit}')
        if illumination not in ('point', 'extended', 'uniform'):
            raise ValueError('illumination must be point, extended, or uniform')
        self.slit = slit
        self.slit_width_arcsec = calibration()['slit_widths_arcsec'][slit]
        self.pixel_scale_arcsec = calibration()['spatial_pixel_scale_arcsec']
        self.point_calibration = point_calibration
        self.illumination = illumination
        self.axis_ratio = float(axis_ratio)
        self.center_arcsec = float(center_arcsec)
        self.size_wavelength_um = np.asarray([] if size_wavelength_um is None else size_wavelength_um, float)
        self.intrinsic_sigma_arcsec = np.asarray([] if intrinsic_sigma_arcsec is None else intrinsic_sigma_arcsec, float)
        if (self.size_wavelength_um.shape != self.intrinsic_sigma_arcsec.shape
                or self.size_wavelength_um.ndim != 1
                or np.any(~np.isfinite(self.size_wavelength_um))
                or np.any(~np.isfinite(self.intrinsic_sigma_arcsec))
                or np.any(self.intrinsic_sigma_arcsec < 0)
                or np.any(np.diff(self.size_wavelength_um) <= 0)):
            raise ValueError('Source size nodes must be finite, increasing, and nonnegative')
        if illumination == 'extended' and not len(self.size_wavelength_um):
            raise ValueError('Extended illumination requires intrinsic size nodes')
        if quadrature_order < 3:
            raise ValueError('At least three quadrature nodes are required')
        self.nodes, self.weights = np.polynomial.legendre.leggauss(quadrature_order)

    def kernel(self, center_um, scale=1., illumination='source'):
        """Return sigma_um, shifts_um, weights; scale changes point-LSF width."""
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError('LSF scale must be positive')
        if (not np.isfinite(self.axis_ratio) or self.axis_ratio <= 0
                or not np.isfinite(self.center_arcsec)):
            raise ValueError('Invalid source axis ratio or centering')
        case = self.illumination if illumination == 'source' else illumination
        r = float(prism_resolving_power(center_um, slit=self.slit,
                                       point_calibration=self.point_calibration))
        if not np.isfinite(r) or r <= 0:
            raise ValueError('Line center outside calibrated PRISM wavelength range')
        sigma = center_um / r / FWHM_SIGMA * scale
        size = (np.interp(center_um, self.size_wavelength_um, self.intrinsic_sigma_arcsec)
                * self.axis_ratio if len(self.size_wavelength_um) else 0.)
        if case == 'point' or (case == 'extended' and size < .002):
            return sigma, np.array([0.]), np.array([1.])
        if case not in ('extended', 'uniform'):
            raise ValueError('Unsupported response illumination')
        if case == 'extended' and not len(self.size_wavelength_um):
            raise ValueError('Extended illumination requires size measurements')
        spatial = self.nodes * self.slit_width_arcsec / 2
        weights = self.weights.copy()
        if case == 'extended':
            weights *= np.exp(-.5*((spatial-self.center_arcsec)/max(size,.002))**2)
        if not np.isfinite(weights.sum()) or weights.sum() <= 0:
            raise ValueError('No supported source illumination inside slit')
        weights /= weights.sum()
        return sigma, spatial/self.pixel_scale_arcsec*prism_dispersion(center_um), weights
