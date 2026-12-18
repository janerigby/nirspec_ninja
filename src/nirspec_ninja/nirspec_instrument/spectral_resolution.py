"""Grating point LSFs and published fixed-slit uniform-illumination R fits.

Wavelengths are microns. Uniform R is a Gaussian-fit summary, not a full LSF.
"""
import csv
from functools import lru_cache
from importlib.resources import files
import numpy as np
from .lsf import FWHM_SIGMA

C_KMS = 299792.458


@lru_cache(maxsize=1)
def _uniform():
    path = files(__package__).joinpath('data/rigby2026_uniform_resolution.csv')
    return {(r['filter'], r['disperser'].upper(), r['slit']):
            [float(r[f'c{i}']) for i in range(int(r['order']) + 1)]
            for r in csv.DictReader(path.read_text().splitlines())}


def uniform_resolving_power(wavelength_um, *, disperser='PRISM',
                            blocking_filter=None, slit='S200A1'):
    """Rigby et al. 2026 Appendix B polynomial R for uniform fixed slits.

    Evaluates the published polynomial; callers must restrict to their mode's
    coverage. The S200A2 slit uses the measurements for S200A1.
    """
    slit = slit.upper()
    if slit == 'S200A2':
        slit = 'S200A1'
    disperser = disperser.upper()
    filt = '--' if disperser == 'PRISM' else str(blocking_filter).upper()
    key = (filt, disperser, slit)
    if key not in _uniform():
        raise ValueError(f'No published uniform calibration for {key}')
    return np.polynomial.polynomial.polyval(np.asarray(wavelength_um, float), _uniform()[key])


@lru_cache(maxsize=1)
def _point():
    text = files(__package__).joinpath('data/shajib2025_resolution.txt').read_text()
    rows = [line.split() for line in text.splitlines()
            if line.strip() and not line.lstrip().startswith('#')]
    return {(r[0], r[1], r[2]): tuple(map(float, (r[3], r[4], r[6])))
            for r in rows[1:]}


def grating_point_sigma_kms(wavelength_um, *, disperser, blocking_filter, mode='IFU'):
    """Shajib Eq. 2 velocity sigma, corrected for 6.90 km/s PN expansion.

    IFU/IFS has six configurations; FS has eight. Published mean relations
    are evaluated without extrapolation guards; restrict to observed coverage.
    Parameter covariance and intrinsic scatter are not propagated.
    """
    mode = mode.upper()
    if mode == 'IFU':
        mode = 'IFS'
    key = (mode, disperser.upper(), blocking_filter.upper())
    if key not in _point():
        raise ValueError(f'No Shajib point calibration for {key}')
    pivot_angstrom, sigma_pivot, alpha = _point()[key]
    wave = np.asarray(wavelength_um, float)
    denominator = 1 + alpha * (wave - pivot_angstrom / 1e4)
    variance = (sigma_pivot / denominator)**2 - 6.90**2
    return np.sqrt(np.where((wave > 0) & (denominator > 0) & (variance > 0), variance, np.nan))


def grating_point_resolving_power(wavelength_um, *, disperser, blocking_filter, mode='IFU'):
    """Dimensionless R from the PN-corrected Shajib point-source sigma."""
    return C_KMS / FWHM_SIGMA / grating_point_sigma_kms(
        wavelength_um, disperser=disperser, blocking_filter=blocking_filter, mode=mode)


@lru_cache(maxsize=1)
def _ifu_table():
    path = files(__package__).joinpath('data/ifu_uniform_lsf.csv')
    return np.genfromtxt(path.open(), delimiter=',', names=True, dtype=None, encoding='utf8')


def _ifu_interpolate(wavelength_um, disperser, blocking_filter, slice_id, column):
    if not isinstance(slice_id, (int, np.integer)) or not 0 <= slice_id < 30:
        raise ValueError('slice_id must be an integer from 0 through 29')
    table = _ifu_table()
    subset = table[(table['disperser'] == disperser.upper())
                   & (table['filter'] == blocking_filter.upper())
                   & (table['slice_id'] == slice_id)]
    if not len(subset):
        raise ValueError('No calibrated uniform IFU mapping for this configuration')
    wave = np.asarray(wavelength_um, float)
    values, counts = np.zeros_like(wave), np.zeros_like(wave)
    # Treat detectors separately: never interpolate across the chip gap.
    for detector in np.unique(subset['detector']):
        part = subset[subset['detector'] == detector]
        order = np.argsort(part['wavelength_um'])
        result = np.interp(wave, part['wavelength_um'][order], part[column][order],
                           left=np.nan, right=np.nan)
        valid = np.isfinite(result)
        values += np.where(valid, result, 0.)
        counts += valid
    return np.divide(values, counts, out=np.full_like(wave, np.nan), where=counts > 0)


def ifu_uniform_resolving_power(wavelength_um, *, disperser, blocking_filter,
                                slice_id, summary='gaussian'):
    """Uniform IFU R from the slice-edge optical mapping and Gaussian convolution.

    ``summary='gaussian'`` follows the notebook's least-squares Gaussian fit.
    ``summary='profile_fwhm'`` uses the actual convolved-profile half maximum.
    Select the appropriate slice (0..29); no average over an arbitrary cube
    extraction is assumed. NaN outside
    tabulated detector coverage, including chip gaps. Missing modes raise.
    """
    columns = {'gaussian': 'R_uniform_gaussian', 'profile_fwhm': 'R_uniform_profile_fwhm'}
    if summary not in columns:
        raise ValueError('summary must be gaussian or profile_fwhm')
    return _ifu_interpolate(wavelength_um, disperser, blocking_filter, slice_id, columns[summary])


class NIRSpecIFUResponse:
    """IFU Gaussian point LSF, optionally convolved with uniform slice illumination.

    ``slice_width_um`` must be a callable returning the full wavelength shift
    across one slice at a supplied wavelength. This needs a verified optical
    mapping; neither the cube spaxel size nor its spectral sampling specifies
    this width. By default the packaged calibrated-exposure slice mapping is
    used for the explicitly supplied ``slice_id``. No fixed-slit geometry is substituted.
    """
    def __init__(self, disperser, blocking_filter, *, illumination='point',
                 slice_width_um=None, slice_id=None, quadrature_order=41):
        if illumination not in ('point', 'uniform'):
            raise ValueError('illumination must be point or uniform')
        if slice_width_um is not None and not callable(slice_width_um):
            raise ValueError('slice_width_um must be a callable')
        if illumination == 'uniform' and slice_width_um is None and slice_id is None:
            raise ValueError('Uniform IFU response requires slice_id or slice_width_um')
        if not isinstance(quadrature_order, int) or quadrature_order < 3:
            raise ValueError('quadrature_order must be an integer >= 3')
        grating_point_sigma_kms(2., disperser=disperser, blocking_filter=blocking_filter)
        self.disperser = disperser
        self.blocking_filter = blocking_filter
        self.illumination = illumination
        self.slice_width_um = (slice_width_um if slice_width_um is not None else
            lambda wave: _ifu_interpolate(wave, disperser, blocking_filter,
                                         slice_id, 'slice_width_um'))
        self.nodes, weights = np.polynomial.legendre.leggauss(quadrature_order)
        self.weights = weights / weights.sum()

    def kernel(self, center_um, scale=1., illumination='source'):
        """Return Gaussian sigma_um, shifts_um, normalized weights.

        This is a continuous LSF. Forward models must integrate it over the
        actual spectrum bins; do not add detector pixel broadening twice.
        """
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError('LSF scale must be positive')
        sigma = float(grating_point_sigma_kms(center_um, disperser=self.disperser,
                      blocking_filter=self.blocking_filter)) * center_um / C_KMS * scale
        if not np.isfinite(sigma) or sigma <= 0:
            raise ValueError('Invalid line center or point LSF')
        case = self.illumination if illumination == 'source' else illumination
        if case == 'point':
            return sigma, np.array([0.]), np.array([1.])
        if case != 'uniform' or not callable(self.slice_width_um):
            raise ValueError('Uniform IFU response requires a slice_width_um callable')
        width = float(self.slice_width_um(center_um))
        if not np.isfinite(width) or width <= 0:
            raise ValueError('Full slice wavelength width must be finite and positive')
        return sigma, self.nodes * width / 2, self.weights.copy()
