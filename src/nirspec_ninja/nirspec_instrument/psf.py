"""User-supplied NIRSpec PSF FWHM reference and Gaussian convolution widths."""
from functools import lru_cache
from importlib.resources import files

import numpy as np
import pandas as pd


@lru_cache(maxsize=1)
def _table():
    resource = files('nirspec_ninja.nirspec_instrument').joinpath('data/nirspec_PSF_FS_measured_4xsampled.csv')
    with resource.open('r') as handle:
        table = pd.read_csv(handle, comment='#')
    for column in ('wave', 'PSF_fwhm_arcsec'):
        if not np.all(np.isfinite(table[column])) or np.any(table[column] <= 0):
            raise ValueError(f'Invalid PSF reference column: {column}')
    return table


def psf_fwhm_arcsec(wavelength_um, grating='PRISM', filt=None):
    """Linearly interpolate supplied FWHMs; return NaN outside coverage.

    G140H needs its filter (F070LP or F100LP). Unsupported configurations raise
    rather than silently borrowing a different configuration's curve.
    """
    label = str(grating).upper()
    if label == 'G140H':
        label = f'{str(filt).upper()}_G140H'
    table = _table()
    selected = table[table.label2.str.upper() == label].sort_values('wave')
    if selected.empty:
        raise ValueError(f'No supplied NIRSpec PSF reference for {label}')
    x = selected.wave.to_numpy()
    if np.any(np.diff(x) <= 0):
        raise ValueError(f'Duplicate/nonincreasing PSF wavelengths for {label}')
    return np.interp(np.asarray(wavelength_um, dtype=float), x,
                     selected.PSF_fwhm_arcsec.to_numpy(), left=np.nan, right=np.nan)


def convolved_fwhm_arcsec(wavelength_um, intrinsic_fwhm_arcsec, grating='PRISM', filt=None):
    """Gaussian source convolved with a Gaussian PSF: widths add in quadrature.

    The supplied reference contains FWHMs only; this is not a full empirical
    PSF convolution and does not model diffraction wings or slit losses.
    """
    intrinsic = np.asarray(intrinsic_fwhm_arcsec, dtype=float)
    if np.any(~np.isfinite(intrinsic)) or np.any(intrinsic < 0):
        raise ValueError('Intrinsic FWHM must be finite and non-negative')
    return np.hypot(intrinsic, psf_fwhm_arcsec(wavelength_um, grating, filt))
