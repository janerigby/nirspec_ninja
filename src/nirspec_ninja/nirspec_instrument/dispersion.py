"""Packaged NIRSpec PRISM dispersion reference; wavelengths in microns."""
from functools import lru_cache
from importlib.resources import files, as_file
import numpy as np
from astropy.io import fits

@lru_cache(maxsize=1)
def _reference():
    resource = files(__package__).joinpath('data/jwst_nirspec_prism_disp.fits')
    with as_file(resource) as path, fits.open(path) as hdus:
        return (np.array(hdus[1].data['WAVELENGTH'], float),
                np.array(hdus[1].data['DLDS'], float))

def prism_dispersion(wavelength_um):
    """Microns per native detector pixel; NaN beyond reference coverage.

    This is a detector dispersion, not the sampling of an arbitrary rectified
    spectrum. The source/slit-to-dispersion mapping remains an approximation.
    """
    wave, dispersion = _reference()
    return np.interp(np.asarray(wavelength_um, float), wave, dispersion,
                     left=np.nan, right=np.nan)
