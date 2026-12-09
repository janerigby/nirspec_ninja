"""Compatibility imports for the shared NIRSpec spatial response."""
from ..nirspec_instrument.psf import psf_fwhm_arcsec, convolved_fwhm_arcsec

__all__ = ["psf_fwhm_arcsec", "convolved_fwhm_arcsec"]
