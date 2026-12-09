"""EXPERIMENTAL: Provisional along-slit extent test against the supplied PSF FWHM curve.

Fits pixel-integrated Gaussians to background-subtracted S2D columns. This
diagnostic does not change extraction, fit a background, or identify a galaxy.
"""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import ndtr

from .psf import psf_fwhm_arcsec
from .source_detection import NIRSPEC_SPATIAL_PIXEL_SCALE_ARCSEC
from .fit_masks import FIT_EXCLUSIONS_UM, fit_wavelength_mask


def extent_hits_width_limit(extent):
    """Distinguish a width pegged at the upper grid edge from a centroid limit."""
    if 'width_hits_boundary' in extent:
        return bool(extent['width_hits_boundary'])
    grid = extent.get('intrinsic_width_grid_arcsec', [])
    return bool(len(grid) and np.isclose(extent.get('intrinsic_fwhm_arcsec', -1), grid[-1]))


def extent_classification(extent):
    """A width lower limit need not make point-versus-extended inconclusive."""
    if not extent or extent.get('status') != 'ok':
        return 'inconclusive'
    width_limit = extent_hits_width_limit(extent)
    centroid_limit = extent.get('centroid_hits_boundary',
                                extent.get('fit_hits_boundary', False) and not width_limit)
    if centroid_limit:
        return 'inconclusive'
    if extent['delta_chi2_point'] >= extent.get('delta_chi2_threshold', 9.):
        return 'extended_candidate'
    return 'inconclusive' if extent.get('fit_hits_boundary') else 'point_source_compatible'


def measure_source_extent(data, error, wavelength, good, background, center,
                          grating='PRISM', filt=None,
                          pixel_scale_arcsec=NIRSPEC_SPATIAL_PIXEL_SCALE_ARCSEC,
                          max_intrinsic_fwhm_arcsec=1., delta_chi2_threshold=9.):
    """Profile intrinsic width with one nonnegative amplitude per column.

    One shared centroid is profiled within +/- one row of the detected trace.
    Widths add in quadrature. All usable rows are fitted, not just the extraction
    aperture. The nominal delta-chi2 threshold is a configurable heuristic;
    ERR independence, Gaussian PSF shape and exact PSF calibration are assumed.
    `extended_candidate` needs validation before excluding stellar hypotheses.
    """
    data, error, good = np.asarray(data), np.asarray(error), np.asarray(good, dtype=bool)
    wave, background = np.asarray(wavelength), np.asarray(background)
    if data.ndim != 2 or error.shape != data.shape or good.shape != data.shape:
        raise ValueError('Expected matching 2D data, error and good masks')
    if wave.shape != (data.shape[1],) or background.shape != wave.shape:
        raise ValueError('Expected one wavelength and background per column')
    for value in (pixel_scale_arcsec, max_intrinsic_fwhm_arcsec, delta_chi2_threshold):
        if not np.isfinite(value) or value <= 0:
            raise ValueError('Scale, width limit and threshold must be positive')
    if not np.isfinite(center):
        raise ValueError('Trace center must be finite')
    record = dict(status='unavailable', classification='inconclusive',
                  model='pixel-integrated Gaussian PSF plus Gaussian intrinsic width',
                  pixel_scale_arcsec=float(pixel_scale_arcsec),
                  delta_chi2_threshold=float(delta_chi2_threshold),
                  psf_reference='nirspec_PSF_FS_measured_4xsampled.csv',
                  grating=str(grating), filter=filt,
                  fit_exclusions_um=FIT_EXCLUSIONS_UM,
                  assumptions=['independent ERR pixels', 'fixed extraction background',
                               'constant intrinsic width and centroid with wavelength',
                               'PSF FWHM exact; Gaussian shape; no resampling covariance'],
                  validated_stellar_veto=False)
    try:
        psf = psf_fwhm_arcsec(wave, grating, filt)
    except ValueError as exc:
        return dict(record, reason=str(exc))
    mask = (good & np.isfinite(data) & np.isfinite(error) & (error > 0)
            & np.isfinite(background)[None, :] & np.isfinite(psf)[None, :]
            & fit_wavelength_mask(wave)[None, :])
    # Require samples on both sides of the trace so missing rows cannot
    # masquerade as a width measurement.
    rows = np.arange(data.shape[0])[:, None]
    columns = ((mask.sum(axis=0) >= 5)
               & np.any(mask & (rows < center - 1), axis=0)
               & np.any(mask & (rows > center + 1), axis=0))
    if columns.sum() < 5:
        return dict(record, reason='Fewer than five PSF-covered columns with spatial support')
    mask = mask[:, columns]
    signal = np.where(mask, data[:, columns] - background[None, columns], 0.)
    ivar = np.zeros(signal.shape)
    np.divide(1., error[:, columns] ** 2, out=ivar, where=mask)
    psf = psf[columns]

    def evaluate(width, centroid):
        sigma = np.hypot(psf, width) / (pixel_scale_arcsec * np.sqrt(8 * np.log(2)))
        model = ndtr((rows + .5 - centroid) / sigma) - ndtr((rows - .5 - centroid) / sigma)
        denom = np.sum(model ** 2 * ivar, axis=0)
        numer = np.sum(model * signal * ivar, axis=0)
        amplitude = np.maximum(0., np.divide(numer, denom, out=np.zeros_like(numer), where=denom > 0))
        return float(np.sum((signal - model * amplitude) ** 2 * ivar))

    widths = np.linspace(0., max_intrinsic_fwhm_arcsec,
                         int(np.ceil(max_intrinsic_fwhm_arcsec / .01)) + 1)
    fits = [minimize_scalar(lambda c: evaluate(width, c),
                            bounds=(center - 1., center + 1.), method='bounded')
            for width in widths]
    chi2 = np.array([fit.fun for fit in fits])
    index = int(np.argmin(chi2))
    improvement = float(chi2[0] - chi2[index])
    # Record the full grid so thresholds can be reconsidered without rerunning.
    near = widths[chi2 <= chi2[index] + delta_chi2_threshold]
    width_boundary = index == len(widths) - 1
    centroid_boundary = abs(fits[index].x - center) > .98
    boundary = width_boundary or centroid_boundary
    classification = ('inconclusive' if centroid_boundary else
                      'extended_candidate' if improvement >= delta_chi2_threshold else
                      'inconclusive' if width_boundary else
                      'point_source_compatible')
    return dict(record, status='ok', classification=classification,
                intrinsic_fwhm_arcsec=float(widths[index]),
                intrinsic_width_interval_arcsec=[float(near.min()), float(near.max())],
                interval_hits_width_limit=bool(near.max() == widths[-1]),
                center_row=float(fits[index].x), fit_hits_boundary=bool(boundary),
                width_hits_boundary=bool(width_boundary), centroid_hits_boundary=bool(centroid_boundary),
                delta_chi2_point=float(improvement), chi2_point=float(chi2[0]),
                chi2_best=float(chi2[index]), columns_used=int(columns.sum()),
                pixels_used=int(mask.sum()),
                wavelength_range_um=[float(wave[columns].min()), float(wave[columns].max())],
                intrinsic_width_grid_arcsec=widths.tolist(), chi2_profile=chi2.tolist())
