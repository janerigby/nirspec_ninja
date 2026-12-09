"""Fit only continuum knots, with supplied line masks excluded completely."""
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares, lsq_linear


def fit_masked_continuum(spectrum, line_mask, knots, *, curvature_sd=.35):
    """Use the pilot spline, curvature penalty and robust scale without lines.

    Bounds expand beyond the pilot -2 to 3 microJy range as required by
    unmasked flux ±5 errors. Masked bins never enter bounds or optimization.
    Returns continuum, knot values, bounds and the continuum-use mask.
    """
    use = spectrum.usable & ~np.asarray(line_mask, bool)
    knots = np.asarray(knots, float)
    if use.sum() <= len(knots):
        raise ValueError('Too few continuum bins for the requested spline')
    basis = CubicSpline(knots, np.eye(len(knots)), bc_type='natural')(spectrum.wavelength_um)
    f, e = spectrum.flux_ujy[use], spectrum.error_ujy[use]
    bounds = (min(-2., float(np.min(f - 5 * e))), max(3., float(np.max(f + 5 * e))))
    design = np.vstack([basis[use] / e[:, None], np.diff(np.eye(len(knots)), n=2, axis=0) / curvature_sd])
    target = np.r_[f / e, np.zeros(len(knots) - 2)]
    initial = lsq_linear(design, target, bounds=bounds).x
    result = least_squares(lambda p: design @ p - target, initial,
                           jac=lambda p: design, bounds=bounds,
                           loss='soft_l1', f_scale=2., max_nfev=1000)
    if not result.success:
        raise RuntimeError(result.message)
    return basis @ result.x, result.x, bounds, use
