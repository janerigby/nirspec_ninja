"""Empirical monotone attenuation shapes and explicit long-wave normalization.

Following Reddy et al. (10.3847/1538-4357/ae38da), the fifth-order polynomial
has a derivative that is the square of a quadratic. No covering model is used.
"""
import numpy as np
from scipy.optimize import least_squares


def attenuation_polynomial(mu, coefficients, mu_reference):
    """Integral of (a + b*u + c*u**2)**2, zero at the reference inverse micron."""
    u = np.asarray(mu) - mu_reference
    square = np.polynomial.polynomial.polymul(coefficients, coefficients)
    integral = np.r_[0., square / np.arange(1, len(square) + 1)]
    return np.polynomial.polynomial.polyval(u, integral)


def attenuation_slope(mu, coefficients, mu_reference):
    return np.polynomial.polynomial.polyval(np.asarray(mu) - mu_reference, coefficients)**2


def normalize_attenuation(wavelength_um, coefficients, longest_line_um, *,
                          zero_wavelength_um=2.8, extrapolation='quadratic'):
    """Return k(lambda) and Rv using the §4.4 tangent extrapolations in 1/lambda.

    Only the normalization uses the extrapolation. The returned polynomial
    should be plotted only within the measured wavelength support.
    """
    mu_reference = 1 / longest_line_um
    pb = attenuation_polynomial(1/.44, coefficients, mu_reference)
    pv = attenuation_polynomial(1/.55, coefficients, mu_reference)
    ebv = float(pb - pv)
    if ebv <= 1e-12:
        raise ValueError('Relative attenuation normalization is undefined near zero reddening')
    relative = (attenuation_polynomial(1/np.asarray(wavelength_um), coefficients, mu_reference)-pv)/ebv
    klong = -pv/ebv
    slope = attenuation_slope(mu_reference, coefficients, mu_reference)/ebv
    distance = mu_reference-1/zero_wavelength_um
    if distance <= 0:
        raise ValueError('Zero-attenuation wavelength must exceed the longest measured line')
    if extrapolation == 'quadratic':
        zero_value = klong - .5*slope*distance
    elif extrapolation == 'linear':
        zero_value = klong - slope*distance
    else:
        raise ValueError('Choose linear or quadratic extrapolation')
    rv = float(-zero_value)
    return relative+rv, rv, ebv


def fit_attenuation_shape(wavelength_um, flux, case_b_ratio, covariance, *, start=None):
    """GLS fit in flux space, preserving covariance and a free intrinsic amplitude.

    Flux and covariance may use any mutually consistent units. Four fitted
    parameters require at least five detected lines. No dust law is fitted
    or assumed; the polynomial derivative is constrained to be nonnegative.
    """
    wave, flux, intrinsic = map(lambda v: np.asarray(v, float),
                                (wavelength_um, flux, case_b_ratio))
    covariance = np.asarray(covariance, float)
    if len(wave) < 5 or covariance.shape != (len(wave), len(wave)):
        raise ValueError('Need >=5 lines and their full flux covariance')
    if np.any(flux <= 0) or np.any(intrinsic <= 0):
        raise ValueError('Detected fluxes and intrinsic ratios must be positive')
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    if eigenvalues.min() <= 0:
        raise ValueError('Flux covariance is not positive definite')
    whitener = (eigenvectors/np.sqrt(eigenvalues)).T
    mu_reference = 1/wave.max()
    def predict(p):
        attenuation = attenuation_polynomial(1/wave, p[1:], mu_reference)
        return intrinsic*np.exp(np.clip(p[0]-.4*np.log(10)*attenuation, -700, 700))
    def residual(p):
        return whitener@(predict(p)-flux)
    amplitude = np.log(np.median(flux/intrinsic))
    starts = [np.r_[amplitude, q] for q in ([.7,0,0], [.2,.5,0], [1.,-.5,.2], [.3,0,.5])]
    if start is not None:
        starts = [start] + starts
    fits = [least_squares(residual, p, max_nfev=1500,
                         bounds=([-100.,-np.inf,-np.inf,-np.inf],[100.,np.inf,np.inf,np.inf]),
                         ftol=1e-9,xtol=1e-9,gtol=1e-9) for p in starts]
    converged = [f for f in fits if f.success and np.isfinite(f.cost)]
    if not converged:
        raise RuntimeError('No attenuation-shape optimization converged')
    fit = min(converged, key=lambda f:f.cost)
    return dict(parameters=fit.x, coefficients=fit.x[1:], chi2=float(2*fit.cost),
                dof=len(wave)-4, predicted_flux=predict(fit.x),
                jacobian_rank=int(np.linalg.matrix_rank(fit.jac)))
