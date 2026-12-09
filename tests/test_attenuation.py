"""Check empirical attenuation recovery and the Reddy §4.4 normalizations."""
import numpy as np
from nirspec_ninja.line_fitting.attenuation import (
    attenuation_polynomial, attenuation_slope, fit_attenuation_shape,
    normalize_attenuation,
)


def test_flux_space_recovery_with_correlated_errors():
    wave=np.array([.39712,.41029,.43417,.48627,.65646,1.28216,1.87564])
    intrinsic=np.array([.05783,.0941,.1696,.35863,1.,.05459,.1093])
    coefficients=np.array([.6,.1,.03])
    attenuation=attenuation_polynomial(1/wave,coefficients,1/wave.max())
    flux=100*intrinsic*10**(-.4*attenuation)
    sd=flux*.02
    correlation=.3**np.abs(np.arange(len(wave))[:,None]-np.arange(len(wave))[None,:])
    fit=fit_attenuation_shape(wave,flux,intrinsic,correlation*np.outer(sd,sd))
    np.testing.assert_allclose(fit['predicted_flux'],flux,rtol=1e-5)
    assert fit['jacobian_rank']==4


def test_tangent_extrapolation_and_color_normalization():
    coefficients=np.array([.6,.1,.03]);longest=1.87564
    for mode,factor in [('quadratic',.5),('linear',1.)]:
        k,rv,ebv=normalize_attenuation(np.array([.44,.55,longest]),coefficients,
                                     longest,extrapolation=mode)
        np.testing.assert_allclose(k[0]-k[1],1.)
        np.testing.assert_allclose(k[1],rv)
        slope=attenuation_slope(1/longest,coefficients,1/longest)/ebv
        np.testing.assert_allclose(k[-1]-factor*slope*(1/longest-1/2.8),0.,atol=1e-12)


def test_more_lines_cannot_be_invented_for_an_underdetermined_curve():
    import pytest
    with pytest.raises(ValueError,match='>=5 lines'):
        fit_attenuation_shape([.41,.486,.656],[1.,2.,6.],[.094,.359,1.],np.eye(3))
