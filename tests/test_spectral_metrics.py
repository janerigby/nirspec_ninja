"""Flux normalization, known-line recovery, masks and no-line behavior."""
import numpy as np
from nirspec_ninja.fixed_slit.experimental.spectral_metrics import (
    C_UM_S,FLUX_UNIT,line_profile_ujy,median_band_fnu,brightest_feature)


def grid():
    edges=np.linspace(1.7,2.3,152)
    return (edges[:-1]+edges[1:])/2,np.column_stack((edges[:-1],edges[1:]))


def test_line_profile_integrates_to_cgs_flux():
    wave,edges=grid();profile,_=line_profile_ujy(wave,edges,2.,.02)
    integral=np.sum(profile*1.e-6*1.e-23*C_UM_S/wave**2*np.diff(edges,axis=1)[:,0])
    np.testing.assert_allclose(integral,FLUX_UNIT,rtol=1.e-10)


def test_known_observed_line_recovered_without_redshift():
    wave,edges=grid();profile,_=line_profile_ujy(wave,edges,2.,.02)
    flux=(1.+.1*(wave-2.)+3*profile)*1.e-6
    result=brightest_feature(wave,flux,np.full(len(wave),.03e-6),edges,np.ones(len(wave),bool),np.full(len(wave),100.))
    assert result['status']=='detected'
    assert abs(result['best']['center_um']-2.)<.003
    np.testing.assert_allclose(result['best']['flux_cgs'],3.e-17,rtol=.04)


def test_flat_spectrum_has_no_line_and_masked_line_cannot_qualify():
    wave,edges=grid();error=np.full(len(wave),.03e-6)
    plain=np.ones(len(wave))*1.e-6
    assert brightest_feature(wave,plain,error,edges,np.ones(len(wave),bool),np.full(len(wave),100.))['best'] is None
    profile,_=line_profile_ujy(wave,edges,2.,.02)
    keep=(edges[:,1]<1.96)|(edges[:,0]>2.04)
    result=brightest_feature(wave,plain+3*profile*1.e-6,error,edges,keep,np.full(len(wave),100.))
    assert result['best'] is None


def test_median_uses_full_requested_band_without_weighting():
    wave=np.array([2.4,2.5,2.6,3.2,3.3,3.5,3.6])
    flux=np.array([100.,1.,2.,3.,np.nan,100.,200.])*1.e-6
    median,valid,total=median_band_fnu(wave,flux)
    assert valid==4 and total==5
    np.testing.assert_allclose(median,2.5e-6)


def test_monotonic_curved_continuum_is_not_an_emission_peak():
    wave,edges=grid()
    flux=(2.+3*(wave-1.7)+2*(wave-1.7)**3)*1.e-6
    result=brightest_feature(wave,flux,np.full(len(wave),.01e-6),edges,np.ones(len(wave),bool),np.full(len(wave),100.))
    assert result['best'] is None


def test_rough_rest_equivalent_width_uses_local_continuum_and_redshift():
    from nirspec_ninja.fixed_slit.experimental.spectral_metrics import rest_equivalent_width_angstrom
    # 1 microJy at 2 um, 1e-17 integrated flux, z=2.
    expected=1.e-17/(1.e-6*1.e-23*C_UM_S/4.)*1.e4/3.
    np.testing.assert_allclose(rest_equivalent_width_angstrom(1.e-17,1.,2.,2.),expected)
    assert np.isnan(rest_equivalent_width_angstrom(1.e-17,0.,2.,2.))
