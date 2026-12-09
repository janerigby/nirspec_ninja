"""Offline shared-calibration and compatibility checks."""
import unittest
import numpy as np
from nirspec_ninja.nirspec_instrument import (
    psf_fwhm_arcsec,convolved_fwhm_arcsec,prism_resolving_power,
    prism_dispersion,NIRSpecPrismResponse,
)

class InstrumentTests(unittest.TestCase):
    def test_legacy_psf_import_is_same_implementation(self):
        from nirspec_ninja.fixed_slit.psf import psf_fwhm_arcsec as old
        self.assertIs(old,psf_fwhm_arcsec)
        self.assertAlmostEqual(old(.65),.15953052433651208)
        self.assertTrue(np.isnan(old(.5)))
        np.testing.assert_allclose(convolved_fwhm_arcsec(3.3,.4),np.hypot(.4,old(3.3)))
        with self.assertRaises(ValueError):old(1.,'G140M')

    def test_verified_point_polynomial_and_legacy_coefficients(self):
        from nirspec_ninja.fixed_slit.redshift import PRISM_R as old
        from nirspec_ninja.nirspec_instrument.lsf import PRISM_R
        self.assertIs(old,PRISM_R)
        self.assertEqual(old['point']['S200A2'],(108.32753420,-80.74348845,25.53958356))
        wave=np.linspace(.6,5.3,100)
        printed=np.polynomial.polynomial.polyval(wave,[108.10989461,-84.02944120,26.37992393])
        np.testing.assert_allclose(prism_resolving_power(wave),printed,rtol=5e-10)
        self.assertTrue(np.isnan(prism_resolving_power(.5)))
        self.assertTrue(np.isfinite(prism_dispersion(1.)))
        self.assertTrue(np.isnan(prism_dispersion(.1)))

    def test_point_and_uniform_limits(self):
        response=NIRSpecPrismResponse('S200A2',illumination='extended',size_wavelength_um=[1.,5.],intrinsic_sigma_arcsec=[0.,0.])
        point=response.kernel(1.8,illumination='point')
        unresolved=response.kernel(1.8)
        for a,b in zip(point,unresolved):np.testing.assert_array_equal(a,b)
        uniform=response.kernel(1.8,illumination='uniform')
        response.intrinsic_sigma_arcsec[:]=.3
        for a,b in zip(uniform,response.kernel(1.8,illumination='uniform')):np.testing.assert_array_equal(a,b)
        self.assertAlmostEqual(uniform[2].sum(),1.)
        self.assertAlmostEqual(float(uniform[1]@uniform[2]),0.,places=14)
        with self.assertRaises(ValueError):response.kernel(.5)
        with self.assertRaises(ValueError):NIRSpecPrismResponse('S200A2',illumination='extended')
        with self.assertRaises(ValueError):NIRSpecPrismResponse('IFU')

if __name__=='__main__':unittest.main()
