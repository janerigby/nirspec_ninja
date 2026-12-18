"""Published-table regression and continuous convolution checks."""
import unittest
import numpy as np
from nirspec_ninja.nirspec_instrument import (
    uniform_resolving_power, grating_point_sigma_kms,
    grating_point_resolving_power, NIRSpecIFUResponse,
)


class SpectralResolutionTests(unittest.TestCase):
    def test_rigby_table_and_alias(self):
        expected = 111.93311684 + 1758.73370242 * 1.5 + 35.21053235 * 1.5**2
        for slit in ('S200A1', 'S200A2'):
            self.assertAlmostEqual(uniform_resolving_power(
                1.5, disperser='G140H', blocking_filter='F100LP', slit=slit), expected)

    def test_all_ifu_pivots(self):
        # Independent Table 1 pivot values, before PN correction.
        for grating, filt, pivot, raw in [
            ('G140M', 'F100LP', 1.353959, 117.01),
            ('G140H', 'F100LP', 1.353959, 46.36),
            ('G235M', 'F170LP', 2.293852, 112.74),
            ('G235H', 'F170LP', 2.293852, 42.75),
            ('G395M', 'F290LP', 3.889171, 105.74),
            ('G395H', 'F290LP', 3.889171, 41.98),
        ]:
            sigma = grating_point_sigma_kms(pivot, disperser=grating, blocking_filter=filt)
            self.assertAlmostEqual(sigma, np.sqrt(raw**2 - 6.9**2))
            self.assertGreater(grating_point_resolving_power(
                pivot, disperser=grating, blocking_filter=filt), 0)
        with self.assertRaises(ValueError):
            grating_point_sigma_kms(1., disperser='G140H', blocking_filter='F070LP')

    def test_uniform_moments_and_profile(self):
        from scipy.special import ndtr
        width = .002
        response = NIRSpecIFUResponse('G235H', 'F170LP', illumination='uniform',
                                     slice_width_um=lambda wave: width)
        sigma, shifts, weights = response.kernel(2.3)
        self.assertAlmostEqual(weights.sum(), 1.)
        self.assertAlmostEqual(shifts @ weights, 0.)
        self.assertAlmostEqual(shifts**2 @ weights, width**2 / 12)
        x = np.linspace(-.004, .004, 401)
        profile = (np.exp(-.5*((x[:, None]-shifts)/sigma)**2)
                   / (np.sqrt(2*np.pi)*sigma)) @ weights
        analytic = (ndtr((x+width/2)/sigma)-ndtr((x-width/2)/sigma))/width
        np.testing.assert_allclose(profile, analytic, atol=1e-10, rtol=1e-8)
        with self.assertRaises(ValueError):
            NIRSpecIFUResponse('G235H', 'F170LP', slice_width_um=.002)

    def test_calibrated_uniform_tables_and_gap(self):
        from nirspec_ninja.nirspec_instrument import ifu_uniform_resolving_power
        from nirspec_ninja.nirspec_instrument.spectral_resolution import _ifu_table
        table = _ifu_table()
        self.assertTrue(np.all(table['slice_width_um'] > 0))
        self.assertTrue(np.all(table['R_uniform_gaussian'] < table['R_point']))
        self.assertTrue(np.all(table['R_uniform_profile_fwhm'] < table['R_point']))
        self.assertEqual(set(table['slice_id']), set(range(30)))
        row = table[(table['disperser'] == 'G235H') & (table['slice_id'] == 15)][10]
        self.assertAlmostEqual(float(ifu_uniform_resolving_power(
            row['wavelength_um'], disperser='G235H', blocking_filter='F170LP', slice_id=15)),
            row['R_uniform_gaussian'])
        response = NIRSpecIFUResponse('G235H', 'F170LP', illumination='uniform', slice_id=15)
        _, shifts, weights = response.kernel(row['wavelength_um'])
        self.assertAlmostEqual(shifts**2 @ weights, row['slice_width_um']**2/12)
        n1 = table[(table['disperser'] == 'G235H') & (table['slice_id'] == 15)
                   & (table['detector'] == 'NRS1')]['wavelength_um']
        n2 = table[(table['disperser'] == 'G235H') & (table['slice_id'] == 15)
                   & (table['detector'] == 'NRS2')]['wavelength_um']
        self.assertLess(n1.max(), n2.min())
        self.assertTrue(np.isnan(ifu_uniform_resolving_power(
            (n1.max()+n2.min())/2, disperser='G235H', blocking_filter='F170LP', slice_id=15)))
        self.assertTrue(np.isnan(ifu_uniform_resolving_power(
            .1, disperser='G235H', blocking_filter='F170LP', slice_id=15)))


if __name__ == '__main__':
    unittest.main()
