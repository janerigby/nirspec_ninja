"""Dedicated IFU sky extraction: masking, units, gaps and products."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from astropy.io import fits
from jwst import datamodels

from nirspec_ninja.subtract_background.ifu_background import extract_background, spatial_median, main


class TestIFUBackground(unittest.TestCase):
    def test_pointing_directory_cli_uses_existing_cubes_and_standard_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            pointing = Path(directory) / 'J1241+2219-BACKGROUND'
            level3 = pointing / 'L3'
            level3.mkdir(parents=True)
            cubes = [level3 / f'Level3_NOBG_{config}_s3d.fits'
                     for config in ('g235m-f170lp', 'g395m-f290lp')]
            for cube in cubes:
                cube.touch()
            (level3 / 'Level3_FSBGSUB_g235m-f170lp_s3d.fits').touch()
            with patch('nirspec_ninja.subtract_background.ifu_background.extract_background',
                       return_value={'spectrum_path': 'background.csv'}) as extract:
                main([str(pointing)])
            self.assertEqual([call.args[0] for call in extract.call_args_list], cubes)
            # None selects the same sibling <cube-stem>_background/ as the pipeline.
            self.assertTrue(all(call.args[1] is None for call in extract.call_args_list))

    def test_empty_pointing_directory_cli_fails_before_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            with patch('nirspec_ninja.subtract_background.ifu_background.extract_background') as extract:
                with self.assertRaisesRegex(FileNotFoundError, 'No unsubtracted'):
                    main([directory])
                extract.assert_not_called()

    def test_spatial_selection_and_coverage(self):
        data = np.ones((2, 9, 10))
        data[1, 4, 4] = np.nan
        dq = np.zeros(data.shape, dtype=np.uint32)
        dq[:, 4, 5] = datamodels.dqflags.pixel['DO_NOT_USE']
        weights = np.ones(data.shape)
        weights[:, 3, 4] = 0
        mask = np.ones((9, 10), bool)
        mask[3, 5] = False
        median, scatter, counts, _ = spatial_median(data, dq, weights, mask)
        np.testing.assert_allclose(median, [1., 1.])
        np.testing.assert_array_equal(counts, [27, 26])
        np.testing.assert_allclose(scatter, [0., 0.])

    def test_perimeter_excluded_from_statistics_and_diagnostics(self):
        # Rotated, wavelength-dependent footprint sits well inside the L3 array.
        y, x = np.indices((19, 19))
        radius = np.abs(x - 9) + np.abs(y - 9)
        weight = np.array([radius <= 6, radius <= 5], dtype=float)
        expected = np.array([radius <= 2, radius <= 1])
        data = np.where(expected, 2., 1000.)
        median, scatter, counts, masked = spatial_median(
            data, np.zeros(data.shape, dtype=np.uint32), weight,
            spatial_mask=np.ones((19, 19), bool))
        np.testing.assert_array_equal(median, [2., 2.])
        np.testing.assert_array_equal(scatter, [0., 0.])
        np.testing.assert_array_equal(counts, [13, 5])
        np.testing.assert_array_equal(np.isfinite(masked), expected)

    def test_outputs_units_gaps_and_unchanged_input(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'background_s3d.fits'
            wave = np.linspace(2., 3., 101)
            data = np.broadcast_to((1 + wave)[:, None, None], (101, 7, 8)).copy() * 1e6
            data[50] = np.nan
            primary = fits.PrimaryHDU()
            primary.header['GRATING'] = 'G235M'
            primary.header['FILTER'] = 'F170LP'
            science = fits.ImageHDU(data, name='SCI')
            science.header['BUNIT'] = 'Jy/sr'
            fits.HDUList([primary, science,
                          fits.ImageHDU(np.zeros(data.shape, dtype=np.uint32), name='DQ'),
                          fits.ImageHDU(np.ones(data.shape), name='WMAP')]).writeto(path)
            original = path.read_bytes()
            with patch('nirspec_ninja.subtract_background.ifu_background.cube_wavelengths', return_value=wave):
                result = extract_background(path, root / 'products')
            good = np.arange(len(wave)) != 50
            np.testing.assert_allclose(result['median'][good], 1 + wave[good])
            self.assertEqual(result['n_spaxels'][50], 0)
            np.testing.assert_array_equal(result['n_spaxels'][good], 12)
            self.assertTrue(result['interpolated'][50])
            self.assertTrue(np.isfinite(result['brightness'][50]))
            self.assertTrue(np.isnan(result['uncertainty']).all())
            self.assertEqual(path.read_bytes(), original)
            spectrum = Path(result['spectrum_path'])
            self.assertEqual(spectrum.read_text().splitlines()[0],
                             'wavelength_um,median_bkg_MJy_sr,interpolated')
            self.assertTrue(spectrum.with_suffix('.json').exists())
            self.assertTrue((root / 'products/G235M_F170LP_diagnostics.png').exists())


if __name__ == '__main__':
    unittest.main()
