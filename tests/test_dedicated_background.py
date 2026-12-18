"""Reviewed target defaults for dedicated IFU background spectra."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from nirspec_ninja.subtract_background.dedicated_background import (
    default_background_source, find_background_directory, dedicated_background_provider,
)


class DedicatedBackgroundDefaultsTests(unittest.TestCase):
    def test_target_defaults(self):
        for name in ('SUNBURST', 'SUNBURST1', 'SUNBURST2', 'SUNBURST-IFU-POS1',
                     'sunburst1sky', 'WAZ', 'J1241+2219-A'):
            self.assertEqual(default_background_source(name), 'IFU', name)
        for name in ('SGAS1110', 'NEW-GALAXY', 'SUNBURSTING'):
            self.assertEqual(default_background_source(name), 'FS', name)

    def test_all_sunburst_pointings_select_reviewed_sky(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sky = root / 'SUNBURST1SKY' / 'L3'
            sky.mkdir(parents=True)
            (root / 'SUNBURST2SKY' / 'L3').mkdir(parents=True)
            (root / 'WAZ-BACKGROUND' / 'L3').mkdir(parents=True)
            for name in ('SUNBURST', 'SUNBURST1', 'SUNBURST2', 'SUNBURST-IFU-POS1'):
                self.assertEqual(find_background_directory(root / name), sky)

    def test_missing_sunburst_sky_does_not_fall_back(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(FileNotFoundError, 'SUNBURST1SKY'):
                find_background_directory(Path(directory) / 'SUNBURST1')

    def test_provider_reads_smoothed_csv_and_identifies_ifu(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            np.savetxt(root / 'G235M_F170LP_smoothed_bkg.csv',
                       [[2., 1., 0], [3., 2., 0], [4., 3., 0]], delimiter=',',
                       header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
            provider = dedicated_background_provider(root)
            estimate = provider('G235M', 'F170LP', np.array([2., 2.5, 3., 4.]))
            np.testing.assert_allclose(estimate['brightness'], [1., 1.5, 2., 3.])
            self.assertEqual(estimate['used'][0]['source'], 'dedicated_IFU_smoothed')


if __name__ == '__main__':
    unittest.main()
