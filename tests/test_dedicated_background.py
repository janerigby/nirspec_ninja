"""Reviewed target defaults for dedicated IFU background spectra."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from nirspec_ninja.subtract_background.dedicated_background import (
    default_background_source, find_background_directory, dedicated_background_provider,
)


class DedicatedBackgroundDefaultsTests(unittest.TestCase):
    def test_reviewed_spt_offset_sky_classification_and_association(self):
        from nirspec_ninja.pipeline.combined_cubes import is_background_target
        from nirspec_ninja.subtract_background.compare_backgrounds import _target_name
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            for family in ('SPT0418-47', 'SPT2147-50'):
                science = root / (family + '-IFU')
                sky = root / (family + '-IFU-OFFSET')
                science.mkdir()
                (sky / 'L3').mkdir(parents=True)
                self.assertTrue(is_background_target(sky.name))
                self.assertTrue(is_background_target(sky.name.lower()))
                self.assertFalse(is_background_target(science.name))
                self.assertEqual(_target_name(sky.name), family)
                self.assertEqual(find_background_directory(science), sky / 'L3')
            self.assertFalse(is_background_target('OTHER-IFU-OFFSET'))
            self.assertFalse(is_background_target('SPT2147-50-IFU-OFFSET-EXTRA'))

    def test_defaults_require_reduced_directory_and_no_name_based_sky(self):
        with tempfile.TemporaryDirectory() as directory:
            science = Path(directory) / 'SUNBURST1'
            science.mkdir()
            with self.assertRaisesRegex(ValueError, 'calibrated science membership'):
                default_background_source(science)
            with self.assertRaises(ValueError):
                default_background_source('NOT-A-REDUCED-DIRECTORY')

    def test_provider_reads_smoothed_csv_and_identifies_ifu(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            np.savetxt(root / 'G235M_F170LP_smoothed_bkg.csv',
                       [[2., 1., 0], [3., 2., 0], [4., 3., 0]], delimiter=',',
                       header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
            with self.assertRaisesRegex(ValueError, 'science_files'):
                dedicated_background_provider(root)



if __name__ == '__main__':
    unittest.main()
