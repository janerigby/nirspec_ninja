"""CSV discovery and FS/IFU comparison on independent wavelength grids."""
from pathlib import Path
import csv
import json
import tempfile
import unittest

import numpy as np

from nirspec_ninja.subtract_background.compare_backgrounds import (
    compare_backgrounds, find_spectra, locate_directories, read_spectrum,
    compare_noise, residual_spectrum,
)


def write_pair(root, wave):
    root.mkdir(parents=True, exist_ok=True)
    for kind in ('median', 'smoothed'):
        values = np.column_stack((wave, np.ones(len(wave)), np.arange(len(wave)) == 1))
        np.savetxt(root / f'G235M_F170LP_{kind}_bkg.csv', values, delimiter=',',
                   header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')


class BackgroundComparisonTests(unittest.TestCase):
    def test_noise_values_and_scaling(self):
        wave = np.arange(5.)
        values = np.array([0., 1., 3., 0., 2.])
        valid = np.ones(5, bool)
        row = compare_noise((wave, 2 * values, valid), (wave, values, valid))
        self.assertAlmostEqual(row['ifu_robust_scatter_MJy_sr'], 1.4826)
        self.assertAlmostEqual(row['ifu_rms_MJy_sr'], np.sqrt(14 / 5))
        self.assertAlmostEqual(row['ifu_adjacent_noise_MJy_sr'], 1.4826 * .5 / np.sqrt(2))
        for name in ('robust_scatter', 'rms', 'adjacent_noise'):
            self.assertAlmostEqual(row[name + '_fs_over_ifu'], 2.)

    def test_common_coverage_excludes_other_spectrum_gap_and_outside_range(self):
        fs_wave = np.arange(7.)
        ifu_wave = np.arange(1., 6.)
        fs_valid = np.ones(7, bool)
        ifu_valid = np.array([True, True, False, True, True])
        values = np.array([999., 1., -1., 999., 1., -1., 999.])
        row = compare_noise((fs_wave, values, fs_valid),
                            (ifu_wave, values[1:6], ifu_valid))
        self.assertEqual(row['fs_n_bins'], 4)
        self.assertEqual(row['ifu_n_bins'], 4)
        self.assertEqual(row['fs_n_adjacent_pairs'], 2)
        self.assertEqual(row['ifu_n_adjacent_pairs'], 2)
        self.assertEqual(row['n_common_intervals'], 2)
        self.assertEqual(row['fs_rms_MJy_sr'], 1.)

    def test_residual_masks_fitted_gaps_and_requires_matching_fit_grid(self):
        wave = np.arange(4.)
        raw = (wave, np.array([1., 2., np.nan, 4.]), np.zeros(4, bool))
        fit = (wave, np.ones(4), np.array([False, True, False, False]))
        _, residual, valid = residual_spectrum(raw, fit)
        np.testing.assert_array_equal(valid, [True, False, False, True])
        np.testing.assert_allclose(residual[[0, 3]], [0., 3.])
        with self.assertRaisesRegex(ValueError, 'same wavelength grid'):
            residual_spectrum(raw, (wave + .1, fit[1], fit[2]))

    def test_disjoint_coverage_and_zero_noise_ratios_are_undefined(self):
        wave, valid = np.arange(3.), np.ones(3, bool)
        row = compare_noise((wave, np.zeros(3), valid), (wave + 10, np.zeros(3), valid))
        self.assertEqual(row['fs_n_bins'], 0)
        self.assertEqual(row['common_width_um'], 0)
        self.assertTrue(np.isnan(row['rms_fs_over_ifu']))
        row = compare_noise((wave, np.ones(3), valid), (wave, np.zeros(3), valid))
        self.assertTrue(np.isnan(row['rms_fs_over_ifu']))

    def test_discovery_prefers_shared_fs_and_finds_sibling_sky(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            science = root / 'J1241+2219-A'
            fs = science / 'backgrounds/FS'
            fs.mkdir(parents=True)
            (science / 'FS/diagnostics').mkdir(parents=True)
            sky = root / 'J1241+2219-BACKGROUND/backgrounds/dedicated_IFU'
            sky.mkdir(parents=True)
            self.assertEqual(locate_directories(science), (fs, sky))
            (root / 'J1241+2219-SKY').mkdir()
            with self.assertRaisesRegex(ValueError, 'found 2'):
                locate_directories(science)
            self.assertEqual(locate_directories(science, ifu_dir=sky), (fs, sky))

    def test_background_pointing_uses_own_fs_and_l3(self):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory).resolve() / 'J1241+2219-BACKGROUND'
            (target / 'backgrounds/FS').mkdir(parents=True)
            (target / 'L3').mkdir()
            (target / 'backgrounds/dedicated_IFU').mkdir()
            self.assertEqual(locate_directories(target), (target / 'backgrounds/FS', target / 'backgrounds/dedicated_IFU'))

    def test_sunburst_numbered_sky_uses_own_directories(self):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory).resolve() / 'SUNBURST1SKY'
            (target / 'backgrounds/FS').mkdir(parents=True)
            (target / 'L3').mkdir()
            (target / 'backgrounds/dedicated_IFU').mkdir()
            self.assertEqual(locate_directories(target), (target / 'backgrounds/FS', target / 'backgrounds/dedicated_IFU'))
            science = Path(directory).resolve() / 'SUNBURST1'
            (science / 'backgrounds/FS').mkdir(parents=True)
            self.assertEqual(locate_directories(science), (science / 'backgrounds/FS', target / 'backgrounds/dedicated_IFU'))

    def test_plot_with_two_fs_groups_and_independent_ifu_grid(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            fs, ifu = root / 'target/backgrounds/FS', root / 'sky/backgrounds/dedicated_IFU'
            manifest = root / 'target/FS/background_groups.json'
            manifest.parent.mkdir(parents=True)
            manifest.write_text(json.dumps(dict(groups=[dict(id='group1'), dict(id='group2')])))
            write_pair(fs / 'group1', [1., 2., 3.])
            write_pair(fs / 'group2', [1.1, 2.1, 3.1])
            write_pair(ifu / 'sky/cube_background', [1.2, 1.8, 2.4, 3.])
            outputs = compare_backgrounds(fs, ifu, root / 'plots')
            self.assertEqual(len(outputs), 1)
            self.assertEqual(outputs[0].read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
            with (root / 'plots/G235M_F170LP_FS_IFU_noise_metrics.csv').open() as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 2)  # Each FS group is compared separately.
            self.assertIn('robust_scatter_fs_over_ifu', rows[0])
            _, _, flags = read_spectrum(ifu / 'sky/cube_background/G235M_F170LP_smoothed_bkg.csv')
            np.testing.assert_array_equal(flags, [False, True, False, False])

    def test_missing_pair_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            write_pair(root, [1., 2., 3.])
            (root / 'G235M_F170LP_median_bkg.csv').unlink()
            with self.assertRaisesRegex(ValueError, 'Missing raw/smoothed'):
                find_spectra(root)


if __name__ == '__main__':
    unittest.main()
