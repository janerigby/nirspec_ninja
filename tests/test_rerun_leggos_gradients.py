"""PRISM smoothing options and the saved background used for subtraction."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from astropy.io import fits

from nirspec_ninja.diagnostics.fs_gradients import make_fs_gradient_report
from nirspec_ninja.diagnostics.rerun_leggos_gradients import main
from nirspec_ninja.subtract_background.fs_background import SlitPixels


class PrismSmoothingTests(unittest.TestCase):
    def test_cli_rejects_invalid_scales(self):
        for value in ('0', '-1', 'nan', 'inf'):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    main(['--prism-smoothing', value])
                self.assertEqual(error.exception.code, 2)

    def test_cli_forwards_scale_and_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            l3 = Path(tmp) / 'TARGET' / 'FS' / 'L3'
            l3.mkdir(parents=True)
            (l3 / 'Level3_TARGET_FS_PRISM-CLEAR_s200a1_s2d.fits').touch()
            for extra, expected in (([], .1), (['--prism-smoothing', '0.2'], .2)):
                with patch('nirspec_ninja.diagnostics.fs_gradients.make_fs_gradient_report',
                           return_value='plot.png') as report, contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(main(['--root', tmp, '--use-bkg-overrides'] + extra), 0)
                    self.assertEqual(report.call_args.kwargs['prism_smoothing_um'], expected)

    def test_prism_saved_fit_suppresses_noise_and_retains_raw_median(self):
        wave = np.linspace(.7, 5.3, 1200)
        truth = .2 + .03 * wave + .002 * wave**2
        noisy = truth + .015 * np.sin(2 * np.pi * wave / .025)
        brightness = np.tile(noisy, (30, 1))
        slit = SlitPixels('S200A1', brightness, np.tile(wave, (30, 1)),
                          np.full_like(brightness, .01), None)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'TARGET' / 'FS'
            (root / 'L3').mkdir(parents=True)
            header = fits.Header({'GRATING': 'PRISM', 'FILTER': 'CLEAR'})
            fits.PrimaryHDU(header=header).writeto(
                root / 'L3' / 'Level3_TARGET_FS_PRISM-CLEAR_s200a1_s2d.fits')
            for scale in (None, .1):
                out = root / ('raw' if scale is None else 'smooth')
                with patch('nirspec_ninja.diagnostics.fs_gradients.bg.read_slit_pixels',
                           side_effect=lambda _: iter([slit])), contextlib.redirect_stdout(io.StringIO()):
                    make_fs_gradient_report(root, out, 'TARGET', jbt_background=False,
                                            detect_traces=False, prism_smoothing_um=scale)
                raw = np.loadtxt(out / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', skiprows=1)
                fitted = np.loadtxt(out / 'PRISM_CLEAR_smoothed_bkg.csv', delimiter=',', skiprows=1)
                np.testing.assert_allclose(raw[:, 1], noisy)
                if scale is None:
                    np.testing.assert_allclose(fitted[:, 1], noisy)
                else:
                    self.assertLess(np.std(fitted[:, 1] - truth), .3 * np.std(noisy - truth))
                metadata = json.loads((out / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
                self.assertEqual(metadata['prism_smoothing_um'], scale)
                settings = json.loads((out / 'diagnostic_settings.json').read_text())
                self.assertEqual(settings['prism_smoothing_um'], scale)


if __name__ == '__main__':
    unittest.main()
