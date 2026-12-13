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
from nirspec_ninja.diagnostics.rerun_leggos_gradients import main, discover_jobs, group_for_job
from nirspec_ninja.subtract_background.fs_background import SlitPixels


class PrismSmoothingTests(unittest.TestCase):
    def test_plan_recovers_jobs_without_members_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fs = root / 'SGAS1527/FS'
            l3 = fs / 'pointings/p01/L3'
            l3.mkdir(parents=True)
            (l3 / 'Level3_SGAS1527_FS_g235m-f170lp_s200a1_s000000001_s2d.fits').touch()
            group = dict(id='bg_test', target='SGAS1527')
            (fs / 'background_groups.json').write_text(json.dumps(dict(groups=[group])))
            directory = root / 'SGAS1527/backgrounds/FS/bg_test'
            self.assertEqual(discover_jobs(root), [(directory, 'SGAS1527')])
            self.assertEqual(group_for_job(directory), group)
            legacy = fs / 'backgrounds/bg_test'
            legacy.mkdir(parents=True)
            (legacy / 'FS_bkg_override.txt').write_text('reviewed choices\n')
            self.assertEqual(discover_jobs(root), [(legacy, 'SGAS1527')])
            self.assertEqual(group_for_job(legacy), group)
            with patch('nirspec_ninja.pipeline.fs_background_groups.fit_background_group',
                       return_value='background.csv') as fit, contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(['--root', tmp, '--targets', 'SGAS1527']), 0)
            self.assertEqual(fit.call_args.args, (fs, group))

    def test_dated_epoch_products_are_discovered_and_target_filter_keeps_them(self):
        with tempfile.TemporaryDirectory() as tmp:
            for epoch in ('2024-02-27', '2024-05-07'):
                l3 = Path(tmp) / 'SGAS1110-IFU-POS1' / 'FS' / epoch / 'L3'
                l3.mkdir(parents=True)
                (l3 / 'Level3_SGAS1110_FS_G235H-F170LP_s200a1_s2d.fits').touch()
            with patch('nirspec_ninja.diagnostics.fs_gradients.make_fs_gradient_report',
                       return_value='plot.png') as report, contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(['--root', tmp, '--use-bkg-overrides',
                                      '--targets', 'SGAS1110-IFU-POS1']), 0)
            self.assertEqual(report.call_count, 2)
            self.assertEqual({call.args[0].name for call in report.call_args_list},
                             {'2024-02-27', '2024-05-07'})

    def test_cli_rejects_invalid_scales(self):
        for value in ('0', '-1', '1.1', 'nan', 'inf'):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    main(['--prism-smoothing', value])
                self.assertEqual(error.exception.code, 2)

    def test_cli_forwards_scale_and_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            l3 = Path(tmp) / 'TARGET' / 'FS' / 'L3'
            l3.mkdir(parents=True)
            (l3 / 'Level3_TARGET_FS_PRISM-CLEAR_s200a1_s2d.fits').touch()
            for extra, expected in (([], .02), (['--prism-smoothing', '0.04'], .04)):
                with patch('nirspec_ninja.diagnostics.fs_gradients.make_fs_gradient_report',
                           return_value='plot.png') as report, contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(main(['--root', tmp] + extra), 0)
                    self.assertEqual(report.call_args.kwargs['prism_smoothing_fraction'], expected)

    def test_h_and_m_options_are_independent_fractions(self):
        with tempfile.TemporaryDirectory() as tmp:
            l3 = Path(tmp) / 'TARGET' / 'FS' / 'L3'
            l3.mkdir(parents=True)
            (l3 / 'Level3_TARGET_FS_G235H-F170LP_s200a1_s2d.fits').touch()
            for extra, high, medium in [([], .4, .2), (['--Hsmoothing', '.6'], .6, .2),
                                         (['--Msmoothing', '.3'], .4, .3)]:
                with patch('nirspec_ninja.diagnostics.fs_gradients.make_fs_gradient_report', return_value='plot.png') as report, \
                        contextlib.redirect_stdout(io.StringIO()):
                    main(['--root', tmp] + extra)
                self.assertEqual(report.call_args.kwargs['high_smoothing_fraction'], high)
                self.assertEqual(report.call_args.kwargs['medium_smoothing_fraction'], medium)
        for option in ('--Hsmoothing', '--Msmoothing'):
            for value in ('0', '-1', '1.1', 'nan', 'inf'):
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    main([option, value])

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
            for scale in (None, .02):
                out = root / ('raw' if scale is None else 'smooth')
                with patch('nirspec_ninja.diagnostics.fs_gradients.bg.read_slit_pixels',
                           side_effect=lambda _: iter([slit])), contextlib.redirect_stdout(io.StringIO()):
                    make_fs_gradient_report(root, out, 'TARGET', jbt_background=False,
                                            detect_traces=False, prism_smoothing_fraction=scale)
                raw = np.loadtxt(out / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', skiprows=1)
                fitted = np.loadtxt(out / 'PRISM_CLEAR_smoothed_bkg.csv', delimiter=',', skiprows=1)
                np.testing.assert_allclose(raw[:, 1], noisy)
                if scale is None:
                    np.testing.assert_allclose(fitted[:, 1], noisy)
                else:
                    self.assertLess(np.std(fitted[:, 1] - truth), .3 * np.std(noisy - truth))
                metadata = json.loads((out / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
                self.assertEqual(metadata['prism_smoothing_fraction'], scale)
                settings = json.loads((out / 'diagnostic_settings.json').read_text())
                self.assertEqual(settings['prism_smoothing_fraction'], scale)


if __name__ == '__main__':
    unittest.main()
