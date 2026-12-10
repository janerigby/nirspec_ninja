"""Packaged cube launcher preflight and stage selection; no reductions."""
import contextlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.io import fits
from nirspec_ninja.pipeline import leggos_fs_background_cubes as cli


class BackgroundCubeLauncherTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root / 'reduced'
        self.name = 'SGAS1110-IFU-POS1'
        reduced = self.output / self.name
        caldir = reduced / 'L2b' / 'sci'
        caldir.mkdir(parents=True)
        fits.PrimaryHDU(header=fits.Header({'GRATING': 'PRISM', 'FILTER': 'CLEAR', 'PROGRAM': '03843',
            'OBSERVTN': '004', 'VISIT': '001', 'DATE-OBS': '2023-02-25',
            'EXPSTART': 60000., 'EXPEND': 60000.001})).writeto(
            caldir / 'test_cal.fits')
        self.curve = reduced / 'FS' / 'diagnostics' / 'PRISM_CLEAR_smoothed_bkg.csv'
        self.curve.parent.mkdir(parents=True)
        self.curve.write_text('wavelength_um,median_bkg_MJy_sr,interpolated\n1,0.1,0\n')
        self.args = ['--output-root', str(self.output),
                     '--pids', '03843', '--targets', self.name]

    def test_dry_run_validates_without_running_pipeline(self):
        with patch.object(cli.pipeline, 'run_pipeline') as run, contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args + ['--dry-run'])
        run.assert_not_called()

    def test_missing_background_stops_before_reduction(self):
        self.curve.unlink()
        with patch.object(cli.pipeline, 'run_pipeline') as run:
            with self.assertRaisesRegex(FileNotFoundError, 'Missing saved FS background'):
                cli.main(self.args)
        run.assert_not_called()

    def test_prepare_mode_never_runs_ifu_pipeline_or_requires_combined_background(self):
        self.curve.unlink()
        with patch.object(cli.pipeline, 'run_pipeline') as run, \
                patch('nirspec_ninja.pipeline.epochs.prepare_epoch_fs') as prepare, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args + ['--prepare-epoch-backgrounds'])
        run.assert_not_called()
        prepare.assert_called_once()
        self.assertTrue((self.output / 'background_epochs.csv').exists())

    def test_only_cube_stages_are_enabled(self):
        with patch.object(cli.pipeline, 'run_pipeline') as run, \
                patch('nirspec_ninja.artifacts.leggos.combine_reports'), \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args + ['--cube-resolutions', '0.1', '0.05'])
        run.assert_called_once()
        self.assertEqual(run.call_args.args, ('SGAS1110',))
        kwargs = run.call_args.kwargs
        for stage in ('rundet1', 'runspec2', 'clean_data', 'runfs_spec2', 'runfs_spec3',
                      'runfs_extract', 'runfs_gradients', 'runfs_sources'):
            self.assertIs(kwargs[stage], False, stage)
        for stage in ('runspec3', 'run_bgsub', 'runfs_background'):
            self.assertIs(kwargs[stage], True, stage)
        self.assertIs(kwargs['reuse_calibrated'], True)
        self.assertNotIn('input_directories', kwargs)
        self.assertEqual(kwargs['background_source'], 'FS')
        self.assertEqual(kwargs['cube_resolutions'], (.1, .05))
        self.assertEqual(kwargs['output_target'], self.name)

    def test_real_pipeline_reaches_spec3_without_raw_or_rate_data(self):
        # Exercise run_pipeline itself, not just the launcher's argument routing.
        from unittest.mock import Mock
        with patch.object(cli.pipeline, 'make_offset_file'), \
                patch.object(cli.pipeline, 'writel3asn'), \
                patch.object(cli.pipeline, 'Spec3Pipeline', return_value=Mock()), \
                patch.object(cli.pipeline, 'apply_pipeline_parameters'), \
                patch.object(cli.pipeline, 'run_jwst_spec3') as spec3, \
                patch('nirspec_ninja.artifacts.leggos.summarize_l2a') as summarize, \
                patch('nirspec_ninja.artifacts.leggos.combine_reports'), \
                patch.object(Path, 'rglob', side_effect=AssertionError('Raw discovery attempted')), \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args)
        spec3.assert_called_once()
        summarize.assert_not_called()
        context = spec3.call_args.kwargs['fs_background_context']
        self.assertEqual(context['diagnostic_spectra_dir'], self.curve.parent.resolve())

    def test_default_discovery_does_not_require_pid_or_raw_directories(self):
        with patch.object(cli.pipeline, 'run_pipeline') as run, contextlib.redirect_stdout(io.StringIO()):
            cli.main(['--output-root', str(self.output), '--dry-run'])
        run.assert_not_called()


if __name__ == '__main__':
    unittest.main()
