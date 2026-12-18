"""The complete FS launcher discovers jobs without IFU CALs and reports failures."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from nirspec_ninja.pipeline import leggos_fs as cli


class LeggosFSTests(unittest.TestCase):
    def inputs(self, root, name='SGAS1110-IFU-POS1', stage='L2a/sci', suffix='rate'):
        folder = root / name / stage
        folder.mkdir(parents=True)
        (folder / f'input_{suffix}.fits').touch()

    def test_selected_science_automatically_prepares_sky_first(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.inputs(root, 'J1241+2219')
            self.inputs(root, 'WAZ-SKY', 'L2a/bkg')
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline', return_value=['s2d']) as run, \
                    patch('nirspec_ninja.pipeline.background_diagnostics.refresh_background_diagnostics'), \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(['--root', tmp, '--targets', 'J1241+2219'])
            self.assertEqual([call.args[1].name for call in run.call_args_list],
                             ['WAZ-SKY', 'J1241+2219'])

    def test_sky_only_does_not_recalibrate_science(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.inputs(root, 'SUNBURST-POS1')
            self.inputs(root, 'SUNBURST1SKY', 'L2a/bkg')
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline', return_value=['s2d']) as run, \
                    patch('nirspec_ninja.pipeline.background_diagnostics.refresh_background_diagnostics'), \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(['--root', tmp, '--sky-only'])
            run.assert_called_once()
            self.assertEqual(run.call_args.args[1].name, 'SUNBURST1SKY')

    def test_default_runs_all_fs_stages_from_rates_without_ifu_cals(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.inputs(root)
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline', return_value=['spectrum.csv']) as run, \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                cli.main(['--output-root', tmp, '--cores', '2'])
            self.assertIn('1 target(s)', output.getvalue())
            self.assertEqual(run.call_args.args[:2], ('SGAS1110', root.resolve() / 'SGAS1110-IFU-POS1'))
            for stage in ('runspec2', 'runspec3', 'runextract', 'rungradients', 'runsources'):
                self.assertIs(run.call_args.kwargs[stage], True)
            self.assertEqual(run.call_args.kwargs['cores2use'], 2)
            self.assertNotIn('fs_crowding_notes', run.call_args.kwargs)
            self.assertEqual(json.loads((root / 'leggos_fs_summary.json').read_text())[0]['status'], 'ok')

    def test_reuse_calibrated_skips_only_spec2_and_target_filter_works(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ('target1', 'target2'):
                self.inputs(root, name, 'FS/L2b', 'cal')
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline', return_value=['spectrum.csv']) as run, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(['--root', tmp, '--reuse-calibrated', '--targets', 'target2'])
            run.assert_called_once()
            self.assertEqual(run.call_args.args[0], 'target2')
            self.assertIs(run.call_args.kwargs['runspec2'], False)
            self.assertIs(run.call_args.kwargs['runsources'], True)

    def test_dry_run_writes_nothing_and_zero_targets_is_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
                cli.main(['--root', tmp])
            self.assertEqual(error.exception.code, 2)
            self.inputs(root)
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline') as run, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(['--root', tmp, '--dry-run'])
            run.assert_not_called()
            self.assertFalse((root / 'leggos_fs_summary.json').exists())

    def test_backgrounds_only_preserves_s2ds_calibrations_and_source_products(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.inputs(root, stage='FS/L2b', suffix='cal')
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline', return_value=['existing_s2d.fits']) as run, \
                    contextlib.redirect_stdout(io.StringIO()):
                cli.main(['--root', tmp, '--backgrounds-only', '--Hsmoothing', '.6',
                          '--Msmoothing', '.3', '--prism-smoothing', '.04'])
            for stage in ('runspec2', 'runspec3', 'runextract', 'runsources'):
                self.assertIs(run.call_args.kwargs[stage], False)
            self.assertIs(run.call_args.kwargs['rungradients'], True)
            self.assertEqual(run.call_args.kwargs['high_smoothing_fraction'], .6)
            self.assertEqual(run.call_args.kwargs['medium_smoothing_fraction'], .3)
            self.assertEqual(run.call_args.kwargs['prism_smoothing_fraction'], .04)

    def test_failure_is_saved_and_next_target_still_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.inputs(root, 'target1')
            self.inputs(root, 'target2')
            with patch.object(cli.pipeline, 'run_fixed_slit_pipeline',
                              side_effect=[ValueError('bad calibration'), ['spectrum.csv']]) as run, \
                    contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError, 'target1'):
                    cli.main(['--root', tmp])
            self.assertEqual(run.call_count, 2)
            rows = json.loads((root / 'leggos_fs_summary.json').read_text())
            self.assertEqual([r['status'] for r in rows], ['failed', 'ok'])


if __name__ == '__main__':
    unittest.main()
