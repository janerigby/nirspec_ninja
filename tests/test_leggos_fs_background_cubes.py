"""Packaged cube launcher preflight and stage selection; no reductions."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.io import fits
from nirspec_ninja.pipeline import background_subtract_IFUcubes as cli


class BackgroundCubeLauncherTests(unittest.TestCase):
    def test_sunburst_combined_ifu_reuses_cube_without_fs_or_spec3_rebuild(self):
        import json
        import numpy as np
        from unittest.mock import Mock
        from nirspec_ninja.pipeline import combined_cubes, epoch_background
        names = ['SUNBURST-POS1', 'SUNBURST-POS2', 'SUNBURST-POS3']
        for index, name in enumerate(names):
            caldir = self.output / name / 'L2b' / 'sci'
            caldir.mkdir(parents=True)
            with fits.open(self.output / self.name / 'L2b/sci/test_cal.fits') as hdus:
                hdus.writeto(caldir / f'position{index}_cal.fits')
        sky = self.output / 'SUNBURST1SKY/backgrounds/dedicated_IFU/SUNBURST1SKY/sky_s3d'
        sky.mkdir(parents=True)
        (sky / 'PRISM_CLEAR_smoothed_bkg.csv').write_text(
            'wavelength_um,median_bkg_MJy_sr,interpolated\n1,0.1,0\n2,0.2,0\n')
        sky_cube = sky / 'sky_s3d.fits'
        fits.PrimaryHDU(header=fits.Header(dict(EXPSTART=60000., EXPEND=60000.001))).writeto(sky_cube)
        (sky / 'PRISM_CLEAR_smoothed_bkg.json').write_text(json.dumps(dict(input_cube=str(sky_cube))))
        with patch.object(cli.pipeline, 'make_offset_file', return_value=None), \
                patch.object(cli.pipeline, 'apply_pipeline_parameters'), \
                patch.object(cli.pipeline, 'run_jwst_spec3') as run, \
                contextlib.redirect_stdout(io.StringIO()):
            combined_cubes.main(['--output-root', str(self.output), '--targets', *names])
        run.assert_called_once()
        context = run.call_args.kwargs['fs_background_context']
        self.assertEqual(len({r['epoch'] for r in context['epoch_rows']}), 1)
        estimate = context['background_provider']('PRISM', 'CLEAR', np.array([1., 2.]), context['epoch_rows'][0]['epoch'])
        np.testing.assert_allclose(estimate['brightness'], [.1, .2])
        self.assertEqual(estimate['used'][0]['source'], 'dedicated_IFU_smoothed')
        association = Path(run.call_args.args[1])
        product = json.loads(association.read_text())['products'][0]
        self.assertEqual(len(product['members']), 3)
        cube = association.parent / (product['name'] + '_s3d.fits')
        fits.PrimaryHDU(header=fits.Header({'GRATING': 'PRISM', 'FILTER': 'CLEAR'})).writeto(cube)
        spec3 = Mock(output_dir=str(association.parent))
        with patch.object(epoch_background, 'clone_spec3_parameters', return_value={}), \
                patch.object(epoch_background, 'cube_wavelengths', return_value=np.array([1., 2.])), \
                patch.object(epoch_background, 'subtract_cube_background') as subtract:
            epoch_background.run_epoch_background(spec3, str(association), context)
        spec3.run.assert_not_called()
        subtract.assert_called_once()
        self.assertIn('BGSUB', subtract.call_args.args[2].name)

    def setUp(self):
        diagnostics = patch('nirspec_ninja.pipeline.background_diagnostics.refresh_background_diagnostics')
        diagnostics.start()
        self.addCleanup(diagnostics.stop)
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
        self.curve = reduced / 'backgrounds' / 'FS' / 'PRISM_CLEAR_smoothed_bkg.csv'
        self.curve.parent.mkdir(parents=True)
        self.curve.write_text('wavelength_um,median_bkg_MJy_sr,interpolated\n1,0.1,0\n2,0.2,0\n')
        self.curve.with_suffix('.json').write_text(json.dumps(dict(members=[dict(start_mjd=60000., end_mjd=60000.001)])))
        self.args = ['--output-root', str(self.output),
                     '--pids', '03843', '--targets', self.name]

    def test_dry_run_validates_without_running_pipeline(self):
        with patch.object(cli.pipeline, 'run_pipeline') as run, contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args + ['--dry-run'])
        run.assert_not_called()

    def test_missing_background_stops_before_reduction(self):
        self.curve.unlink()
        with patch.object(cli.pipeline, 'run_pipeline') as run:
            with self.assertRaisesRegex(FileNotFoundError, 'Expected FS background missing'):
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
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(self.args + ['--cube-resolutions', '0.1', '0.05'])
        run.assert_called_once()
        self.assertEqual(run.call_args.args, ('SGAS1110',))
        kwargs = run.call_args.kwargs
        for stage in ('rundet1', 'runspec2', 'clean_data', 'runfs_spec2', 'runfs_spec3',
                      'runfs_extract', 'runfs_gradients', 'runfs_sources', 'run_background_diagnostics'):
            self.assertIs(kwargs[stage], False, stage)
        for stage in ('runspec3', 'run_bgsub', 'runfs_background'):
            self.assertIs(kwargs[stage], True, stage)
        self.assertIs(kwargs['reuse_calibrated'], True)
        self.assertNotIn('input_directories', kwargs)
        self.assertEqual(kwargs['background_source'], 'auto')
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

    def combined_args(self):
        second = self.output / 'SGAS1110-IFU-POS2'
        caldir = second / 'L2b' / 'sci'
        caldir.mkdir(parents=True)
        with fits.open(self.output / self.name / 'L2b' / 'sci' / 'test_cal.fits') as hdus:
            hdus.writeto(caldir / 'second_cal.fits')
        curve = second / 'backgrounds' / 'FS' / self.curve.name
        curve.parent.mkdir(parents=True)
        curve.write_text(self.curve.read_text())
        curve.with_suffix('.json').write_text(self.curve.with_suffix('.json').read_text())
        return ['--output-root', str(self.output), '--targets', self.name, second.name,
                ]

    def test_combined_dry_run_does_not_create_products(self):
        args = self.combined_args()
        with patch.object(cli.pipeline, 'run_jwst_spec3') as run, contextlib.redirect_stdout(io.StringIO()):
            cli.main(args + ['--dry-run'])
        run.assert_not_called()
        self.assertFalse((self.output / 'SGAS1110').exists())

    def test_background_manifest_changes_do_not_require_nobg_rebuild(self):
        args = self.combined_args()
        with patch.object(cli.pipeline, 'make_offset_file', return_value=None), \
                patch.object(cli.pipeline, 'apply_pipeline_parameters'), \
                patch.object(cli.pipeline, 'run_pipeline'), \
                patch.object(cli.pipeline, 'run_jwst_spec3'), \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(args)
        path = self.output / 'SGAS1110/L3/combined_PRISM-CLEAR_inputs.json'
        saved = json.loads(path.read_text())
        saved['backgrounds'] = [dict(epoch='legacy-background-key')]
        path.write_text(json.dumps(saved))
        original = path.read_bytes()
        with patch.object(cli.pipeline, 'run_pipeline') as individual, \
                patch.object(cli.pipeline, 'run_jwst_spec3') as combined, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(args + ['--dry-run'])
        individual.assert_not_called()
        combined.assert_not_called()
        self.assertEqual(path.read_bytes(), original)

        for key, value in [('files', saved['files'][:-1]), ('cube_resolutions', [.05])]:
            with self.subTest(changed=key):
                changed = dict(saved, **{key: value})
                path.write_text(json.dumps(changed))
                with patch.object(cli.pipeline, 'run_pipeline') as individual, \
                        contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaisesRegex(ValueError, key + r'.*--rebuild-nobg'):
                        cli.main(args + ['--dry-run'])
                individual.assert_not_called()

    def test_combined_uses_union_and_separate_background_assignments(self):
        from unittest.mock import Mock
        args = self.combined_args()
        with patch.object(cli.pipeline, 'make_offset_file', return_value=None), \
                patch.object(cli.pipeline, 'run_pipeline') as individual, \
                patch.object(cli.pipeline, 'Spec3Pipeline', return_value=Mock()), \
                patch.object(cli.pipeline, 'apply_pipeline_parameters') as apply, \
                patch.object(cli.pipeline, 'run_jwst_spec3') as run, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(args)
        run.assert_called_once()
        self.assertEqual(individual.call_count, 2)
        self.assertEqual({call.kwargs['output_target'] for call in individual.call_args_list},
                         {self.name, 'SGAS1110-IFU-POS2'})
        context = run.call_args.kwargs['fs_background_context']
        self.assertEqual(len({row['epoch'] for row in context['epoch_rows']}), 2)
        association = __import__('json').loads(Path(run.call_args.args[1]).read_text())
        self.assertEqual(len(association['products'][0]['members']), 2)
        self.assertTrue(association['products'][0]['name'].endswith('_XY0p1'))
        settings = apply.call_args.args[1]['cube_build']
        self.assertEqual(settings['coord_system'], 'skyalign')
        self.assertNotIn('nspax_x', settings)
        self.assertNotIn('ra_center', settings)

    def test_combined_product_scale_survives_jwst_output_path_generation(self):
        args = self.combined_args()
        # Use JWST's actual output naming, which strips decimal extensions
        # from the previous XY0.1 and XY0.05 product names.
        spec3 = cli.pipeline.Spec3Pipeline()
        products = []
        with patch.object(cli.pipeline, 'make_offset_file', return_value=None), \
                patch.object(cli.pipeline, 'apply_pipeline_parameters'), \
                patch.object(cli.pipeline, 'run_pipeline'), \
                patch.object(cli.pipeline, 'run_jwst_spec3') as run, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(args + ['--cube-resolutions', '0.1', '0.05'])
        for call in run.call_args_list:
            association = __import__('json').loads(Path(call.args[1]).read_text())
            product = association['products'][0]['name']
            result = Path(spec3.make_output_path(basepath=product, suffix='s3d'))
            self.assertTrue(result.name.startswith(product + '_'), result.name)
            products.append(product)
        self.assertEqual(len(products), 2)
        self.assertTrue(products[0].endswith('_XY0p1'))
        self.assertTrue(products[1].endswith('_XY0p05'))

    def test_combined_missing_background_stops_before_spec3(self):
        args = self.combined_args()
        self.curve.unlink()
        with patch.object(cli.pipeline, 'run_jwst_spec3') as run:
            with self.assertRaisesRegex(FileNotFoundError, 'Expected FS background missing'):
                cli.main(args)
        run.assert_not_called()

    def test_default_combines_without_target_or_grating_arguments(self):
        self.combined_args()
        with patch.object(cli.pipeline, 'run_pipeline') as individual, \
                patch('nirspec_ninja.pipeline.combined_cubes.build_combined_cubes') as combined, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(['--output-root', str(self.output)])
        self.assertEqual(individual.call_count, 2)
        self.assertEqual(combined.call_count, 2)  # preflight, then build
        options, members = combined.call_args.args
        self.assertEqual((options.grating, options.filter), ('PRISM', 'CLEAR'))
        self.assertEqual(len(members), 2)
        self.assertFalse(options.dry_run)

    def test_combination_discovers_shared_configurations_independently(self):
        from nirspec_ninja.pipeline.combined_cubes import discover_combined_jobs
        self.combined_args()
        names = [self.name, 'SGAS1110-IFU-POS2']
        for name in names:
            caldir = self.output / name / 'L2b' / 'sci'
            fits.PrimaryHDU(header=fits.Header({'GRATING': 'G235M', 'FILTER': 'F170LP'})).writeto(
                caldir / 'medium_cal.fits')
        # A configuration present at only one pointing must not get a mosaic.
        fits.PrimaryHDU(header=fits.Header({'GRATING': 'G140H', 'FILTER': 'F100LP'})).writeto(
            self.output / self.name / 'L2b' / 'sci' / 'high_cal.fits')
        jobs = [(name, 'SGAS1110') for name in names]
        plans = discover_combined_jobs(self.output, jobs)
        self.assertEqual({(target, grating, filt) for target, grating, filt, _ in plans},
                         {('SGAS1110', 'PRISM', 'CLEAR'), ('SGAS1110', 'G235M', 'F170LP')})
        self.assertTrue(all(len(members) == 2 for _, _, _, members in plans))

    def test_combination_can_be_disabled(self):
        args = self.combined_args()
        with patch.object(cli.pipeline, 'run_pipeline') as individual, \
                patch('nirspec_ninja.pipeline.combined_cubes.build_combined_cubes') as combined, \
                contextlib.redirect_stdout(io.StringIO()):
            cli.main(args + ['--no-combine-pointings'])
        self.assertEqual(individual.call_count, 2)
        combined.assert_not_called()

    def test_j1241_background_gets_individual_cube_but_is_excluded_from_mosaic(self):
        from nirspec_ninja.pipeline.combined_cubes import mosaic_target
        names = ['J1241+2219-' + suffix for suffix in ('A', 'B', 'BACKGROUND', 'C', 'D')]
        for index, name in enumerate(names):
            reduced = self.output / name
            caldir = reduced / 'L2b' / 'sci'
            caldir.mkdir(parents=True)
            with fits.open(self.output / self.name / 'L2b' / 'sci' / 'test_cal.fits') as hdus:
                hdus.writeto(caldir / f'position{index}_cal.fits')
            curve = reduced / 'backgrounds' / 'FS' / self.curve.name
            curve.parent.mkdir(parents=True)
            curve.write_text(self.curve.read_text())
            curve.with_suffix('.json').write_text(self.curve.with_suffix('.json').read_text())
        with patch.object(cli.pipeline, 'run_pipeline') as individual, \
                patch('nirspec_ninja.pipeline.combined_cubes.build_combined_cubes') as combined, \
                contextlib.redirect_stdout(io.StringIO()) as output:
            cli.main(['--output-root', str(self.output), '--targets', *names, '--background-source', 'FS'])
        self.assertEqual(individual.call_count, 4)
        self.assertEqual(combined.call_count, 2)
        options, members = combined.call_args.args
        self.assertEqual((options.grating, options.filter), ('PRISM', 'CLEAR'))
        self.assertEqual({name for name, _ in members}, set(names) - {'J1241+2219-BACKGROUND'})
        self.assertEqual({target for _, target in members}, {'J1241+2219'})
        self.assertEqual(mosaic_target('J1241+2219-A'), 'J1241+2219')
        self.assertEqual(mosaic_target('NEW-GALAXY'), 'NEW-GALAXY')
        self.assertEqual(mosaic_target('SPT0418-47'), 'SPT0418-47')
        self.assertNotIn('J1241+2219-BACKGROUND:', output.getvalue())


if __name__ == '__main__':
    unittest.main()
