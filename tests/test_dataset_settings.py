"""Protect scientific defaults and dataset membership without running JWST steps."""
import contextlib
import inspect
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import asdf
from astropy.io import fits

from nirspec_ninja.pipeline import leggos, leggos_targets, leggos_fs_background_cubes
from nirspec_ninja.pipeline.dataset_settings import (
    canonical_target, cube_geometry, sunburst_groups, reduction_role,
)


class DatasetSettingsTests(unittest.TestCase):
    def test_program_paths_and_optional_filter(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / 'PID02566'
            second = root / 'PID09359'
            for folder in (first, second, root / 'notes'):
                folder.mkdir()
            self.assertEqual(leggos_targets.discover_programs(root),
                             [('02566', first), ('09359', second)])
            self.assertEqual(leggos_targets.discover_programs(second),
                             [('09359', second)])
            self.assertEqual(leggos_targets.discover_programs(root, ['09359']),
                             [('09359', second)])
            with self.assertRaisesRegex(ValueError, 'not found'):
                leggos_targets.discover_programs(second, ['02566'])
            with self.assertRaisesRegex(ValueError, 'No PID directories'):
                leggos_targets.discover_programs(root / 'notes')

    def test_skip_background_subtraction_and_legacy_alias(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root / 'PID09359' / 'NEW-TARGET'
            folder.mkdir(parents=True)
            (folder / 'input_uncal.fits').touch()
            for flag in ('--skip-background-subtraction', '--prepare-only'):
                with self.subTest(flag=flag), \
                        patch.object(leggos, 'run_pipeline') as run, \
                        patch('nirspec_ninja.artifacts.leggos.combine_reports'), \
                        contextlib.redirect_stdout(io.StringIO()):
                    leggos_targets.main(['--input-root', str(folder.parent),
                                         '--output-root', str(root / 'out'), flag])
                self.assertEqual(run.call_count, 1)
                self.assertFalse(run.call_args.kwargs['run_bgsub'])

    def test_preserved_offsets_and_unmeasured_grating(self):
        expected = {
            'COSMICEYE': ((0.04427999992913101, 0.13320000000023313),
                          (-0.016199999959098932, -0.16164000000005174)),
            'SGAS1429': ((0.0748, 0.1256), (0.0748, 0.1256)),
            'SGAS1110': ((0.2, 0.01368), (0.2, 0.01368)),
            'SGAS1527': ((0.154, 0.065), (0.104, 0.103)),
            'SGAS1050': ((0.09, 0.1184), (0.084, 0.1116)),
            'SGAS2111': ((-0.039, -0.134), (-0.039, -0.134)),
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = []
            for grating in ('PRISM', 'G235M', 'G235H', 'G140H', 'G395H'):
                path = root / (grating + '_cal.fits')
                fits.PrimaryHDU(header=fits.Header({'GRATING': grating})).writeto(path)
                files.append(path)
            for target, (prism, medium) in expected.items():
                with self.subTest(target=target):
                    destination = root / (target + '.asdf')
                    leggos.make_offset_file(target, files, destination)
                    with asdf.open(destination) as af:
                        self.assertEqual(af['units'], 'arcsec')
                        self.assertEqual(af['filename'], [p.name for p in files])
                        shifts = list(zip(af['raoffset'], af['decoffset']))
                        self.assertEqual(shifts[:3], [prism, medium, medium])
                        self.assertEqual(shifts[3], (0.11 - 0.05, -0.14)
                                         if target == 'SGAS1110' else (0., 0.))
                        self.assertEqual(shifts[4], (0., 0.))

    def test_new_targets_and_sunburst_do_not_receive_offsets(self):
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / 'offsets.asdf'
            for target in ('WAZ', 'NEW-GALAXY', 'SUNBURST'):
                self.assertIsNone(leggos.make_offset_file(target, [], destination))
                self.assertFalse(destination.exists())
                self.assertEqual(cube_geometry(target), {})
        self.assertEqual(cube_geometry('COSMICEYE'),
                         dict(nspax_x=59, nspax_y=65, ra_center=323.8028721, dec_center=-1.0287456))

    def test_sunburst_membership_including_individual_positions(self):
        p1 = 'jw02555001001_02101_00001_nrs1_cal.fits'
        p2 = 'jw02555002001_04101_00001_nrs1_cal.fits'
        self.assertEqual(sunburst_groups([p1, p2]), {'P1': [p1], 'P2P3': [p2]})
        self.assertEqual(sunburst_groups([p1]), {'P1': [p1]})
        with self.assertRaisesRegex(ValueError, 'membership'):
            sunburst_groups([p1, 'jw02555003001_08101_00001_nrs1_cal.fits'])

    def test_arbitrary_program_discovery_and_default_subtraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for pid, target in [('02566', 'WAZ'), ('02555', 'SUNBURST'), ('09999', 'NEW-GALAXY')]:
                folder = root / ('PID' + pid) / target
                folder.mkdir(parents=True)
                (folder / 'input_uncal.fits').touch()
            with patch.object(leggos, 'run_pipeline') as run, \
                    patch('nirspec_ninja.artifacts.leggos.combine_reports'), \
                    contextlib.redirect_stdout(io.StringIO()):
                leggos_targets.main(['--input-root', tmp, '--output-root', str(root / 'out'),
                                     '--pids', 'PID02566', '2555', '9999'])
            self.assertEqual([c.args[0] for c in run.call_args_list], ['WAZ', 'SUNBURST', 'NEW-GALAXY'])
            for call in run.call_args_list:
                self.assertTrue(call.kwargs['run_bgsub'])
                self.assertEqual(call.kwargs['background_source'], 'auto')
                self.assertTrue(call.kwargs['reduce_dedicated_backgrounds'])
            reduced = root / 'out' / 'NEW-GALAXY' / 'L2b' / 'sci'
            reduced.mkdir(parents=True)
            fits.PrimaryHDU(header=fits.Header({'PROGRAM': '09999'})).writeto(reduced / 'test_cal.fits')
            self.assertEqual(leggos_fs_background_cubes.discover_reduced_targets(root / 'out'),
                             [('NEW-GALAXY', 'NEW-GALAXY')])

    def test_extended_source_and_fs_defaults(self):
        defaults = inspect.signature(leggos.run_pipeline).parameters
        self.assertTrue(defaults['run_bgsub'].default)
        self.assertEqual(defaults['background_source'].default, 'auto')
        self.assertEqual(leggos.spec2_param_nested_dict['srctype']['source_type'], 'EXTENDED')
        self.assertEqual(leggos.fs_spec2_param_nested_dict['srctype']['source_type'], 'EXTENDED')
        self.assertEqual(canonical_target('SGAS1110-IFU-POS1'), 'SGAS1110')

    def test_cube_build_receives_legacy_offsets_only_for_known_targets(self):
        for target in ('SGAS1110', 'WAZ', 'SUNBURST'):
            with self.subTest(target=target), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                caldir = root / target / 'L2b' / 'sci'
                caldir.mkdir(parents=True)
                name = 'jw02555001001_02101_00001_nrs1_cal.fits'
                fits.PrimaryHDU(header=fits.Header({'GRATING': 'G140H'})).writeto(caldir / name)
                with patch.object(leggos, 'Spec3Pipeline', return_value=Mock()), \
                        patch.object(leggos, 'apply_pipeline_parameters') as apply, \
                        patch.object(leggos, 'run_jwst_spec3'), \
                        contextlib.redirect_stdout(io.StringIO()):
                    leggos.run_pipeline(target, reuse_calibrated=True, output_root=root,
                                        rundet1=False, runspec2=False, clean_data=False,
                                        run_bgsub=False, cube_resolutions=(.1,), run_background_diagnostics=False,
                                        runfs_spec2=False, runfs_spec3=False, runfs_extract=False,
                                        runfs_gradients=False, runfs_sources=False)
                settings = apply.call_args.args[1]['cube_build']
                if target == 'SGAS1110':
                    self.assertEqual(settings['nspax_x'], 59)
                    with asdf.open(settings['offset_file']) as af:
                        self.assertEqual(af['raoffset'], [0.11 - 0.05])
                        self.assertEqual(af['decoffset'], [-0.14])
                else:
                    self.assertNotIn('offset_file', settings)
                    self.assertNotIn('nspax_x', settings)

    def test_dedicated_backgrounds_are_calibrated_separately(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = root / 'raw'
            raw.mkdir()
            # Background-only archive directories must work too.
            fits.PrimaryHDU(header=fits.Header({'BKGDTARG': True})).writeto(raw / 'sky_uncal.fits')
            rates = root / 'out' / 'WAZ' / 'L2a' / 'bkg'
            rates.mkdir(parents=True)
            fits.PrimaryHDU(header=fits.Header({'DETECTOR': 'NRS1', 'GRATING': 'G235H'})).writeto(rates / 'sky_rate.fits')
            caldir = root / 'out' / 'WAZ' / 'L2b' / 'bkg'
            caldir.mkdir(parents=True)
            calibration = caldir / 'sky_cal.fits'
            fits.PrimaryHDU().writeto(calibration)
            with patch.object(leggos, 'preflight_crds'), \
                    patch.object(leggos, 'run_pipeline_tasks') as tasks, \
                    patch.object(leggos, 'Spec3Pipeline', return_value=Mock()), \
                    patch.object(leggos, 'apply_pipeline_parameters'), \
                    patch.object(leggos, 'run_clean_step'), \
                    patch.object(leggos, 'writel3asn') as association, \
                    patch.object(leggos, 'run_fixed_slit_pipeline') as fs, \
                    patch.object(leggos, 'run_jwst_spec3') as cube, \
                    patch('nirspec_ninja.artifacts.leggos.summarize_l2a'), \
                    contextlib.redirect_stdout(io.StringIO()):
                leggos.run_pipeline('WAZ', input_directories=[raw], output_root=root / 'out',
                                    rundet1=False, runfs_extract=False,
                                    runfs_spec3=False, runfs_gradients=False,
                                    run_bgsub=False, cube_resolutions=(.1,))
            worker, jobs, cores = tasks.call_args.args
            self.assertIs(worker, leggos.run_jwst_spec2)
            self.assertEqual(len(jobs), 1)
            self.assertEqual(Path(jobs[0][1]['output_dir']), root / 'out' / 'WAZ' / 'L2b' / 'bkg')
            self.assertEqual(jobs[0][1]['srctype']['source_type'], 'EXTENDED')
            cube.assert_called_once()
            self.assertEqual(association.call_args.args[0], [str(calibration)])
            self.assertEqual(fs.call_args.args[2], [rates / 'sky_rate.fits'])

    def test_role_selection_keeps_science_and_background_separate(self):
        from nirspec_ninja.pipeline.leggos_fs import discover_fs_targets
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reduced = root / 'SUNBURST1SKY'
            sky = reduced / 'L2a' / 'bkg' / 'sky_rate.fits'
            sky.parent.mkdir(parents=True)
            sky.touch()
            self.assertEqual(reduction_role(reduced), 'bkg')
            self.assertEqual(discover_fs_targets(root)[0]['rates'], [sky])
            science = reduced / 'L2a' / 'sci' / 'science_rate.fits'
            science.parent.mkdir(parents=True)
            science.touch()
            self.assertEqual(reduction_role(reduced), 'sci')
            self.assertEqual(discover_fs_targets(root)[0]['rates'], [science])

    def test_background_calibrations_support_cube_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            caldir = root / 'SUNBURST-SKY' / 'L2b' / 'bkg'
            caldir.mkdir(parents=True)
            calibration = caldir / 'jw02555003001_08101_00001_nrs1_cal.fits'
            calibration.touch()
            self.assertEqual(leggos_fs_background_cubes.discover_reduced_targets(root),
                             [('SUNBURST-SKY', 'SUNBURST')])
            with patch.object(leggos, 'Spec3Pipeline', return_value=Mock()), \
                    patch.object(leggos, 'apply_pipeline_parameters'), \
                    patch.object(leggos, 'writel3asn') as association, \
                    patch.object(leggos, 'run_jwst_spec3') as cube, \
                    contextlib.redirect_stdout(io.StringIO()):
                leggos.run_pipeline('SUNBURST-SKY', reuse_calibrated=True, output_root=root,
                                    rundet1=False, runspec2=False, clean_data=False,
                                    run_bgsub=False, cube_resolutions=(.1,),
                                    runfs_spec2=False, runfs_spec3=False, runfs_extract=False,
                                    runfs_gradients=False, runfs_sources=False)
            cube.assert_called_once()
            self.assertEqual(association.call_args.args[0], [str(calibration)])


if __name__ == '__main__':
    unittest.main()
