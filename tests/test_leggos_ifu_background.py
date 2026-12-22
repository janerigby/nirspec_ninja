"""Automatic dedicated-sky measurement in the LEGGOS IFU cube stages."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

from astropy.io import fits

from nirspec_ninja.pipeline import leggos


class DedicatedIFUBackgroundTests(unittest.TestCase):
    def test_spec3_measures_all_saved_configurations(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            product = 'Level3_J1241+2219-BACKGROUND_NOBG_SKYALIGN_XY0p1'
            association = root / 'asn.json'
            association.write_text(json.dumps({'products': [{'name': product}]}))
            cubes = [root / f'{product}_{config}_s3d.fits' for config in ('g235m-f170lp', 'g395m-f290lp')]
            for cube in cubes:
                cube.touch()
            # Unrelated cubes must not enter this measurement.
            (root / 'Level3_science_s3d.fits').touch()
            spec3 = Mock(output_dir=str(root))
            settings = dict(medium_smoothing_fraction=.3)
            with patch.object(leggos, 'check_pipeline_step_statuses'), \
                    patch('nirspec_ninja.subtract_background.fs_background.clone_spec3_parameters', return_value={}), \
                    patch('nirspec_ninja.pipeline.epoch_cubes.ensure_epoch_cubes', return_value=cubes), \
                    patch.object(leggos, 'close_pipeline_result') as close, \
                    patch('nirspec_ninja.subtract_background.ifu_background.extract_background',
                          return_value={'spectrum_path': 'background.csv'}) as extract, \
                    contextlib.redirect_stdout(io.StringIO()):
                leggos.run_jwst_spec3(spec3, association, ifu_background_context=settings)
            spec3.run.assert_called_once_with(association)
            close.assert_called_once_with(spec3.run.return_value)
            self.assertEqual([call.args[0] for call in extract.call_args_list], cubes)
            self.assertTrue(all(call.kwargs == settings for call in extract.call_args_list))

    def test_missing_cube_is_an_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            association = root / 'asn.json'
            association.write_text(json.dumps({'products': [{'name': 'missing'}]}))
            with patch.object(leggos, 'check_pipeline_step_statuses'), \
                    patch('nirspec_ninja.subtract_background.fs_background.clone_spec3_parameters', return_value={}), \
                    patch('nirspec_ninja.pipeline.epoch_cubes.ensure_epoch_cubes', return_value=[]), \
                    patch.object(leggos, 'close_pipeline_result'):
                with self.assertRaisesRegex(FileNotFoundError, 'No dedicated-background IFU cubes'):
                    leggos.run_jwst_spec3(Mock(output_dir=str(root)), association,
                                         ifu_background_context={})

    def test_pipeline_selects_named_and_role_backgrounds_only(self):
        for name, role, expected in [('J1241+2219-BACKGROUND', 'sci', True),
                                     ('UNNAMED', 'bkg', True), ('J1241+2219-A', 'sci', False)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                caldir = root / name / 'L2b' / role
                caldir.mkdir(parents=True)
                fits.PrimaryHDU(header=fits.Header({'GRATING': 'G235M', 'FILTER': 'F170LP'})).writeto(
                    caldir / 'test_cal.fits')
                with patch.object(leggos, 'Spec3Pipeline', return_value=Mock()), \
                        patch.object(leggos, 'apply_pipeline_parameters'), \
                        patch.object(leggos, 'make_offset_file', return_value=None), \
                        patch.object(leggos, 'writel3asn'), \
                        patch.object(leggos, 'run_jwst_spec3') as build, \
                        contextlib.redirect_stdout(io.StringIO()):
                    leggos.run_pipeline(name, output_root=root, reuse_calibrated=True,
                        rundet1=False, runspec2=False, clean_data=False,
                        run_bgsub=False, runfs_background=expected, run_background_diagnostics=False,
                        cube_resolutions=(.1,), runfs_spec2=False, runfs_spec3=False,
                        runfs_extract=False, runfs_gradients=False, runfs_sources=False,
                        medium_smoothing_fraction=.3)
                build.assert_called_once()
                self.assertIsNone(build.call_args.kwargs['fs_background_context'])
                if expected:
                    self.assertEqual(build.call_args.kwargs['ifu_background_context'], dict(
                        prism_smoothing_fraction=.02, high_smoothing_fraction=.4,
                        medium_smoothing_fraction=.3))
                else:
                    self.assertNotIn('ifu_background_context', build.call_args.kwargs)


if __name__ == '__main__':
    unittest.main()
