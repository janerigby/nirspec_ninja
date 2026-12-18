"""Epoch decisions, cube preservation, and routing without raw data or CRDS."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy import units as u
from jwst import datamodels

from nirspec_ninja.pipeline.epochs import plan_epochs, prepare_epoch_fs, file_epochs
from nirspec_ninja.pipeline import epoch_background as workflow
from nirspec_ninja.subtract_background import fs_background as bg


def calibration(root, name, date, observation='002', grating='G235H', filt='F170LP'):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    start = Time(date).mjd
    fits.PrimaryHDU(header=fits.Header(dict(PROGRAM='03843', OBSERVTN=observation,
        VISIT='001', GRATING=grating, FILTER=filt, **{'DATE-OBS': date[:10]},
        EXPSTART=start, EXPEND=start + .001))).writeto(path)
    return path


def cube(path):
    from astropy.modeling import models
    from gwcs import WCS, coordinate_frames as cf
    wave = np.array([1., 1.12, 1.4, 2.])
    spatial = cf.Frame2D(name='spatial', axes_order=(0, 1), unit=(u.deg, u.deg))
    spectral = cf.SpectralFrame(name='spectral', axes_order=(2,), unit=u.um)
    output = cf.CompositeFrame([spatial, spectral], name='world')
    detector = cf.CoordinateFrame(3, ('SPATIAL', 'SPATIAL', 'SPECTRAL'),
        axes_order=(0, 1, 2), unit=(u.pix, u.pix, u.pix), name='detector')
    transform = (models.Linear1D(slope=.1 * u.deg / u.pix, intercept=0 * u.deg)
        & models.Linear1D(slope=.1 * u.deg / u.pix, intercept=0 * u.deg)
        & models.Tabular1D(points=np.arange(4) * u.pix, lookup_table=wave * u.um))
    with datamodels.IFUCubeModel(data=np.full((4, 2, 2), 10., np.float32),
            err=np.full((4, 2, 2), .2, np.float32), dq=np.zeros((4, 2, 2), np.uint32)) as model:
        model.meta.wcs = WCS([(detector, transform), (output, None)])
        model.meta.bunit_data = 'MJy/sr'
        model.meta.instrument.grating = 'G235H'
        model.meta.instrument.filter = 'F170LP'
        model.dq[0, 0, 0] = 1
        model.save(path)
    return wave


def estimate(wave, values):
    return dict(wavelength=wave, brightness=np.array(values), used=[dict(source='test')])


class EpochTests(unittest.TestCase):
    def test_multi_epoch_only_within_configuration_and_midnight_stays_together(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = [calibration(root, 'a.fits', '2024-02-27T23:59:00'),
                     calibration(root, 'b.fits', '2024-02-28T00:03:00'),
                     calibration(root, 'c.fits', '2024-05-07T01:00:00', '005'),
                     calibration(root, 'd.fits', '2024-01-29T01:00:00', '004', 'G140H', 'F100LP')]
            rows = plan_epochs(files)
            red = [r for r in rows if r['grating'] == 'G235H']
            self.assertEqual([r['epoch'] for r in red], ['2024-02-27', '2024-05-07'])
            self.assertTrue(all(r['method'] == 'detector' for r in red))
            self.assertEqual(len(red[0]['files']), 2)
            self.assertEqual(next(r for r in rows if r['grating'] == 'G140H')['method'], 'cube')

    def test_ambiguous_dates_need_explicit_assignments_and_missing_headers_fail(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = [calibration(root, 'a.fits', '2024-02-27T23:59:00'),
                     calibration(root, 'b.fits', '2024-02-28T00:10:00', '003')]
            with self.assertRaisesRegex(ValueError, 'Ambiguous'):
                plan_epochs(files)
            rows = plan_epochs(files, {'03843/002/001': '2024-02-27', '03843/003/001': '2024-02-27'})
            self.assertTrue(all(r['method'] == 'cube' for r in rows))
            fits.PrimaryHDU().writeto(root / 'invalid.fits')
            with self.assertRaisesRegex(ValueError, 'Invalid epoch headers'):
                plan_epochs([root / 'invalid.fits'])

    def test_fs_preparation_partitions_calibrations_and_never_copies_combined_curve(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = [calibration(root / 'L2b/sci', 'a_cal.fits', '2024-02-27T01:00:00'),
                     calibration(root / 'L2b/sci', 'b_cal.fits', '2024-05-07T01:00:00', '005')]
            for file in files:
                destination = root / 'FS/L2b' / file.name
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(file.read_bytes())
            rows = plan_epochs(files)
            with patch('nirspec_ninja.pipeline.leggos.run_fixed_slit_pipeline') as run:
                prepare_epoch_fs('SGAS1110', root, rows)
            self.assertEqual(run.call_count, 1)
            self.assertEqual(run.call_args.kwargs['fs_root'], root / 'FS')
            for row in rows:
                folder = root / 'FS' / row['epoch']
                self.assertEqual([p.name for p in (folder / 'L2b').glob('*')],
                                 [Path(row['files'][0]).name])
                self.assertFalse((folder / 'diagnostics').exists())
            (root / 'FS/L2b/b_cal.fits').unlink()
            with self.assertRaisesRegex(FileNotFoundError, 'Missing epoch FS CALs'):
                prepare_epoch_fs('SGAS1110', root, rows)


class CubeTests(unittest.TestCase):
    def test_direct_subtraction_preserves_original_wcs_errors_and_invalid_pixels(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, output = root / 'NOBG_s3d.fits', root / 'BGSUB_s3d.fits'
            wave = cube(source)
            original_bytes = source.read_bytes()
            background = estimate(wave, [1., 2., np.nan, 4.])
            bg.subtract_cube_background(source, background, output)
            self.assertEqual(source.read_bytes(), original_bytes)
            np.testing.assert_array_equal(bg.cube_wavelengths(output), wave)
            with datamodels.open(output) as result:
                self.assertEqual(result.data[0, 0, 0], 10.)
                self.assertEqual(result.data[0, 1, 1], 9.)
                self.assertEqual(result.data[1, 0, 0], 8.)
                self.assertEqual(result.data[3, 0, 0], 6.)
                self.assertTrue(np.isnan(result.data[2]).all())
                self.assertTrue((result.dq[2] & 1).all())
                np.testing.assert_allclose(result.err, .2)
            # Rerunning is idempotent; it always subtracts from NOBG.
            bg.subtract_cube_background(source, background, output)
            with datamodels.open(output) as result:
                self.assertEqual(result.data[1, 0, 0], 8.)
            self.assertIsNone(bg.subtract_cube_background(source, background, output, 'withhold'))
            self.assertFalse(output.exists())

    def test_existing_nobg_single_epoch_runs_no_spec3_and_custom_provider_is_supported(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cal = calibration(root, 'a_cal.fits', '2024-02-27T01:00:00')
            rows = plan_epochs([cal])
            source = root / 'TARGET_NOBG_g235h-f170lp_s3d.fits'
            wave = cube(source)
            association = root / 'asn.json'
            association.write_text(json.dumps(dict(products=[dict(name='TARGET_NOBG',
                members=[dict(expname=str(cal), exptype='science')])])))
            provider = Mock(return_value=estimate(wave, [1., 2., 3., 4.]))
            spec3 = Mock(output_dir=str(root))
            with patch.object(workflow, 'clone_spec3_parameters', return_value={}):
                workflow.run_epoch_background(spec3, str(association), dict(epoch_rows=rows,
                    fs_root=root/'FS', background_provider=provider, background_dir=root/'reports', target='TARGET'))
            spec3.run.assert_not_called()
            self.assertTrue(source.with_name(source.name.replace('NOBG', 'BGSUB')).exists())
            self.assertEqual(provider.call_args.args[-1], '2024-02-27')

            # With no saved NOBG, one Spec3 invocation builds it; subtraction
            # still uses the cube directly rather than running Spec3 again.
            source.unlink()
            spec3.run.side_effect = lambda _: cube(source)
            with patch.object(workflow, 'clone_spec3_parameters', return_value={}), \
                    patch('nirspec_ninja.pipeline.execution.check_pipeline_step_statuses'), \
                    patch('nirspec_ninja.pipeline.execution.close_pipeline_result'):
                workflow.run_epoch_background(spec3, str(association), dict(epoch_rows=rows,
                    fs_root=root/'FS', background_provider=provider, background_dir=root/'reports', target='TARGET'))
            spec3.run.assert_called_once()

    def test_multi_epoch_requires_each_curve_and_routes_exposures_to_their_epoch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = [calibration(root, 'a_cal.fits', '2024-02-27T01:00:00'),
                     calibration(root, 'b_cal.fits', '2024-05-07T01:00:00', '005')]
            rows = plan_epochs(files)
            with self.assertRaisesRegex(FileNotFoundError, '2024-02-27'):
                workflow.validate_backgrounds(rows, root / 'FS')
            cube(root / 'TARGET_NOBG_g235h-f170lp_s3d.fits')
            association = root / 'asn.json'
            association.write_text(json.dumps(dict(products=[dict(name='TARGET_NOBG',
                members=[dict(expname=str(p), exptype='science') for p in files])])) )
            spec3 = Mock(output_dir=str(root))
            provider = Mock()
            with patch.object(workflow, 'clone_spec3_parameters', return_value={}), \
                    patch.object(workflow, 'build_subtracted_cube') as build:
                workflow.run_epoch_background(spec3, str(association), dict(epoch_rows=rows,
                    fs_root=root/'FS', background_provider=provider, background_dir=root/'reports', target='TARGET'))
            spec3.run.assert_not_called()
            self.assertEqual(build.call_args.kwargs['epoch_by_file'], file_epochs(rows))
            self.assertIs(build.call_args.kwargs['background_provider'], provider)


if __name__ == '__main__':
    unittest.main()
