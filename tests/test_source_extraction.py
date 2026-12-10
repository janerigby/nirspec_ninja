"""Synthetic source recovery, selection, masking and workflow compatibility."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from astropy.io import fits

from nirspec_ninja.fixed_slit.source_extraction import (
    extract_source_s2d, smooth_source_background, _display_limits, _gentle_image_norm,
)
from nirspec_ninja.pipeline.notebook_workers import run_extract
from nirspec_ninja.fixed_slit.psf import psf_fwhm_arcsec, convolved_fwhm_arcsec


class ExtractionDisplayTests(unittest.TestCase):
    def test_rare_flux_and_error_outliers_do_not_set_limits(self):
        flux = np.linspace(1., 2., 1000)
        error = np.full(1000, .1)
        flux[0], flux[-1], error[500] = -1.e9, 1.e9, 1.e9
        original = flux.copy()
        lower, upper = _display_limits(flux, error)
        self.assertLess(lower, 0.)
        self.assertGreater(upper, 2.1)
        self.assertLess(upper, 3.)
        self.assertGreater(lower, -1.)
        np.testing.assert_array_equal(flux, original)

    def test_background_limits_include_both_curves(self):
        curves = np.array([np.linspace(2., 3., 1000), np.linspace(4., 5., 1000)])
        curves[0, 0] = 1.e9
        lower, upper = _display_limits(curves)
        self.assertLess(lower, 0.)
        self.assertGreater(upper, 5.)
        self.assertLess(upper, 6.)

    def test_gentle_stretch_survives_isolated_extreme_pixels(self):
        values = np.linspace(-1., 3., 10000)
        baseline = _gentle_image_norm(values)
        values[0], values[-1] = -1.e12, 1.e12
        norm = _gentle_image_norm(values)
        self.assertAlmostEqual(norm.vmax, baseline.vmax, places=2)
        self.assertAlmostEqual(norm.vmin, -norm.vmax / 10)
        self.assertAlmostEqual(norm.linear_width, norm.vmax / 3)

    def test_empty_constant_and_nonfinite_displays(self):
        self.assertIsNone(_display_limits([np.nan, np.inf]))
        for values in ([], [np.nan, np.inf], [0., 0.], [-2., -2.]):
            norm = _gentle_image_norm(values)
            self.assertTrue(np.isfinite([norm.vmin, norm.vmax]).all())
            self.assertLess(norm.vmin, norm.vmax)
        self.assertLess(*_display_limits([0., 0.]))


class SourceExtractionTests(unittest.TestCase):
    def test_primary_fixed_slit_marks_probably_targeted(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            for primary, expected in [('S200A1', True), ('S200A2', False), ('NONE', False)]:
                with fits.open(path, mode='update') as hdus:
                    hdus[0].header['FXD_SLIT'] = primary
                report = extract_source_s2d(path, Path(tmp) / primary, trace=self.trace(),
                                           flatness=dict(fractional_departure=.02))
                self.assertEqual(report['probably_targeted'], expected)
                saved = json.loads(Path(report['morphology_output']).read_text())
                self.assertEqual(saved['targeting']['probably_targeted'], expected)
                self.assertEqual(saved['targeting']['primary_fixed_slit'], primary)

    def test_psf_aperture_widens_and_keeps_flux_variance_and_masks_consistent(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.make_s2d(tmp)
            spatial = dict(status='ok', fit_hits_boundary=False, center_row=20.,
                           intrinsic_fwhm_arcsec=.1)
            with patch('nirspec_ninja.fixed_slit.source_morphology.measure_source_extent', return_value=spatial):
                report = extract_source_s2d(path, Path(tmp) / 'curved', trace=self.trace(),
                                           flatness=dict(fractional_departure=.02), aperture_mode='psf')
            self.assertEqual(report['status'], 'ok', report)
            self.assertEqual(report['plot_status'], 'ok', report)
            geometry = json.loads(Path(report['aperture_output']).read_text())
            lo, hi = np.array(geometry['lower_rows']), np.array(geometry['upper_rows'])
            self.assertGreater(hi[-1] - lo[-1], hi[0] - lo[0])
            rows = np.arange(40)[:, None]
            weights = np.maximum(0., np.minimum(rows + .5, hi) - np.maximum(rows - .5, lo))
            frame = pd.read_csv(report['output'], comment='#')
            expected = np.sum(weights * data, axis=0) - weights.sum(axis=0) * frame.background.to_numpy()
            np.testing.assert_allclose(frame.fnu, expected * 1.e-6)
            variance = np.sum(weights**2, axis=0) + weights.sum(axis=0)**2 / len(geometry['background_rows'])
            np.testing.assert_allclose(frame.fnu_err, np.sqrt(variance) * 1.e-6)
            self.assertEqual(list(frame.columns), ['wave', 'fnu', 'fnu_err', 'background',
                'source_pixels', 'background_pixels', 'fnu_extrapolated', 'fnu_extrapolated_err', 'aperture_model_fraction'])
            with fits.open(path, mode='update') as hdus:
                hdus['DQ'].data[20, 4] = 1
            with patch('nirspec_ninja.fixed_slit.source_morphology.measure_source_extent', return_value=spatial):
                bad = extract_source_s2d(path, Path(tmp) / 'bad', trace=self.trace(),
                                        flatness=dict(fractional_departure=.02), aperture_mode='psf')
            self.assertTrue(np.isnan(pd.read_csv(bad['output'], comment='#').fnu[4]))

    def test_background_cap_excludes_contaminant_in_both_aperture_modes(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            with fits.open(path, mode='update') as hdus:
                hdus['SCI'].data[30:35] += 1000.
            spatial=dict(status='ok',fit_hits_boundary=False,center_row=20.,intrinsic_fwhm_arcsec=.1)
            for mode in ('fixed','psf'):
                with patch('nirspec_ninja.fixed_slit.source_morphology.measure_source_extent',return_value=spatial):
                    report=extract_source_s2d(path,Path(tmp)/mode,trace=self.trace(),
                        flatness=dict(fractional_departure=.02),aperture_mode=mode,background_max_row=12)
                self.assertEqual(report['status'],'ok',report)
                saved=json.loads(Path(report['background_output']).read_text())
                self.assertEqual(saved['background_max_row'],12)
                self.assertEqual(max(saved['background_rows']),12)
                frame=pd.read_csv(report['output'],comment='#')
                np.testing.assert_allclose(frame.background,3.,atol=.01)

    def test_partial_aperture_keeps_measured_pixels_and_explicit_sky(self):
        import json
        with tempfile.TemporaryDirectory() as tmp:
            path,_=self.make_s2d(tmp)
            with fits.open(path,mode='update') as hdus:hdus['DQ'].data[20,4]=1
            common=dict(trace=self.trace(),flatness=dict(fractional_departure=.02),background_row_indices=[8,9,10,11])
            full=extract_source_s2d(path,Path(tmp)/'full',**common)
            partial=extract_source_s2d(path,Path(tmp)/'partial',allow_partial_aperture=True,**common)
            self.assertEqual(partial['status'],'ok',partial)
            a=pd.read_csv(full['output'],comment='#');b=pd.read_csv(partial['output'],comment='#')
            self.assertTrue(np.isnan(a.fnu[4]));self.assertTrue(np.isfinite(b.fnu[4]))
            self.assertLess(b.source_pixels[4],b.source_pixels[3])
            np.testing.assert_allclose(b.fnu.drop(index=4),a.fnu.drop(index=4))
            self.assertEqual(json.loads(Path(partial['background_output']).read_text())['background_rows'],[8,9,10,11])

    def test_psf_extent_point_extended_and_missing_coverage(self):
        from scipy.special import ndtr
        from nirspec_ninja.fixed_slit.source_morphology import measure_source_extent
        wave = np.linspace(.7, 5., 60)
        rows = np.arange(35)[:, None]
        center = 17.3
        error = np.full((35, 60), .03)
        good = np.ones_like(error, dtype=bool)
        background = np.full(60, 2.)
        for intrinsic, expected in [(0., 'point_source_compatible'), (.25, 'extended_candidate')]:
            sigma = convolved_fwhm_arcsec(wave, intrinsic) / (.1 * np.sqrt(8 * np.log(2)))
            model = ndtr((rows + .5 - center) / sigma) - ndtr((rows - .5 - center) / sigma)
            data = background + model * np.linspace(4., 10., 60)
            # A bad pixel must not influence the inference.
            data[16, 20] = 1.e6
            good[16, 20] = False
            result = measure_source_extent(data, error, wave, good, background, 17.)
            self.assertEqual(result['classification'], expected)
            self.assertAlmostEqual(result['intrinsic_fwhm_arcsec'], intrinsic, places=2)
            self.assertAlmostEqual(result['center_row'], center, places=2)
        result = measure_source_extent(data, error, wave * 100, good, background, 17.)
        self.assertEqual(result['classification'], 'inconclusive')
        self.assertEqual(result['status'], 'unavailable')
        result = measure_source_extent(data, error, wave, good, background, 17., 'G140M')
        self.assertEqual(result['status'], 'unavailable')

    def test_supplied_psf_interpolation_and_gaussian_convolution(self):
        np.testing.assert_allclose(psf_fwhm_arcsec(.65), .1595309438505431)
        self.assertTrue(np.isnan(psf_fwhm_arcsec(.5)))
        np.testing.assert_allclose(convolved_fwhm_arcsec([1., 3., 5.], 0.),
                                   psf_fwhm_arcsec([1., 3., 5.]))
        psf = psf_fwhm_arcsec(3.3)
        np.testing.assert_allclose(convolved_fwhm_arcsec(3.3, .4), np.sqrt(.4**2 + psf**2))
        with self.assertRaises(ValueError):
            psf_fwhm_arcsec(1., 'G140M')

    def test_prism_feature_preserves_samples_and_keeps_red_end_smooth(self):
        wave = np.linspace(.6, 5.3, 600)
        continuum = .2 + .03 * wave**2
        feature = .2 * np.exp(-.5 * ((wave - 3.3) / .025)**2)
        raw = continuum + feature + .015 * (-1.)**np.arange(len(wave))
        raw[np.argmin(abs(wave - 3.25))] = np.nan
        fitted = smooth_source_background(wave, raw, 'PRISM')
        core = (wave >= 3.15) & (wave <= 3.45)
        np.testing.assert_equal(fitted[core], raw[core])
        self.assertLess(np.std(np.diff(fitted[wave > 4.3])), .005)
        grating = smooth_source_background(wave, raw, 'G395M')
        self.assertLess(np.nanmax(grating[core] - continuum[core]), .1)

    def make_s2d(self, directory, area=True):
        rows = np.arange(40)[:, None]
        source = 20 * np.exp(-.5 * ((rows - 20) / 1.2)**2)
        data = np.broadcast_to(3 + source, (40, 30)).copy()
        primary = fits.PrimaryHDU()
        primary.header['EXPMID'] = 60000.
        primary.header['GRATING'] = 'PRISM'
        sci = fits.ImageHDU(data, name='SCI')
        sci.header['SLTNAME'] = 'S200A1'
        sci.header['BUNIT'] = 'MJy/sr'
        if area:
            sci.header['PIXAR_SR'] = 1.e-12
        path = Path(directory) / 'example_s200a1_s2d.fits'
        fits.HDUList([primary, sci,
                      fits.ImageHDU(np.ones_like(data), name='ERR'),
                      fits.ImageHDU(np.zeros_like(data, dtype=np.uint32), name='DQ'),
                      fits.ImageHDU(np.broadcast_to(np.linspace(1, 3, 30), data.shape), name='WAVELENGTH')]).writeto(path)
        return path, data

    def trace(self, significance=11.):
        return dict(status='ok', significance=significance, center=20., fwhm=2.354820045 * 1.2)

    def test_recovery_error_metadata_and_input_preservation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.make_s2d(tmp)
            before = path.read_bytes()
            report = extract_source_s2d(path, Path(tmp) / 'sources', trace=self.trace())
            self.assertEqual(report['status'], 'ok')
            self.assertTrue(Path(report['morphology_output']).exists())
            self.assertEqual(report['source_morphology']['status'], 'ok')
            self.assertEqual(report['plot_status'], 'ok', report)
            png = Path(report['plot'])
            self.assertEqual(png, Path(report['output']).with_suffix('.png'))
            self.assertEqual(png.read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
            from matplotlib.image import imread
            image = imread(png)
            self.assertGreater(image.shape[0], 500)
            self.assertGreater(image.shape[1], 500)
            text = Path(report['output']).read_text()
            self.assertIn('##trace_sig2  11.0\n', text)
            self.assertIn('##BUNIT  Jy\n', text)
            self.assertIn('##SLTNAME  S200A1\n', text)
            self.assertIn('##non-flat  ', text)
            self.assertIn('##background_unsmoothed_lo_um  3.15\n', text)
            self.assertIn('##background_unsmoothed_hi_um  3.45\n', text)
            self.assertIn('spatial_flatness', report)
            frame = pd.read_csv(report['output'], comment='#')
            self.assertEqual(list(frame.columns[:2]), ['wave', 'fnu'])
            from scipy.special import ndtri
            lo, hi = 20 - 1.2 * ndtri(.92), 20 + 1.2 * ndtri(.92)
            rows = np.arange(40)
            weights = np.maximum(0., np.minimum(rows + .5, hi) - np.maximum(rows - .5, lo))
            bg_rows = (np.abs(rows - 20) - .5 >= 3 * 1.2) & (rows > 5) & (rows < 34)
            background = data[bg_rows, 0].mean()
            expected = np.sum(weights * (data[:, 0] - background)) * 1.e-6
            expected_error = np.sqrt(np.sum(weights**2) + weights.sum()**2 / bg_rows.sum()) * 1.e-6
            np.testing.assert_allclose(frame.fnu, expected)
            np.testing.assert_allclose(frame.fnu_err, expected_error)
            # Source wings formerly included as background bias the flux low.
            old_bg = data[(weights == 0) & (rows > 5) & (rows < 34), 0].mean()
            self.assertLess(background, old_bg)
            self.assertTrue(np.all(frame.fnu_extrapolated > frame.fnu))
            np.testing.assert_allclose(frame.fnu_extrapolated * frame.aperture_model_fraction,
                                       frame.fnu)
            np.testing.assert_allclose(frame.fnu_extrapolated_err * frame.aperture_model_fraction,
                                       frame.fnu_err)
            self.assertIn('##enclosed_flux  0.84\n', text)
            self.assertEqual(path.read_bytes(), before)

    def test_strict_selection_and_unavailable_trace_write_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            outdir = Path(tmp) / 'sources'
            for trace in (self.trace(10.), self.trace(9.), self.trace(np.nan),
                          dict(status='failed', reason='no fit')):
                self.assertEqual(extract_source_s2d(path, outdir, trace=trace)['status'], 'skipped')
            self.assertFalse(outdir.exists())
            self.assertEqual(extract_source_s2d(path, outdir, threshold=9., trace=self.trace(10.))['status'], 'ok')

    def test_plot_failure_keeps_successful_csv_and_reports_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            with patch('nirspec_ninja.fixed_slit.source_extraction._save_extraction_plot',
                       side_effect=RuntimeError('plot failed')):
                report = extract_source_s2d(path, Path(tmp) / 'sources', trace=self.trace())
            self.assertEqual(report['status'], 'ok')
            self.assertTrue(Path(report['output']).is_file())
            self.assertEqual(report['plot_status'], 'failed')
            self.assertIn('plot failed', report['plot_reason'])

    def test_nonflat_metadata_reuses_background_measurement(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            flatness = dict(status='ok', fractional_departure=.123456789)
            report = extract_source_s2d(path, Path(tmp) / 'sources',
                                        trace=self.trace(), flatness=flatness)
            self.assertIn('##non-flat  12.345\n', Path(report['output']).read_text())
            self.assertEqual(report['spatial_flatness'], flatness)
            self.assertEqual(report['plot_status'], 'ok', report)

    def test_background_is_smoothed_before_subtraction(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            noise = .2 * (-1.)**np.arange(30)
            with fits.open(path, mode='update') as hdus:
                hdus['SCI'].data += noise[None, :]
            report = extract_source_s2d(path, Path(tmp) / 'sources', trace=self.trace())
            frame = pd.read_csv(report['output'], comment='#')
            text = Path(report['output']).read_text()
            self.assertIn('##background_smoothing  robust cubic spline\n', text)
            self.assertIn('##background_smoothing_um  0.5\n', text)
            self.assertLess(np.std(np.diff(frame.background)), .1)
            # SCI has the alternating signal, but the subtracted background
            # must be the smooth curve written to CSV, not the noisy estimate.
            from scipy.special import ndtri
            rows = np.arange(40)
            lo, hi = 20 - 1.2 * ndtri(.92), 20 + 1.2 * ndtri(.92)
            weights = np.maximum(0., np.minimum(rows + .5, hi) - np.maximum(rows - .5, lo))
            sci = fits.getdata(path, 'SCI')
            expected = (weights @ sci - weights.sum() * frame.background.to_numpy()) * 1.e-6
            np.testing.assert_allclose(frame.fnu, expected)

    def test_bad_source_pixel_leaves_nan_and_missing_area_keeps_native_units(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp, area=False)
            with fits.open(path, mode='update') as hdus:
                hdus['DQ'].data[20, 4] = 1
            report = extract_source_s2d(path, Path(tmp) / 'sources', trace=self.trace())
            frame = pd.read_csv(report['output'], comment='#')
            self.assertTrue(np.isnan(frame.fnu[4]))
            self.assertTrue(np.isnan(frame.fnu_err[4]))
            self.assertTrue(np.isfinite(frame.fnu[5]))
            self.assertIn('##flux_kind  native_pixel_sum', Path(report['output']).read_text())

    def test_real_detector_and_insufficient_background(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, _ = self.make_s2d(tmp)
            report = extract_source_s2d(path, Path(tmp) / 'sources')
            self.assertEqual(report['status'], 'ok', report)
            self.assertGreater(report['trace']['significance'], 10.)
            wide = self.trace()
            wide['fwhm'] = 100.
            report = extract_source_s2d(path, Path(tmp) / 'wide', trace=wide)
            self.assertEqual(report['status'], 'skipped')
            self.assertTrue(report['aperture_clipped'])
            self.assertFalse((Path(tmp) / 'wide').exists())

    def test_warned_fallback_uses_one_background_row_with_propagated_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.make_s2d(tmp)
            result = extract_source_s2d(path, Path(tmp) / 'fallback', trace=self.trace(),
                background_row_indices=[0, 10], allow_partial_aperture=True,
                allow_suboptimal_background=True, quality_warnings=['Width unavailable'])
            self.assertEqual(result['status'], 'ok', result)
            frame = pd.read_csv(result['output'], comment='#')
            self.assertTrue((frame.background_pixels == 1).all())
            np.testing.assert_allclose(frame.background, 3.)
            from scipy.special import ndtri
            rows = np.arange(40)
            half = 1.2 * ndtri(.92)
            weights = np.maximum(0., np.minimum(rows + .5, 20 + half)
                                 - np.maximum(rows - .5, 20 - half))
            expected_variance = np.sum(weights**2) + weights.sum()**2
            np.testing.assert_allclose(frame.fnu_err, np.sqrt(expected_variance) * 1.e-6)
            self.assertTrue(np.isfinite(frame.fnu).all())
            self.assertTrue(frame.fnu_extrapolated.isna().all())
            self.assertTrue(any('one spatial row' in w for w in result['warnings']))
            self.assertIn('##extraction_warning', Path(result['output']).read_text())
            self.assertEqual(result['plot_status'], 'ok')

    def test_warned_fallback_with_no_sky_is_explicitly_unsubtracted(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, data = self.make_s2d(tmp)
            trace = self.trace()
            trace['fwhm'] = 100.
            result = extract_source_s2d(path, Path(tmp) / 'fallback', trace=trace,
                allow_partial_aperture=True, allow_suboptimal_background=True)
            self.assertEqual(result['status'], 'ok', result)
            frame = pd.read_csv(result['output'], comment='#')
            self.assertTrue((frame.background_pixels == 0).all())
            np.testing.assert_allclose(frame.background, 0.)
            self.assertTrue(np.isfinite(frame.fnu).all())
            self.assertTrue(np.isfinite(frame.fnu_err).all())
            self.assertTrue(any('NOT subtracted' in w for w in result['warnings']))
            self.assertIn('##background_subtracted  0', Path(result['output']).read_text())
            self.assertTrue(frame.fnu_extrapolated.isna().all())

    def test_optional_failure_preserves_background_report_and_default_skips_pass(self):
        backgrounds = [dict(status='ok')]
        with patch('nirspec_ninja.fixed_slit.extraction.wrap_median_combine_level3_nirspecFS', return_value=backgrounds), patch(
                'nirspec_ninja.fixed_slit.source_extraction.wrap_extract_sources', side_effect=RuntimeError('source failure')) as sources:
            report = run_extract('input', 'output')
            self.assertNotIn('sources', report)
            sources.assert_not_called()
            report = run_extract('input', 'output', extract_sources=True, source_output_dir='sources')
            self.assertEqual(report['status'], 'ok')
            self.assertEqual(report['files'], backgrounds)
            self.assertEqual(report['sources'][0]['status'], 'failed')


if __name__ == '__main__':
    unittest.main()
