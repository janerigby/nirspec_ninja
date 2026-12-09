"""Coverage masking, competing models, and human-review output checks."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
import numpy as np
import pandas as pd
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum, scan_family, make_source_review, grizli_compat
from nirspec_ninja.fixed_slit.redshift import spectral_response


class ReviewTests(unittest.TestCase):
    def test_spectrum_scale_ignores_masked_spike_but_keeps_valid_line(self):
        from nirspec_ninja.fixed_slit.source_review import spectrum_display_limits
        flux = np.array([1., 2., 1000., 8.])
        error = np.array([.1, .2, 100., .3])
        lo, hi = spectrum_display_limits(flux, error, [True, True, False, True])
        self.assertLess(lo, 0.)
        self.assertGreater(hi, 8.3)
        self.assertLess(hi, 10.)
        self.assertIsNone(spectrum_display_limits(flux, error, [False] * 4))

    def test_source_artifact_exclusion_preserves_data_and_default_masks(self):
        from nirspec_ninja.fixed_slit.fit_masks import FIT_EXCLUSIONS_UM, load_source_fit_masks
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'source_fit_masks.json'
            self.assertEqual(load_source_fit_masks(path), ())
            path.write_text(json.dumps({'exclusions_um': [[4.99, 5.02, 'suspected artifact']]}))
            exclusions = FIT_EXCLUSIONS_UM + load_source_fit_masks(path)
            frame = pd.DataFrame(dict(wave=np.linspace(.6, 5.3, 500),
                                      fnu=np.ones(500), fnu_err=np.ones(500)))
            original = frame.copy(deep=True)
            wave, _, _, edges, usable = prepare_spectrum(frame, exclusions)
            overlap = (edges[:, 1] >= 4.99) & (edges[:, 0] <= 5.02)
            self.assertTrue(overlap.any())
            self.assertFalse(usable[overlap].any())
            self.assertTrue(prepare_spectrum(frame)[-1][overlap].all())
            self.assertFalse(usable[(wave >= 3.15) & (wave <= 3.45)].any())
            pd.testing.assert_frame_equal(frame, original)
            path.write_text(json.dumps({'exclusions_um': [[5.02, 4.99, 'reversed']]}))
            with self.assertRaises(ValueError):
                load_source_fit_masks(path)

    def test_observed_sky_masks_and_visit_screening(self):
        from nirspec_ninja.fixed_slit.fit_masks import fit_wavelength_mask
        from nirspec_ninja.fixed_slit.visit_screening import load_visit_screen, visit_screen_record
        wave = np.array([1., 1.0833, 1.2, 3.0, 3.3, 3.6, 4.6])
        np.testing.assert_array_equal(fit_wavelength_mask(wave), [True, False, True, True, False, True, True])
        # A bin centered just outside the mask but overlapping it is excluded.
        self.assertFalse(fit_wavelength_mask([1.02], [[1.01, 1.04]])[0])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'rejects.txt'
            path.write_text('# comment\n2023-01-01_VID01234567001\n2023-01-02_VID01234567001\n')
            glow_path = Path(tmp) / 'glow.txt'
            glow_path.write_text('filename human_judgement\njw01234568001_03101_00001_nrs1_rate.fits weak_glow\njw01234569001_03101_00001_nrs1_rate.fits clean\n')
            policy = load_visit_screen(path, glow_path)
            record = visit_screen_record('2024-02-03_VID01234567001_s200a1_s2d.fits', policy)
            self.assertTrue(record['rejected'])
            self.assertEqual(len(record['matched_entries']), 2)
            self.assertTrue(visit_screen_record('VID01960012001_s200a2_s2d.fits', policy)['rejected'])
            self.assertFalse(visit_screen_record('VID09999001001_s2d.fits', policy)['rejected'])
            neptune = visit_screen_record('VID12497005001_s200a1_s2d.fits', policy)
            self.assertTrue(neptune['rejected'])
            self.assertEqual(neptune['matched_prefixes'], ['V1249'])
            self.assertTrue(visit_screen_record('VID12490001001_s2d.fits', policy)['rejected'])
            self.assertFalse(visit_screen_record('VID12480001001_s2d.fits', policy)['rejected'])
            self.assertTrue(visit_screen_record('VID01234568001_s2d.fits', policy)['rejected'])
            self.assertFalse(visit_screen_record('VID01234569001_s2d.fits', policy)['rejected'])
            self.assertTrue(visit_screen_record('VID09999001001_s2d.fits', policy, {'glow_score_med': 10.01})['rejected'])
            self.assertFalse(visit_screen_record('VID09999001001_s2d.fits', policy, {'GLOAMED': 10})['rejected'])

    def test_line_guides_and_readable_score_ticks(self):
        from matplotlib.figure import Figure
        from nirspec_ninja.fixed_slit.source_review import galaxy_line_guides, readable_score_ticks
        guides = galaxy_line_guides(.4, .6, 5.3)
        self.assertTrue(all(.6 <= position <= 5.3 for _, position in guides))
        self.assertAlmostEqual(dict(guides)['Hα+[N II]'], .656461 * 1.4)
        self.assertAlmostEqual(dict(guides)['Paα'], 1.87561 * 1.4)
        for bounds in [(1.2, 3.), (.01, 1000.), (0., 100.)]:
            axis = Figure().subplots()
            axis.set_yscale('symlog', linthresh=2.)
            axis.set_ylim(*bounds)
            readable_score_ticks(axis)
            ticks = axis.get_yticks()
            self.assertEqual(len(ticks), 5)
            self.assertTrue(np.all(np.diff(ticks) > 0))
            self.assertEqual(len(set(axis.yaxis.get_major_formatter().format_ticks(ticks))), 5)

    def test_initial_assessment_uses_shared_data_and_flags_provisional(self):
        from nirspec_ninja.fixed_slit.source_review import initial_assessment
        flux, error, used = np.ones(30), np.ones(30), np.ones(30, dtype=bool)
        fits = {'Galaxy': {'best': dict(model=flux*.9, used=used, z=.39, templates=['mixture'])},
                'Star': {'best': dict(model=flux*.5, used=used, z=0., templates=['stellar model'])}}
        extent = dict(status='ok', fit_hits_boundary=False, delta_chi2_point=20., delta_chi2_threshold=9.)
        result = initial_assessment(flux, error, used, fits, extent)
        self.assertEqual(result['best_family'], 'Galaxy')
        self.assertEqual(result['morphology'], 'Extended')
        self.assertFalse(result['feature_origin_checked'])
        extent['delta_chi2_point'] = 0.
        self.assertEqual(initial_assessment(flux, error, used, fits, extent)['morphology'], 'Unresolved')
        extent['fit_hits_boundary'] = True
        self.assertEqual(initial_assessment(flux, error, used, fits, extent)['morphology'], 'Uncertain')
        extent.update(delta_chi2_point=20., width_hits_boundary=True,
                      centroid_hits_boundary=False, intrinsic_fwhm_arcsec=1.,
                      intrinsic_width_grid_arcsec=[0., .5, 1.])
        self.assertEqual(initial_assessment(flux, error, used, fits, extent)['morphology'], 'Extended')
        extent['centroid_hits_boundary'] = True
        self.assertEqual(initial_assessment(flux, error, used, fits, extent)['morphology'], 'Uncertain')

    def test_spatial_display_evaluates_model_between_native_rows(self):
        from scipy.special import ndtr
        from nirspec_ninja.fixed_slit.source_review import spatial_model_display
        rows = np.arange(15)
        sigma = np.array([.6, 1.2])
        center = 7.25
        amplitude = np.array([3., 8.])
        model = (ndtr((rows[:, None] + .5 - center) / sigma)
                 - ndtr((rows[:, None] - .5 - center) / sigma))
        signal = model * amplitude
        ivar = np.ones_like(signal)
        x, y = spatial_model_display(signal, ivar, sigma, center)
        np.testing.assert_allclose(y[::20], signal.mean(axis=1), atol=1.e-14)
        analytic = (ndtr((x[:, None] + .5 - center) / sigma)
                    - ndtr((x[:, None] - .5 - center) / sigma)) * amplitude
        np.testing.assert_allclose(y, analytic.mean(axis=1), atol=1.e-14)
        self.assertGreater(abs(y[150] - np.interp(x[150], rows, signal.mean(axis=1))), .05)

    def test_extragalactic_line_scan_and_coverage_guard(self):
        wave = np.linspace(.7, 3., 100)
        frame = pd.DataFrame(dict(wave=wave, fnu=np.ones(100), fnu_err=np.ones(100)))
        x, _, _, edges, valid = prepare_spectrum(frame)
        response = spectral_response(x, edges, np.full(100, 100.))
        rest = np.geomspace(100., 1.e6, 15000)
        templates = {'continuum': SimpleNamespace(wave=rest, flux=np.ones(len(rest))),
                     'line test': SimpleNamespace(wave=rest, flux=30 * np.exp(-.5 * ((rest - 6563.) / 25.) ** 2))}
        grid, matrix = response
        z = 1.3
        total = templates['continuum'].flux + templates['line test'].flux
        f = matrix @ (np.interp(grid * 1.e4 / (1 + z), rest, total) / (1 + z)) * (x * 1.e4) ** 2 / 2.99792458e18 * 1.e23
        e = np.full(100, f.max() / 50)
        f[~valid] = f.max() * 1.e8  # Excluded sky contamination cannot drive z.
        igm = SimpleNamespace(full_IGM=lambda z, wave: np.ones_like(wave))
        result = scan_family(x, f, e, edges, valid, response, templates, np.linspace(1.1, 1.5, 9), igm)
        self.assertAlmostEqual(result['best']['z'], z)
        partial = {'short': SimpleNamespace(wave=np.linspace(15000., 18000., 100), flux=np.ones(100))}
        result = scan_family(x, f, e, edges, valid, response, partial, [0.], igm)
        self.assertIsNone(result['best'])

    def test_native_holes_keep_edges(self):
        wave = np.linspace(.7, 3., 40)
        frame = pd.DataFrame(dict(wave=wave, fnu=np.ones(40), fnu_err=np.ones(40)))
        frame.loc[10, 'wave'] = np.nan
        frame.loc[20, 'fnu'] = np.nan
        x, f, e, edges, valid = prepare_spectrum(frame)
        self.assertEqual(len(x), 39)
        from nirspec_ninja.fixed_slit.fit_masks import fit_wavelength_mask
        expected = np.isfinite(f) & fit_wavelength_mask(x, edges)
        np.testing.assert_array_equal(valid, expected)
        np.testing.assert_allclose(np.diff(edges, axis=1), np.diff(wave)[0])

    def test_individual_templates_not_mixed_and_outside_coverage_not_used(self):
        wave = np.linspace(.7, 3., 80)
        frame = pd.DataFrame(dict(wave=wave, fnu=np.ones(80), fnu_err=np.ones(80)))
        x, _, _, edges, valid = prepare_spectrum(frame)
        response = spectral_response(x, edges, np.full(80, 100.))
        rest = np.linspace(6000., 24000., 3000)
        templates = {'true': SimpleNamespace(wave=rest, flux=(rest / 1.e4) ** -2),
                     'other': SimpleNamespace(wave=rest, flux=np.ones(len(rest)))}
        grid, matrix = response
        f = matrix @ np.interp(grid * 1.e4, rest, templates['true'].flux, left=0., right=0.) * (x * 1.e4) ** 2 / 2.99792458e18 * 1.e23
        e = np.full(80, f.max() / 100)
        # Unsupported red data must not affect which covered model wins.
        f[x > 2.5] = 1.e30
        result = scan_family(x, f, e, edges, valid, response, templates, [0.], None, True)
        self.assertEqual(result['best']['templates'], ['true'])
        self.assertTrue(np.all(~result['best']['used'][x > 2.4]))
        self.assertLess(result['best']['score'], 1.e-10)

    def test_png_and_diagnostics_without_s2d(self):
        rest = np.geomspace(100., 1.e6, 4000)
        templates = {'continuum': SimpleNamespace(wave=rest, flux=(rest / 1.e4) ** -2)}
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'test_source_extract.csv'
            wave = np.linspace(.7, 3., 40)
            with source.open('w') as handle:
                for key, val in dict(trace_sig2=11, **{'non-flat': 2}, GRATING='PRISM', SLTNAME='S200A1', BUNIT='Jy').items():
                    handle.write(f'##{key}  {val}\n')
                pd.DataFrame(dict(wave=wave, fnu=np.ones(40) * 1.e-6, fnu_err=np.ones(40) * 1.e-7)).to_csv(handle, index=False)
            before = source.read_bytes()
            from unittest.mock import patch
            from matplotlib.figure import Figure
            original_save = Figure.savefig
            def check_legend_layout(figure, *args, **kwargs):
                figure.canvas.draw()
                spectrum = next(axis for axis in figure.axes if axis.get_ylabel() == 'fν (µJy)')
                legend = next(axis.get_legend() for axis in figure.axes
                              if axis.get_legend() is not None
                              and 'Measured' in [text.get_text() for text in axis.get_legend().get_texts()])
                renderer = figure.canvas.get_renderer()
                self.assertIsNone(spectrum.get_legend())
                self.assertFalse(legend.get_window_extent(renderer).overlaps(spectrum.get_window_extent(renderer)))
                return original_save(figure, *args, **kwargs)
            with patch.object(Figure, 'savefig', new=check_legend_layout):
                result = make_source_review(source, Path(tmp) / 'review',
                                            {k: templates for k in ('Galaxy', 'Star', 'Cool dwarf')},
                                            zmax=.1, dlog1pz=.05, aligned_2d=True)
            self.assertEqual(result['status'], 'ok')
            png = Path(result['png'])
            self.assertEqual(png.read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
            report = json.loads(png.with_suffix('.json').read_text())
            self.assertIsNone(report['morphology'])
            self.assertEqual(source.read_bytes(), before)
            self.assertNotIn('classification', report)
            self.assertEqual(len(report['fits']), 3)
            self.assertNotIn('Quasar', report['fits'])
            self.assertEqual(report['settings']['resolution_cases'], ['point'])
            source.with_name(source.stem + '_morphology.json').write_text(json.dumps(dict(
                status='ok', intrinsic_width_grid_arcsec=[0., .1, .2], chi2_profile=[10., 0., 10.],
                intrinsic_fwhm_arcsec=.1, delta_chi2_point=10., fit_hits_boundary=False,
                interval_hits_width_limit=False)))
            result = make_source_review(source, Path(tmp) / 'fallback',
                                        {k: templates for k in ('Galaxy', 'Star', 'Cool dwarf')},
                                        s2d=Path(tmp) / 'missing.fits', zmax=.1, dlog1pz=.05)
            report = json.loads(Path(result['png']).with_suffix('.json').read_text())
            self.assertEqual(report['morphology_source'], 'saved extraction sidecar')
            self.assertIsNone(report['s2d_sha256'])
            self.assertFalse(result['spatial_available'])

    def test_compat_restored_on_error(self):
        utils = SimpleNamespace(np=np)
        with self.assertRaises(RuntimeError):
            with grizli_compat(utils):
                np.testing.assert_array_equal(utils.np.cast[float]([1]), [1.])
                self.assertEqual(utils.np.trapz([1., 1.]), 1.)
                raise RuntimeError()
        self.assertIs(utils.np, np)


if __name__ == '__main__':
    unittest.main()

class LegendDetailsTests(unittest.TestCase):
    def test_galaxy_legend_uses_flux_contribution_and_component_av(self):
        from nirspec_ninja.fixed_slit.source_review import galaxy_legend_details
        with tempfile.TemporaryDirectory() as tmp:
            a,b=Path(tmp)/'a.dat',Path(tmp)/'b.dat'
            a.write_text('# Av = 0.1\n4000 1\n8000 1\n16000 1\n')
            b.write_text('# Av = 2.5\n4000 100\n8000 100\n16000 100\n')
            best=dict(z=0.,used=np.ones(4,bool),templates=[str(a),str(b)],coefficients=[10.,1.])
            self.assertIn('2.5',galaxy_legend_details(best,np.array([.5,.8,1.,1.5])))
