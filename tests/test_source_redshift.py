"""Offline screening and forward-model redshift recovery checks."""
import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch
from types import SimpleNamespace
import numpy as np
import pandas as pd
from nirspec_ninja.fixed_slit.redshift import screen_spectrum, spectral_response, scan_redshift, fit_source_redshift


class RedshiftTests(unittest.TestCase):
    def test_empty_optional_header_values(self):
        from nirspec_ninja.fixed_slit.redshift import read_metadata
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'blank.csv'
            path.write_text('##TARGNAME  \n##trace_sig2  20\n## \nwave,fnu\n')
            self.assertEqual(read_metadata(path), {'TARGNAME': '', 'trace_sig2': '20'})

    def test_screening_uses_measured_significance_and_nonflat(self):
        metadata = {'trace_sig2': '11', 'source_threshold': '5', 'non-flat': '6'}
        self.assertIsNone(screen_spectrum(metadata, max_nonflat=6.))
        metadata['non-flat'] = '6.01'
        self.assertIsNotNone(screen_spectrum(metadata, max_nonflat=6.))
        metadata['non-flat'] = '2'
        metadata['trace_sig2'] = '10'
        self.assertIsNotNone(screen_spectrum(metadata, max_nonflat=6.))
        metadata['trace_sig2'] = 'nan'
        self.assertIsNotNone(screen_spectrum(metadata, max_nonflat=6.))
        self.assertIsNotNone(screen_spectrum({}))

    def test_nonflat_cut_disabled_by_default(self):
        self.assertIsNone(screen_spectrum({'trace_sig2': '20', 'non-flat': '99'}))
        self.assertIsNone(screen_spectrum({'trace_sig2': '20'}))
        self.assertIsNone(screen_spectrum({'trace_sig2': '20', 'non-flat': 'nan'}))
        self.assertIsNotNone(screen_spectrum({'trace_sig2': '20'}, max_nonflat=6.))

    def test_forward_response_preserves_flat_flambda(self):
        wave = np.linspace(1., 2., 80)
        edges = np.r_[wave[0] - .5 * np.diff(wave)[0], (wave[1:] + wave[:-1]) / 2,
                      wave[-1] + .5 * np.diff(wave)[-1]]
        grid, response = spectral_response(wave, edges, np.full(len(wave), 100.))
        # Variable sigma conserves integrated line flux; flat continua are
        # preserved to numerical accuracy away from grid boundaries.
        np.testing.assert_allclose(response @ np.ones(len(grid)), 1., rtol=.001)

    def test_recover_redshifted_break_and_line(self):
        wave = np.linspace(.8, 2., 90)
        edges = np.r_[wave[0] - .5 * np.diff(wave)[0], (wave[1:] + wave[:-1]) / 2,
                      wave[-1] + .5 * np.diff(wave)[-1]]
        rest = np.geomspace(100., 1.e6, 20000)
        continuum = 1.e-19 * (1 + 2 / (1 + np.exp(-np.clip((rest - 4000) / 60, -500, 500))))
        line = 2.e-18 * np.exp(-.5 * ((rest - 5007) / 10)**2)
        templates = {'continuum': SimpleNamespace(wave=rest, flux=continuum),
                     'line test': SimpleNamespace(wave=rest, flux=line)}
        igm = SimpleNamespace(full_IGM=lambda z, x: np.ones_like(x))
        r = np.full(len(wave), 100.)
        grid, response = spectral_response(wave, edges, r)
        ztrue = 1.5
        observed = response @ (np.interp(grid * 1.e4 / (1 + ztrue), rest, continuum + line) / (1 + ztrue))
        flux = observed * (wave * 1.e4)**2 / 2.99792458e18 * 1.e23
        error = np.full(len(wave), flux.max() / 30)
        zgrid = np.linspace(1.3, 1.7, 21)
        _, best = scan_redshift(wave, flux, error, edges, r, templates, zgrid, igm)
        self.assertAlmostEqual(best['z'], ztrue)

    def test_products_and_skip_before_template_loading(self):
        wave = np.linspace(.8, 2., 70)
        rest = np.geomspace(100., 1.e6, 10000)
        template = SimpleNamespace(wave=rest, flux=np.ones_like(rest) * 1.e-19)
        igm_module = SimpleNamespace(Inoue14=lambda: SimpleNamespace(full_IGM=lambda z, x: np.ones_like(x)))
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'synthetic_source_extract.csv'
            source.write_text('##GRATING  PRISM\n##SLTNAME  S200A1\n##BUNIT  Jy\n'
                              '##non-flat  2\n##trace_sig2  15\n')
            with source.open('a') as handle:
                pd.DataFrame(dict(wave=wave, fnu=np.ones_like(wave) * 1.e-6,
                                  fnu_err=np.ones_like(wave) * 1.e-7)).to_csv(handle, index=False)
            with patch.dict('sys.modules', {'eazy': SimpleNamespace(), 'eazy.igm': igm_module}):
                report = fit_source_redshift(source, Path(tmp) / 'fit', zmin=0., zmax=.1,
                                             dlog1pz=.02, resolution_cases=('point',),
                                             templates={'continuum': template}, template_provenance={'test': True})
            self.assertEqual(report['status'], 'ok')
            self.assertEqual(Path(report['png']).read_bytes()[:8], b'\x89PNG\r\n\x1a\n')
            result = pd.read_csv(report['likelihood_csv'], comment='#')
            self.assertAlmostEqual(np.trapezoid(result.normalized_profile_likelihood, result.z), 1.)
            self.assertIn('chi2_point', result)
            source.write_text('##non-flat  7\n##trace_sig2  20\n')
            with patch('nirspec_ninja.fixed_slit.redshift.load_grizli_templates') as loader:
                self.assertEqual(fit_source_redshift(source, tmp)['status'], 'skipped')
                loader.assert_not_called()


if __name__ == '__main__':
    unittest.main()
