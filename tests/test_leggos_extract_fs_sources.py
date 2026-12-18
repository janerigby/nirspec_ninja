"""Source-stage routing, grouping and failure reporting without resampling."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from nirspec_ninja.pipeline import leggos_extract_fs_sources as sources


class SourceStageTests(unittest.TestCase):
    def test_slit_median_csvs_go_to_extracted_bkg(self):
        from nirspec_ninja.pipeline import leggos
        with tempfile.TemporaryDirectory() as tmp:
            s2d = Path(tmp) / 'FS' / 'L3' / 'test_s2d.fits'
            s2d.parent.mkdir(parents=True)
            s2d.touch()
            with patch.object(leggos, 'load_fixed_slit_extractor'), \
                    patch.object(leggos, 'extract_fixed_slit_s2d', return_value=['background.csv']) as extract:
                result = leggos.run_fixed_slit_pipeline('target', tmp, [],
                    runspec2=False, runspec3=False, rungradients=False, runsources=False, _pointing_subset=True)
            extract.assert_called_once_with([str(s2d)], Path(tmp) / 'FS' / 'extracted_bkg', clip_nan=5)
            self.assertEqual(result, ['background.csv'])

    def test_intermediates_are_optional_and_final_spectra_survive(self):
        key = ('visit1', 'S200A1', 'NRS1', 'PRISM', 'CLEAR')
        workspaces = []
        def fake_extract(members, output, **kwargs):
            output = Path(output)
            workspaces.append(output)
            output.mkdir(parents=True, exist_ok=True)
            (output / 'position.fits').touch()
            (output / 'artifacts.json').write_text('{}')
            final = output / 'extractions'
            final.mkdir()
            (final / 'spectrum.csv').write_text('wave,flux\n1,2\n')
            (final / 'spectrum.png').touch()
            (final / 'spectrum_background.json').write_text('{}')
            return {'groups': [{'group': 1, 'selected': True,
                                 'extraction': {'status': 'ok'}}]}
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(sources, 'group_source_calibrations', return_value={key: ['input_cal.fits']}), \
                patch('nirspec_ninja.fixed_slit.source_cal.extract_source_cal', side_effect=fake_extract), \
                contextlib.redirect_stdout(io.StringIO()):
            reports = sources._extract_pointing_sources([], Path(tmp) / 'compact')
            self.assertFalse(workspaces[-1].exists())
            self.assertEqual(len(list((Path(tmp) / 'compact').rglob('*.fits'))), 0)
            self.assertEqual(len(list((Path(tmp) / 'compact').rglob('*.json'))), 1)
            self.assertTrue(Path(reports[0]['spectra'][0]).is_file())
            self.assertEqual(Path(reports[0]['spectra'][0]).parent,
                             Path(tmp).resolve() / 'compact' / 'S200A1_PRISM_CLEAR')
            sources._extract_pointing_sources([], Path(tmp) / 'debug', keep_intermediates=True)
            self.assertFalse(workspaces[-1].exists())
            self.assertEqual(len(list((Path(tmp) / 'debug').rglob('*.fits'))), 1)

    def test_rerun_updates_products_and_removes_stale_spectrum_on_skip(self):
        key = ('visit1', 'S200A1', 'NRS1', 'PRISM', 'CLEAR')
        def extract(members, output, **kwargs):
            final = Path(output) / 'extractions'
            final.mkdir(parents=True)
            (final / 'spectrum.csv').write_text('updated')
            (final / 'spectrum.png').touch()
            return {'groups': [{'extraction': {'status': 'ok'}}]}
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(sources, 'group_source_calibrations', return_value={key: ['input_cal.fits']}), \
                patch('nirspec_ninja.fixed_slit.source_cal.extract_source_cal', side_effect=extract) as run, \
                contextlib.redirect_stdout(io.StringIO()):
            sources._extract_pointing_sources([], tmp)
            spectrum = Path(tmp) / 'S200A1_PRISM_CLEAR' / 'spectrum.csv'
            spectrum.write_text('old')
            unrelated = spectrum.with_name('another_visit.csv')
            unrelated.touch()
            sources._extract_pointing_sources([], tmp)
            self.assertEqual(spectrum.read_text(), 'updated')
            run.side_effect = None
            run.return_value = {'groups': [{'extraction': {'status': 'skipped', 'reason': 'weak source'}}]}
            sources._extract_pointing_sources([], tmp)
            self.assertFalse(spectrum.exists())
            self.assertFalse(spectrum.with_suffix('.png').exists())
            self.assertTrue(unrelated.exists())
            self.assertEqual(sorted(p.name for p in Path(tmp).iterdir()),
                             ['S200A1_PRISM_CLEAR', 'source_extraction_summary.json'])

    def test_skip_reason_distinguishes_detection_from_width_failure(self):
        result = dict(status='no_source_anchor', groups=[dict(
            trace={'significance': 3.5}, extraction={'status': 'skipped'})])
        status, reason = sources.source_group_outcome(result, 10.)
        self.assertEqual(status, 'skipped')
        self.assertIn('maximum 3.50 sigma', reason)
        result['groups'][0]['trace']['significance'] = 20.
        self.assertIn('No positive-brightness', sources.source_group_outcome(result, 10.)[1])
        result = {'groups': [dict(selected=True, extraction=dict(status='skipped',
            reason='PSF aperture requires a usable, non-boundary spatial-width fit',
            source_morphology={'reason': 'Fewer than five PSF-covered columns with spatial support'}))]}
        self.assertIn('spatial support', sources.source_group_outcome(result, 10.)[1])

    def test_grouping_keeps_visits_and_detectors_separate(self):
        def model(visit, detector):
            return SimpleNamespace(
                slits=[SimpleNamespace(name=name) for name in ('S200A1', 'S200B1')],
                meta=SimpleNamespace(observation=SimpleNamespace(visit_id=visit),
                                     instrument=SimpleNamespace(detector=detector,
                                                                grating='PRISM', filter='CLEAR')))
        models = [model('visit1', 'NRS1'), model('visit1', 'NRS1'),
                  model('visit2', 'NRS1'), model('visit1', 'NRS2')]
        with patch('stdatamodels.jwst.datamodels.open',
                   side_effect=[contextlib.nullcontext(m) for m in models]):
            groups = sources.group_source_calibrations(['a_cal.fits', 'b_cal.fits',
                                                        'c_cal.fits', 'd_cal.fits'])
        self.assertEqual(len(groups), 3)
        self.assertEqual(len(groups[('visit1', 'S200A1', 'NRS1', 'PRISM', 'CLEAR')]), 2)
        self.assertTrue(all(key[1] != 'S200B1' for key in groups))

    def test_cli_discovers_all_targets_or_selected_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ('target1', 'target2'):
                folder = root / name / 'FS' / 'L2b'
                folder.mkdir(parents=True)
                (folder / 'input_cal.fits').touch()
            with patch.object(sources, 'extract_leggos_sources') as extract, \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(sources.main(['--root', tmp]), 0)
                self.assertEqual(extract.call_count, 2)
                self.assertEqual(extract.call_args.args[2], 4.)
                extract.reset_mock()
                sources.main(['--root', tmp, '--targets', 'target2', '--threshold', '6'])
                self.assertEqual(extract.call_args.args[1], root.resolve() / 'target2' / 'FS' / 'sources')
                self.assertEqual(extract.call_args.args[2], 6.)
                extract.reset_mock()
                sources.main(['--root', tmp, '--dry-run'])
                extract.assert_not_called()

    def test_failure_is_saved_and_other_groups_continue(self):
        groups = {(visit, 'S200A1', 'NRS1', 'PRISM', 'CLEAR'): ['input_cal.fits']
                  for visit in ('visit1', 'visit2')}
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(sources, 'group_source_calibrations', return_value=groups), \
                patch('nirspec_ninja.fixed_slit.source_cal.extract_source_cal', side_effect=[
                    ValueError('bad input'), {'groups': [{'extraction': {'status': 'ok'}}]}]) as extract, \
                contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, 'see'):
                sources._extract_pointing_sources([], tmp)
            self.assertEqual(extract.call_count, 2)
            summary = Path(tmp) / 'source_extraction_summary.json'
            self.assertEqual([r['status'] for r in json.loads(summary.read_text())], ['failed', 'ok'])

    def test_fixed_slit_workflow_enables_sources_by_default(self):
        from nirspec_ninja.pipeline import leggos
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(sources, 'extract_leggos_sources') as extract:
            cal = Path(tmp) / 'FS' / 'L2b' / 'test_cal.fits'
            cal.parent.mkdir(parents=True)
            cal.touch()
            leggos.run_fixed_slit_pipeline('target', tmp, [], runspec2=False,
                                          runspec3=False, runextract=False, rungradients=False,
                                          _pointing_subset=True)
            extract.assert_called_once_with([str(cal)], Path(tmp) / 'FS' / 'sources', 4.,
                                            keep_intermediates=False, _pointing_subset=True)
            extract.reset_mock()
            leggos.run_fixed_slit_pipeline('target', tmp, [], runspec2=False,
                                          runspec3=False, runextract=False,
                                          rungradients=False, runsources=False, _pointing_subset=True)
            extract.assert_not_called()
