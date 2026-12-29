"""Finder/FS identity and independent processing of large sky moves."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.io import fits

from nirspec_ninja import pointings
from nirspec_ninja.finder import nirspec_finder as finder


def exposures(root):
    rates, cals = [], []
    for block, offset in [('03101', 0.), ('05101', 4.)]:
        for number in (1, 2):
            for detector in ('nrs1', 'nrs2'):
                stem = f'jw04125022001_{block}_{number:05d}_{detector}'
                h = fits.Header(dict(INSTRUME='NIRSPEC', EXP_TYPE='NRS_IFU',
                    PROGRAM='04125', OBSERVTN='022', VISIT='001', TARGNAME='Target',
                    GRATING='PRISM', FILTER='CLEAR', DETECTOR=detector.upper(),
                    RA_V1=150. + (offset + number * .1) / 3600,
                    DEC_V1=20., PA_V3=30.))
                h['DATE-OBS'] = '2024-02-27'
                rate = root / 'rates' / f'{stem}_rate.fits'
                cal = root / 'FS' / 'L2b' / f'{stem}_cal.fits'
                rate.parent.mkdir(parents=True, exist_ok=True)
                cal.parent.mkdir(parents=True, exist_ok=True)
                fits.PrimaryHDU(header=h).writeto(rate)
                h['EXP_TYPE'] = 'NRS_FIXEDSLIT'
                fits.PrimaryHDU(header=h).writeto(cal)
                rates.append(rate)
                cals.append(cal)
    return rates, cals


class PointingTests(unittest.TestCase):
    def test_record_times_cover_both_cal_detectors_instead_of_rate_attitude(self):
        with tempfile.TemporaryDirectory() as tmp:
            rates, cals = exposures(Path(tmp))
            for path in rates + cals:
                with fits.open(path, mode='update') as hdus:
                    h = hdus[0].header
                    h['EXPSTART'] = 60338.6
                    h['EXPEND'] = 60338.7
                    if path in cals and '_nrs2_' in path.name:
                        h['EXPSTART'] -= 2.24 / 86400
                        h['EXPEND'] += 1. / 86400
            for record in pointings.plan_pointings(cals, attitude_files=rates):
                self.assertAlmostEqual(record['start_mjd'], 60338.6 - 2.24 / 86400)
                self.assertAlmostEqual(record['end_mjd'], 60338.7 + 1. / 86400)

    def test_time_gap_over_two_days_splits_but_midnight_and_two_days_do_not(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rates, cals = exposures(root)
            for date, count in [('2024-02-28', 1), ('2024-02-29', 1), ('2024-03-01', 2)]:
                for path in rates + cals:
                    with fits.open(path, mode='update') as hdus:
                        hdus[0].header['RA_V1'] = 150.
                        if '05101' in path.name:
                            hdus[0].header['DATE-OBS'] = date
                for mode in ('auto', 'visit'):
                    records = pointings.plan_pointings(cals, mode, attitude_files=rates)
                    self.assertEqual(len(records), count)
                    with patch('sys.argv', ['finder', str(root / 'rates'), '--pointing-grouping', mode]), \
                            patch.object(finder, 'render_chart') as render:
                        finder.main()
                    self.assertEqual({c.args[0].pointing_id for c in render.call_args_list},
                                     {r['id'] for r in records})
            # Compare actual end-to-start gaps, including sub-day timing.
            from astropy.time import Time
            first = Time('2024-02-27T23:59:00').mjd
            for extra_seconds, expected in [(29., 1), (31., 2)]:
                for path in rates + cals:
                    with fits.open(path, mode='update') as hdus:
                        h = hdus[0].header
                        start = first + (2. + extra_seconds / 86400 if '05101' in path.name else 0.)
                        h['DATE-OBS'] = Time(start, format='mjd').isot[:10]
                        h['EXPSTART'] = start
                        h['EXPEND'] = start + 30 / 86400
                self.assertEqual(len(pointings.plan_pointings(cals, attitude_files=rates)), expected)

    def test_finder_filename_title_metadata_and_cal_plan_share_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rates, cals = exposures(root)
            records = pointings.plan_pointings(cals, attitude_files=rates)
            self.assertEqual([len(r['files']) for r in records], [4, 4])
            self.assertTrue(all(r['date'] == '2024-02-27' for r in records))
            with patch('sys.argv', ['finder', str(root / 'rates')]), \
                    patch.object(finder, 'render_chart') as render:
                finder.main()
            for call, record in zip(render.call_args_list, records):
                args = call.args[0]
                self.assertEqual(args.pointing_id, record['id'])
                self.assertEqual(args.fs_directory, record['fs_directory'])
                self.assertTrue(args.output.name.startswith(record['id'] + '_'))
            roots = pointings.prepare_pointing_roots(root / 'FS', records)
            for directory, record in zip(roots, records):
                self.assertEqual(directory.relative_to(root).as_posix(), record['fs_directory'])
                self.assertEqual(len(list((directory / 'L2b').glob('*_cal.fits'))), 4)
            # A missing FS exposure must not renumber later pointings.
            subset = pointings.plan_pointings(cals[4:], attitude_files=rates)
            self.assertEqual(subset[0]['id'], records[1]['id'])
            with self.assertRaisesRegex(ValueError, 'membership/settings changed'):
                pointings.prepare_pointing_roots(root / 'FS', records[:1])

    def test_roll_splits_and_detector_pairs_remain_together(self):
        with tempfile.TemporaryDirectory() as tmp:
            rates, cals = exposures(Path(tmp))
            for path in cals:
                with fits.open(path, mode='update') as hdus:
                    hdus[0].header['RA_V1'] = 150.
                    hdus[0].header['PA_V3'] = 31. if '05101' in path.name else 30.
            records = pointings.plan_pointings(cals)
            self.assertEqual([len(r['files']) for r in records], [4, 4])
            self.assertEqual(len(pointings.plan_pointings(cals, 'visit')), 1)
            self.assertEqual(len(pointings.plan_pointings(cals, 'exposure')), 4)

    def test_pipeline_associations_extractions_and_diagnostics_stay_separate(self):
        from nirspec_ninja.pipeline import leggos
        associations = []
        def spec3(pipeline, filename):
            product = json.loads(Path(filename).read_text())['products'][0]
            associations.append(product)
            fits.PrimaryHDU().writeto(Path(pipeline.output_dir) /
                                     (product['name'] + '_s200a1_s2d.fits'))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rates, _ = exposures(root)
            with patch.object(leggos, 'preflight_crds'), \
                    patch.object(leggos, 'load_fixed_slit_extractor'), \
                    patch.object(leggos, 'run_jwst_spec3', side_effect=spec3), \
                    patch.object(leggos, 'extract_fixed_slit_s2d', return_value=['spectrum.csv']) as extract, \
                    patch('nirspec_ninja.pipeline.fs_background_groups.build_background_groups') as gradients, \
                    patch('nirspec_ninja.pipeline.leggos_extract_fs_sources.extract_leggos_sources') as sources:
                outputs = leggos.run_fixed_slit_pipeline('Target', root, rates, runspec2=False)
            self.assertEqual(len(outputs), 2)
            self.assertEqual(len(associations), 2)
            for product in associations:
                members = [m['expname'] for m in product['members']]
                self.assertEqual(len(members), 4)
                self.assertEqual(len({pointings.exposure_set(Path(p)) for p in members}), 1)
            self.assertEqual(extract.call_count, 2)
            self.assertEqual(gradients.call_count, 1)
            self.assertEqual(len(gradients.call_args.args[1]), 2)
            self.assertEqual(sources.call_count, 2)
            self.assertEqual(len({c.args[1].parent for c in extract.call_args_list}), 2)
            self.assertTrue(all(c.kwargs['_pointing_subset'] for c in sources.call_args_list))
            for call in extract.call_args_list:
                header = fits.getheader(call.args[0][0])
                self.assertEqual(header['FSPOINT'], call.args[1].parent.name)
                self.assertEqual(header['FSDIR'], 'FS/pointings/' + header['FSPOINT'])

    def test_standalone_sources_use_same_pointing_boundaries(self):
        from nirspec_ninja.pipeline import leggos_extract_fs_sources as sources
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, cals = exposures(root)
            with patch.object(sources, '_extract_pointing_sources', return_value=[{'status': 'ok'}]) as extract:
                reports = sources.extract_leggos_sources(cals, root / 'FS' / 'sources')
            self.assertEqual(extract.call_count, 2)
            self.assertEqual(len({r['pointing_id'] for r in reports}), 2)
            self.assertTrue(all(len(c.args[0]) == 4 for c in extract.call_args_list))

    def test_background_lookup_never_reuses_legacy_combined_curve(self):
        from nirspec_ninja.pipeline.epoch_background import background_directory
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _, cals = exposures(root)
            records = pointings.plan_pointings(cals)
            pointings.prepare_pointing_roots(root / 'FS', records)
            row = dict(grating='PRISM', filter='CLEAR', method='cube')
            with self.assertRaisesRegex(ValueError, 'explicit reviewed background_provider'):
                background_directory(root / 'FS', row)


if __name__ == '__main__':
    unittest.main()
