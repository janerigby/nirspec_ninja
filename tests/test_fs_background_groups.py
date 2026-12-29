"""Shared backgrounds: migration, independent selections, weighting and IFU mapping."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from nirspec_ninja.pipeline import fs_background_groups as groups
from nirspec_ninja.pipeline.epoch_background import background_directory, validate_backgrounds
from nirspec_ninja.subtract_background import fs_background as bg
from nirspec_ninja.diagnostics import fs_gradients as diag
from nirspec_ninja.pipeline.migrate_background_layout import migration_plan, apply_plan


def pointing(identifier, start, exposure):
    return dict(id=identifier, target='Target', grating='PRISM', filter='CLEAR',
                start_mjd=start, end_mjd=start + .01,
                files=[f'/inputs/{exposure}_nrs1_cal.fits'], exposure_ids=[exposure + '_nrs_'.rstrip('_')])


def sample(root):
    records = [pointing('p01', 60000., 'jw00001001001_02101_00001'),
               pointing('p02', 60000.5, 'jw00001002001_02101_00001')]
    slits = {}
    wavelength = np.broadcast_to(np.linspace(.7, 5.3, 100), (40, 100)).copy()
    for i, record in enumerate(records):
        directory = root / 'pointings' / record['id'] / 'L3'
        directory.mkdir(parents=True)
        for j, name in enumerate(diag.GRADIENT_SLITS):
            path = directory / f'Level3_Target_FS_prism-clear_{name.lower()}_s2d.fits'
            fits.PrimaryHDU(header=fits.Header(dict(GRATING='PRISM', FILTER='CLEAR'))).writeto(path)
            brightness = np.full_like(wavelength, i * 4. + j + 1.)
            slits[path.resolve()] = bg.SlitPixels(name, brightness, wavelength, np.full_like(wavelength, .01), None)
    return records, slits


class BackgroundGroupTests(unittest.TestCase):
    def test_preserves_reviewed_legacy_group_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            group = groups.plan_background_groups(records, 'Target')[0]
            legacy = root / 'backgrounds' / group['id'] / 'FS_bkg_override.txt'
            legacy.parent.mkdir(parents=True)
            contents = ('pointing_id S200A2 S400A1 S1600A1 S200A1\n'
                        'p01 0 1 -1 0\np02 1 0 0 -1\n')
            legacy.write_text(contents)
            (root / 'background_groups.json').write_text(json.dumps(dict(
                schema_version=1, groups=[group], background_map_sha256=None)))
            archive = apply_plan(migration_plan(Path(tmp)))
            groups.prepare_background_groups(root, records, 'Target')
            destination = root.parent / 'backgrounds/FS' / group['id']
            self.assertEqual((destination / 'FS_bkg_override.txt').read_text(), contents)
            self.assertFalse(legacy.exists())
            self.assertEqual((archive / legacy.relative_to(Path(tmp))).read_text(), contents)

    def test_time_episodes_cross_visits_and_midnight_but_not_gaps_over_two_days(self):
        records = [pointing('p1', 60000.99, 'a'), pointing('p2', 60001.01, 'b'),
                   pointing('p3', 60003.03, 'c')]
        planned = groups.plan_background_groups(records, 'Target')
        self.assertEqual([len(g['pointings']) for g in planned], [2, 1])
        planned = groups.plan_background_groups(records, 'Target', {'p1': 'field-a', 'p2': 'field-b'})
        self.assertEqual(len(planned), 3)
        with self.assertRaisesRegex(ValueError, 'Unknown'):
            groups.plan_background_groups(records, 'Target', {'missing': 'a'})

    def test_migrates_local_and_shared_choices_once_and_preserves_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, slits = sample(root)
            shared = root / 'diagnostics' / 'FS_bkg_override.txt'
            shared.parent.mkdir()
            shared.write_text('target grating S200A2 S400A1 S1600A1 S200A1\nTarget PRISM 0 1 -1 0\n')
            local = root / 'pointings' / 'p02' / 'diagnostics' / 'FS_bkg_override.txt'
            local.parent.mkdir()
            local.write_text('target grating S200A2 S400A1 S1600A1 S200A1\nTarget PRISM 1 0 0 -1\n')
            before = {p: p.read_bytes() for p in slits}
            group = groups.plan_background_groups(records, 'Target')[0]
            (root / 'background_groups.json').write_text(json.dumps(dict(
                schema_version=1, groups=[group], background_map_sha256=None)))
            archive = apply_plan(migration_plan(Path(tmp)))
            groups.prepare_background_groups(root, records, 'Target')
            override = root.parent / 'backgrounds' / 'FS' / group['id'] / 'FS_bkg_override.txt'
            rows = groups.read_group_selection(override, group)
            self.assertEqual(list(rows['p01'].values()), [0, 1, -1, 0])
            self.assertEqual(list(rows['p02'].values()), [1, 0, 0, -1])
            self.assertFalse(shared.exists())
            self.assertTrue((archive / shared.relative_to(Path(tmp))).exists())
            self.assertTrue((archive / local.relative_to(Path(tmp))).exists())
            edited = override.read_text().replace('p01 0 1 -1 0', 'p01 1 1 1 1')
            override.write_text(edited)
            groups.prepare_background_groups(root, records, 'Target')
            self.assertEqual(override.read_text(), edited)
            self.assertTrue(all(p.read_bytes() == contents for p, contents in before.items()))
            with self.assertRaisesRegex(ValueError, 'membership changed'):
                groups.prepare_background_groups(root, records[:1], 'Target')

    def test_eight_candidates_selected_independently_and_one_common_spectrum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, slits = sample(root)
            group = groups.prepare_background_groups(root, records, 'Target')[0]
            directory = root.parent / 'backgrounds' / 'FS' / group['id']
            override = directory / 'FS_bkg_override.txt'
            # Select values 1 and 8, one from each pointing: median must be 4.5.
            override.write_text('pointing_id S200A2 S400A1 S1600A1 S200A1\np01 1 0 0 0\np02 0 0 0 -1\n')
            with patch.object(bg, 'read_slit_pixels', side_effect=lambda path: iter([slits[Path(path).resolve()]])), \
                    contextlib.redirect_stdout(io.StringIO()):
                groups.fit_background_group(root, group, detect_traces=False, jbt_background=False)
            curve = np.genfromtxt(directory / 'PRISM_CLEAR_smoothed_bkg.csv', delimiter=',', names=True)
            np.testing.assert_allclose(curve['median_bkg_MJy_sr'], 4.5)
            np.testing.assert_array_equal(curve['n_measurements'], 2)
            metadata = json.loads((directory / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
            self.assertEqual(metadata['contributing_slits'], ['P1/S200A2', 'P2/S200A1'])
            self.assertEqual(len(json.loads((directory / 'gradient_summary.json').read_text())), 8)
            groups.validate_group_fit(directory, 'PRISM', 'CLEAR')
            estimate = bg.load_diagnostic_background(directory, 'PRISM', 'CLEAR', np.linspace(1., 5., 20))
            np.testing.assert_allclose(estimate['brightness'], 4.5)
            np.testing.assert_array_equal(estimate['n_slits'], 2)
            with self.assertRaisesRegex(ValueError, 'legacy pointing/epoch curves are inactive'):
                bg.load_diagnostic_background(root / 'diagnostics', 'PRISM', 'CLEAR', np.linspace(1., 5., 20))
            override.write_text(override.read_text().replace('p01 1 0 0 0', 'p01 0 1 0 0'))
            with self.assertRaisesRegex(ValueError, 'Stale shared background'):
                groups.validate_group_fit(directory, 'PRISM', 'CLEAR')

    def test_spectrum_limits_ignore_individual_and_jbt_outliers(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, slits = sample(root)
            next(iter(slits.values())).brightness[:] = 1e6
            group = groups.prepare_background_groups(root, records, 'Target')[0]
            limits = []
            def capture(figure, *args, **kwargs):
                limits.append(figure.axes[-1].get_ylim())
            with patch.object(bg, 'read_slit_pixels', side_effect=lambda path: iter([slits[Path(path).resolve()]])), \
                    patch.object(diag, 'predicted_jbt_background', return_value=(np.array([1., 5.]), np.array([1e8, 1e8]), {})), \
                    patch.object(groups.Figure, 'savefig', autospec=True, side_effect=capture), \
                    contextlib.redirect_stdout(io.StringIO()):
                groups.fit_background_group(root, group, detect_traces=False)
            curve = np.genfromtxt(root.parent / 'backgrounds' / 'FS' / group['id'] / 'PRISM_CLEAR_smoothed_bkg.csv', delimiter=',', names=True)
            self.assertEqual(limits[0][0], 0.)
            self.assertAlmostEqual(limits[0][1], 1.25 * np.max(curve['median_bkg_MJy_sr']))
            self.assertLess(limits[0][1], 10.)

    def test_saved_fit_records_family_fraction_and_resolved_micron_scale(self):
        for grating, fraction in [('PRISM', .02), ('G235H', .4), ('G235M', .2)]:
            with self.subTest(grating=grating), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp) / 'Target' / 'FS'
                records, slits = sample(root)
                for record in records:
                    record['grating'] = grating
                for path in slits:
                    with fits.open(path, mode='update') as hdus:
                        hdus[0].header['GRATING'] = grating
                group = groups.prepare_background_groups(root, records, 'Target')[0]
                with patch.object(bg, 'read_slit_pixels', side_effect=lambda path: iter([slits[Path(path).resolve()]])), \
                        patch.object(groups.Figure, 'savefig'), contextlib.redirect_stdout(io.StringIO()):
                    groups.fit_background_group(root, group, detect_traces=False, jbt_background=False)
                directory = root.parent / 'backgrounds' / 'FS' / group['id']
                metadata = json.loads((directory / f'{grating}_CLEAR_smoothed_bkg.json').read_text())
                self.assertAlmostEqual(metadata['smoothing_um'], fraction * (5.3 - .7))
                field = 'prism' if grating == 'PRISM' else 'high' if grating.endswith('H') else 'medium'
                self.assertEqual(metadata[field + '_smoothing_fraction'], fraction)

    def test_explicit_background_groups_resolve_nearby_dates_across_visits(self):
        from astropy.time import Time
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            records[0].update(start_mjd=60000.99, end_mjd=60001.)
            records[1].update(start_mjd=60001.01, end_mjd=60001.02)
            groups.prepare_background_groups(root, records, 'Target')
            files = []
            for i, record in enumerate(records):
                path = root.parent / 'L2b' / 'sci' / Path(record['files'][0]).name
                path.parent.mkdir(parents=True, exist_ok=True)
                h = fits.Header(dict(PROGRAM='00001', OBSERVTN=str(i + 1), VISIT='001',
                    GRATING='PRISM', FILTER='CLEAR', EXPSTART=record['start_mjd'], EXPEND=record['end_mjd']))
                h['DATE-OBS'] = Time(record['start_mjd'], format='mjd').isot[:10]
                fits.PrimaryHDU(header=h).writeto(path)
                files.append(path)
            rows = groups.plan_background_epochs(files, root)
            assigned = groups.assign_background_groups(rows, root)
            self.assertEqual(len({r['epoch'] for r in assigned}), 1)
            self.assertTrue(all(r['method'] == 'cube' for r in assigned))

    def test_editing_background_map_invalidates_old_routing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            groups.prepare_background_groups(root, records, 'Target')
            (root / 'background_group_map.json').write_text('{"p01": "other-field"}')
            with self.assertRaisesRegex(ValueError, 'map changed'):
                groups.assign_background_groups([], root)

    def test_ifu_exposures_use_explicit_group_mapping_including_detector_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            records[1]['start_mjd'] += 10
            records[1]['end_mjd'] += 10
            planned = groups.prepare_background_groups(root, records, 'Target')
            row = dict(grating='PRISM', filter='CLEAR', epoch='2023-02-25', method='cube', sequence='001',
                       files=[r['files'][0].replace('_nrs1_', '_nrs2_') for r in records])
            assigned = groups.assign_background_groups([row], root)
            self.assertEqual(len(assigned), 2)
            self.assertTrue(all(r['method'] == 'detector' for r in assigned))
            self.assertEqual({r['background_group'] for r in assigned}, {g['id'] for g in planned})
            for item in assigned:
                self.assertEqual(background_directory(root, item), root.parent / 'backgrounds' / 'FS' / item['background_group'])
            row['files'] = ['/inputs/unknown_nrs1_cal.fits']
            with self.assertRaisesRegex(ValueError, 'No background group'):
                groups.assign_background_groups([row], root)

    def test_ifu_workflow_routes_two_groups_through_detector_subtraction(self):
        from nirspec_ninja.pipeline import epoch_background as workflow
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            records[1]['start_mjd'] += 10
            records[1]['end_mjd'] += 10
            for record in records:
                path = root.parent / Path(record['files'][0]).name
                fits.PrimaryHDU(header=fits.Header(dict(EXPSTART=record['start_mjd'],
                    EXPEND=record['end_mjd']))).writeto(path)
                record['files'] = [str(path.resolve())]
            planned = groups.prepare_background_groups(root, records, 'Target')
            for group in planned:
                directory = root.parent / 'backgrounds/FS' / group['id']
                path = directory / 'PRISM_CLEAR_smoothed_bkg.csv'
                path.write_text('fixture')
                path.with_suffix('.json').write_text(json.dumps(dict(members=group['pointings'])))
            files = [r['files'][0] for r in records]
            output = root.parent / 'L3'
            output.mkdir()
            name = 'Level3_Target_NOBG'
            fits.PrimaryHDU(header=fits.Header(dict(GRATING='PRISM', FILTER='CLEAR'))).writeto(output / (name + '_s3d.fits'))
            association = output / 'asn.json'
            association.write_text(json.dumps(dict(products=[dict(name=name, members=[
                dict(expname=f, exptype='science') for f in files])])) )
            rows = [dict(grating='PRISM', filter='CLEAR', epoch='2023-02-25', method='cube', sequence='001', files=files)]
            context = dict(epoch_rows=rows, fs_root=root, background_dir=root / 'application', target='Target')
            spec3 = SimpleNamespace(output_dir=str(output))
            with patch.object(workflow, 'validate_backgrounds'), \
                    patch.object(workflow, 'load_diagnostic_background', side_effect=lambda directory, *args:
                                 dict(used=[dict(file=str(directory / 'PRISM_CLEAR_smoothed_bkg.csv'))])), \
                    patch.object(workflow, 'clone_spec3_parameters', return_value={}), \
                    patch.object(workflow, 'build_subtracted_cube') as build, \
                    contextlib.redirect_stdout(io.StringIO()):
                workflow.run_epoch_background(spec3, association, context)
            mapping = build.call_args.kwargs['epoch_by_file']
            self.assertEqual(set(mapping.values()), {g['id'] for g in planned})
            self.assertEqual(set(mapping), set(files))

    def test_group_selection_requires_every_pointing_and_rejects_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / 'Target' / 'FS'
            records, _ = sample(root)
            group = groups.prepare_background_groups(root, records, 'Target')[0]
            path = root.parent / 'backgrounds' / 'FS' / group['id'] / 'FS_bkg_override.txt'
            original = path.read_text()
            path.write_text(original + 'p01 1 1 1 1\n')
            with self.assertRaisesRegex(ValueError, 'duplicate'):
                groups.read_group_selection(path, group)
            path.write_text('pointing_id S200A2 S400A1 S1600A1 S200A1\np01 1 1 1 1\n')
            with self.assertRaisesRegex(ValueError, 'do not match'):
                groups.read_group_selection(path, group)


if __name__ == '__main__':
    unittest.main()
