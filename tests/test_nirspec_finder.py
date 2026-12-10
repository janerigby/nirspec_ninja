"""Offline finder chart generation with a known celestial-WCS image."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from nirspec_ninja.finder import nirspec_finder as finder

class FinderTests(unittest.TestCase):
    def _check_chart(self, image_pixels, fszoom=False):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); exposure = root/'exposure.fits'
            hdu = fits.PrimaryHDU()
            hdu.header.update(INSTRUME='NIRSPEC', RA_V1=150., DEC_V1=20., PA_V3=30., EXP_TYPE='NRS_IFU')
            hdu.writeto(exposure)
            footprints, center, size, _, _, _ = finder.geometry(exposure)
            self.assertEqual(set(footprints), set(finder.NAMES))
            self.assertGreater(size, 0)
            wcs = WCS(naxis=2)
            wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
            wcs.wcs.crval = [center.ra.deg, center.dec.deg]
            wcs.wcs.crpix = [(image_pixels + 1) / 2, (image_pixels + 1) / 2]
            wcs.wcs.cdelt = [-.001, .001]
            image = root/'image.fits'; output = root/'finder.png'
            fits.PrimaryHDU(np.random.default_rng(3).normal(size=(image_pixels,image_pixels)), wcs.to_header()).writeto(image)
            with patch('sys.argv', ['nirspec_finder', str(exposure), '--image', str(image), '--output', str(output), '--regions'] + (['--FSzoom'] if fszoom else [])), patch.object(finder, 'wise_image', side_effect=AssertionError('network forbidden')):
                finder.main()
            self.assertGreater(output.stat().st_size, 1000)
            self.assertEqual(output.with_suffix('.reg').read_text().count('polygon('), len(finder.NAMES))
            record = json.loads(output.with_suffix('.json').read_text())
            self.assertEqual(record['image'], str(image))
            self.assertEqual(record['fiducial']['aperture'], 'S200A1')
            if fszoom:
                self.assertTrue(record['FSzoom'])
                self.assertAlmostEqual(record['size_arcmin'], 100/60)
                self.assertAlmostEqual(record['height_arcmin'], 1)

    def test_local_chart_and_region_outputs(self):
        self._check_chart(400)

    def test_partial_image_still_shows_all_apertures(self):
        self._check_chart(40)

    def test_fixed_slit_zoom(self):
        self._check_chart(400, fszoom=True)

    def test_missing_attitude_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'bad.fits'; hdu = fits.PrimaryHDU(); hdu.header['INSTRUME']='NIRSPEC'; hdu.writeto(path)
            with self.assertRaisesRegex(ValueError, 'Missing attitude'):
                finder.geometry(path)

class DirectoryFinderTests(unittest.TestCase):
    def _exposure(self, path, dither=1, detector='NRS1', date='2024-02-27', grating='G235H'):
        hdu = fits.PrimaryHDU()
        hdu.header.update(INSTRUME='NIRSPEC', RA_V1=150. + dither * .00001,
                          DEC_V1=20., PA_V3=30., EXP_TYPE='NRS_IFU',
                          PROGRAM='03843', OBSERVTN='002', VISIT='001',
                          GRATING=grating, FILTER='F170LP', **{'DATE-OBS': date},
                          DETECTOR=detector, PATT_NUM=dither, TARGNAME='SGAS-test')
        hdu.writeto(path)

    def test_grouping_and_detector_deduplication(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for detector in ['nrs1', 'nrs2']:
                self._exposure(root/f'jw_test_00001_{detector}_rate.fits', detector=detector.upper())
            self._exposure(root/'jw_test_00001_nrs1_rateints.fits')
            self._exposure(root/'jw_test_00002_nrs1_rate.fits', dither=2)
            self._exposure(root/'jw_other_nrs1_rate.fits', date='2024-02-28')
            self._exposure(root/'jw_mode_nrs1_rate.fits', grating='G140H')
            # These deliberately invalid FITS backups must be rejected by name,
            # before any FITS header is read.
            (root/'jw_test_00001_nrs1_rate_before_cleaning.fits').write_text('backup; do not open')
            (root/'jw_test_00001_nrs1_rateints_before_cleaning.fits').write_text('backup; do not open')
            fits.PrimaryHDU().writeto(root/'mosaic.fits')
            groups = finder.exposure_groups(root)
            self.assertEqual(len(groups), 2)
            group = next(paths for key, paths in groups.items() if key[0] == '2024-02-27' and key[4] == 'G235H')
            self.assertEqual(len(group), 3)
            self.assertTrue(all('_nrs1_rate.fits' in p.name for p in group))
            names = [finder.group_output_name(root, key, True) for key in groups]
            self.assertEqual(len(set(names)), 2)
            self.assertTrue(all('coverage_FSzoom.png' in name for name in names))
            self.assertTrue(all('2024-02-27' in name for name in names))
            key = ('2024-06-20', '04125', '022', '001', 'PRISM', 'CLEAR', 'NRS_IFU')
            self.assertEqual(
                finder.group_output_name(Path('sci'), key, False),
                'jw04125_obs022_visit001_2024-06-20_PRISM-CLEAR_NRS_IFU_coverage_full.png')

    def test_union_retains_concavity_and_disjoint_components(self):
        from shapely.geometry import Polygon
        from shapely.ops import unary_union
        from astropy.coordinates import SkyCoord
        plane = WCS(naxis=2)
        plane.wcs.ctype = ['RA---TAN', 'DEC--TAN']
        plane.wcs.crval = [150., 20.]
        plane.wcs.crpix = [1, 1]
        plane.wcs.cdelt = [-1/3600, 1/3600]
        boxes = [np.array([[0,0],[2,0],[2,1],[0,1],[0,0]]),
                 np.array([[0,0],[1,0],[1,2],[0,2],[0,0]]),
                 np.array([[5,0],[6,0],[6,1],[5,1],[5,0]])]
        entries = [(None, {'NRS_FULL_IFU': plane.pixel_to_world(*box.T)}) for box in boxes]
        merged = finder.coverage_union(entries, SkyCoord(150.,20.,unit='deg'))
        self.assertEqual(len(merged['NRS_FULL_IFU']), 2)
        actual = unary_union([Polygon(np.column_stack(plane.world_to_pixel(part)))
                              for part in merged['NRS_FULL_IFU']])
        expected = unary_union([Polygon(box) for box in boxes])
        self.assertLess(actual.symmetric_difference(expected).area, 1e-6)
        self.assertLess(actual.area, actual.convex_hull.area)

    def test_pointing_groups_do_not_chain_small_offsets(self):
        from astropy.coordinates import SkyCoord
        exposures = []
        for index, offset in enumerate([0., .8, 1.6]):
            coordinates = SkyCoord(np.array([0., .01, .01, 0., 0.]) / 3600 + offset / 3600,
                                   np.array([0., 0., .01, .01, 0.]) / 3600, unit='deg')
            exposures.append((Path(f'{index}.fits'), {name: coordinates for name in finder.NAMES}))
        groups = finder.pointing_groups(exposures)
        self.assertEqual(sorted(map(len, groups)), [1, 2])
        for group in groups:
            indices = [int(e[0].stem) for e in group]
            self.assertLessEqual((max(indices) - min(indices)) * .8, 1.)
        self.assertEqual(len(finder.pointing_groups(exposures, 'visit')), 1)
        self.assertEqual(len(finder.pointing_groups(exposures, 'exposure')), 3)

    def test_directory_splits_large_offsets_and_names_targets(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for block, offset in [('03101', 0.), ('05101', 3.2 / 3600)]:
                for number in [1, 2]:
                    path = root / f'jw04125022001_{block}_{number:05d}_nrs1_rate.fits'
                    self._exposure(path, dither=number,
                                   date='2024-02-27' if number == 1 else '2024-02-28')
                    with fits.open(path, mode='update') as hdus:
                        hdus[0].header['RA_V1'] += offset
            base = ['nirspec_finder', str(root)]
            for extra, expected in [([], [2, 2]),
                                    (['--pointing-grouping', 'visit'], [4]),
                                    (['--pointing-grouping', 'exposure'], [1, 1, 1, 1]),
                                    (['--pointing-separation', '5'], [4])]:
                with patch('sys.argv', base + extra), patch.object(finder, 'render_chart') as render:
                    finder.main()
                self.assertEqual(sorted(len(c.kwargs['exposures']) for c in render.call_args_list), expected)
                filenames = [c.args[0].output.name for c in render.call_args_list]
                self.assertEqual(len(set(filenames)), len(filenames))
                self.assertTrue(all(n.startswith('SGAS-test_jw') for n in filenames))
                if extra != ['--pointing-grouping', 'exposure']:
                    self.assertTrue(all('2024-02-27' in n and '-to-' not in n for n in filenames))
                if not extra:
                    self.assertIn('_p01_03101_', filenames[0])
                    self.assertIn('_p02_05101_', filenames[1])
            for option in ['--prefix', '--target-name']:
                with patch('sys.argv', base + [option, 'My target']), patch.object(finder, 'render_chart') as render:
                    finder.main()
                self.assertTrue(all(c.args[0].output.name.startswith('My-target_') for c in render.call_args_list))

    def test_directory_render_and_provenance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self._exposure(root/'jw_test_00001_nrs1_rate.fits')
            self._exposure(root/'jw_test_00002_nrs1_rate.fits', dither=2)
            _, center, _, _, _, _ = finder.geometry(root/'jw_test_00001_nrs1_rate.fits')
            wcs = WCS(naxis=2)
            wcs.wcs.ctype = ['RA---TAN', 'DEC--TAN']
            wcs.wcs.crval = [center.ra.deg, center.dec.deg]
            wcs.wcs.crpix = [200,200]
            wcs.wcs.cdelt = [-.001,.001]
            image = root/'image.fits'
            fits.PrimaryHDU(np.random.default_rng(4).normal(size=(400,400)), wcs.to_header()).writeto(image)
            destination = root / 'working_directory'
            destination.mkdir()
            with patch('sys.argv', ['nirspec_finder', str(root), '--image', str(image), '--FSzoom', '--regions']), patch.object(finder, 'wise_image', side_effect=AssertionError('network forbidden')), patch.object(Path, 'cwd', return_value=destination):
                finder.main()
            outputs = list(destination.glob('*.png'))
            self.assertEqual(len(outputs), 1)
            self.assertFalse((root / 'finders').exists())
            meta = json.loads(outputs[0].with_suffix('.json').read_text())
            self.assertEqual(len(meta['inputs']), 2)
            self.assertEqual(meta['group']['date_obs'], '2024-02-27')
            self.assertEqual(meta['fs_directory'], 'FS/pointings/' + meta['pointing_id'])
            self.assertTrue(outputs[0].name.startswith(meta['pointing_id'] + '_'))
            self.assertEqual(len(meta['coverage_vertices_icrs_deg']), 5)
            regions = outputs[0].with_suffix('.reg').read_text()
            self.assertNotIn('S200B1', regions)
            self.assertIn('NRS_FULL_IFU', regions)
            self.assertEqual(meta['pointings'][1]['dither'], 2)
            # The same overlapping pointings merge in IFU mode but must retain
            # both fixed-slit outlines in MSA mode, in the chart and DS9 export.
            self.assertEqual(len(meta['coverage_vertices_icrs_deg']['NRS_S200A1_SLIT']), 1)
            for path in root.glob('*_rate.fits'):
                with fits.open(path, mode='update') as hdus:
                    hdus[0].header['EXP_TYPE'] = 'NRS_MSASPEC'
            with patch('sys.argv', ['nirspec_finder', str(root), '--image', str(image), '--FSzoom', '--regions']), patch.object(finder, 'wise_image', side_effect=AssertionError('network forbidden')), patch.object(Path, 'cwd', return_value=destination):
                finder.main()
            msa_output, = destination.glob('*NRS_MSASPEC*.png')
            msa_meta = json.loads(msa_output.with_suffix('.json').read_text())
            for name in ['S200A1', 'S200A2', 'S400A1', 'S1600A1']:
                self.assertEqual(len(msa_meta['coverage_vertices_icrs_deg'][f'NRS_{name}_SLIT']), 2)
            self.assertEqual(len(msa_meta['coverage_vertices_icrs_deg']['NRS_FULL_IFU']), 1)
            msa_regions = msa_output.with_suffix('.reg').read_text()
            self.assertEqual(msa_regions.count('text={NRS_S200A1_SLIT}'), 2)
            self.assertNotIn('S200B1', msa_regions)
            self.assertIn('individual fixed-slit footprints', msa_meta['note'])
            # Explicit selection overrides either mode's default, and applies
            # to both rendered footprints and region output.
            for mode, selection, expected in [('NRS_MSASPEC', 'merged', 1),
                                               ('NRS_IFU', 'individual', 2)]:
                for path in root.glob('*_rate.fits'):
                    with fits.open(path, mode='update') as hdus:
                        hdus[0].header['EXP_TYPE'] = mode
                with patch('sys.argv', ['nirspec_finder', str(root), '--image', str(image), '--FSzoom', '--regions', '--fixed-slit-outlines', selection]), patch.object(finder, 'wise_image', side_effect=AssertionError('network forbidden')), patch.object(Path, 'cwd', return_value=destination):
                    finder.main()
                output, = destination.glob(f'*{mode}*.png')
                metadata = json.loads(output.with_suffix('.json').read_text())
                self.assertEqual(len(metadata['coverage_vertices_icrs_deg']['NRS_S200A1_SLIT']), expected)
                self.assertEqual(len(metadata['coverage_vertices_icrs_deg']['NRS_FULL_IFU']), 1)
                self.assertEqual(output.with_suffix('.reg').read_text().count('text={NRS_S200A1_SLIT}'), expected)
