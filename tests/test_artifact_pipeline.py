"""Short integration checks for cleaned-array scoring and Stage 3 reporting."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from nirspec_ninja.artifacts.pipeline import score_cleaned, annotate, propagate_stage3, SUMMARY, FITS_SUMMARY, read_score_metadata
from nirspec_ninja.artifacts.features import features, features_arrays
from nirspec_ninja.artifacts.masked_glow import measure
from nirspec_ninja.artifacts.detect import diagnostic


class ArtifactPipelineTests(unittest.TestCase):
    def test_array_equivalence_and_png_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'synthetic_rate_after_cleaning.fits'
            data = np.random.default_rng(4).normal(size=(2048, 2048)).astype('float32')
            dq = np.zeros(data.shape, dtype='uint32')
            header = fits.Header(dict(TEMPLATE='NIRSpec IFU', GRATING='PRISM', DETECTOR='NRS1'))
            fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(data, name='SCI'),
                          fits.ImageHDU(dq, name='DQ')]).writeto(path)
            expected = features(path, compute_glow=False)
            actual = features_arrays(data, dq, 'IFU')
            np.testing.assert_array_equal(expected[2], actual[2])
            original = data.copy()
            mask_path = Path(tmp)/'synthetic_mask.fits'
            mask = np.ones(data.shape, dtype='uint8'); mask[:, 900:1100] = 0
            fits.HDUList([fits.PrimaryHDU(header=header), fits.ImageHDU(mask, name='SCI')]).writeto(mask_path)
            old_glow, _, _ = measure(path, Path(tmp), actual[1])
            with patch('nirspec_ninja.artifacts.detect.diagnostic', wraps=diagnostic) as plot:
                record = score_cleaned(data, dq, header, path, mask_path)
            self.assertEqual(record['glow_score'], float(old_glow.max()))
            self.assertTrue(path.with_name(path.stem + '_artifacts.png').is_file())
            self.assertEqual(record['glow_score'], 0)
            self.assertEqual(record['column_score'], float(actual[2].max()))
            self.assertEqual(plot.call_args.args[1], path.with_name(path.stem + '_artifacts.png'))
            self.assertIs(plot.call_args.kwargs['data'], data)
            np.testing.assert_array_equal(data, original)
            self.assertEqual(json.loads(path.with_suffix('.artifacts.json').read_text())['version'], '0.3')

    def test_stage3_median_max_and_detector_membership(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); members = []
            for i, (detector, glow, column) in enumerate([('NRS1', 2, 5), ('NRS1', 8, 9), ('NRS2', 100, 100)]):
                path = root / f'input{i}_cal.fits'
                fits.PrimaryHDU(header=fits.Header(dict(DETECTOR=detector, FILTER='CLEAR', GRATING='PRISM'))).writeto(path)
                annotate(path, dict(glow_score=glow, column_score=column))
                members.append(dict(expname=str(path), exptype='science'))
            output = root / 'visit_s2d.fits'
            fits.PrimaryHDU(header=fits.Header(dict(DETECTOR='NRS1', FILTER='CLEAR', GRATING='PRISM'))).writeto(output)
            asn = root / 'asn.json'; asn.write_text(json.dumps(dict(products=[dict(name='visit', members=members)])))
            propagate_stage3(asn, root)
            header = fits.getheader(output)
            self.assertEqual([header[FITS_SUMMARY[key][0]] for key in SUMMARY], [5, 8, 7, 9])
            self.assertEqual([read_score_metadata(header)[key] for key in SUMMARY], [5, 8, 7, 9])
            for key, (short, comment) in FITS_SUMMARY.items():
                self.assertNotIn(key, header)
                self.assertEqual(header.comments[short], comment)
                self.assertFalse(header.cards[short].image.startswith('HIERARCH'))
            self.assertEqual(json.loads(output.with_suffix('.artifacts.json').read_text())['input_count'], 2)
            with fits.open(output, mode='update') as hdus:
                hdus[0].header['EXPMID'] = 60000.
            from nirspec_ninja.fixed_slit._extraction_helpers import get_keywords_from_jwst_header2
            metadata = get_keywords_from_jwst_header2(str(output))
            self.assertEqual([metadata[key] for key in SUMMARY], [5, 8, 7, 9])


if __name__ == '__main__':
    unittest.main()
