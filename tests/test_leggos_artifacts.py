"""Short LEGGOS report checks; no JWST reductions or CRDS downloads."""
import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from nirspec_ninja.artifacts.leggos import (
    summarize_l2a, combine_reports, score_ifu_rate, _save_record, _signature,
)


class LeggosArtifactTests(unittest.TestCase):
    def make_rate(self, l2a, name, role='sci', grating='PRISM', cleaned=True):
        path = l2a / role / (name + '_rate.fits')
        path.parent.mkdir(parents=True, exist_ok=True)
        header = fits.Header(dict(TEMPLATE='NIRSpec IFU', DETECTOR='NRS1',
                                 FILTER='CLEAR', GRATING=grating,
                                 S_CLNFNS='COMPLETE' if cleaned else 'SKIPPED'))
        fits.PrimaryHDU(header=header).writeto(path)
        return path

    def record(self, path, glow, column, status='ok'):
        _save_record(path, dict(version='0.3', status=status, glow_score=glow,
                               column_score=column, rate_signature=_signature(path),
                               mask_signature=None))

    def test_reports_include_background_missing_and_unsupported_and_rank_either_score(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve(); l2a = root / 'target' / 'L2a'
            a = self.make_rate(l2a, 'glow'); self.record(a, 20, 1)
            b = self.make_rate(l2a, 'column', 'bkg'); self.record(b, 1, 30)
            c = self.make_rate(l2a, 'grating', grating='G235H'); self.record(c, None, None, 'unsupported')
            d = l2a / 'sci' / 'failed_rate.fits'
            report = summarize_l2a(l2a, [a, b, c, d, a])
            rows = list(csv.DictReader(report.open()))
            self.assertEqual(len(rows), 4)
            self.assertEqual([r['rate_file'] for r in rows[:2]], [str(b), str(a)])
            self.assertEqual(rows[0]['role'], 'bkg')
            self.assertEqual({r['status'] for r in rows[2:]}, {'missing_rate', 'unsupported'})
            self.assertEqual(rows[2]['glow_score'], '')
            combined = combine_reports([l2a, l2a], root / 'artifact_scores_all.csv')
            self.assertEqual(len(list(csv.DictReader(combined.open()))), 4)
            before = report.read_text()
            summarize_l2a(l2a, [a, b, c, d])
            self.assertEqual(before, report.read_text())

    def test_array_hook_backfill_and_stale_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            l2a = Path(tmp).resolve() / 'target' / 'L2a'
            path = self.make_rate(l2a, 'clean')
            mask = path.parent / 'custom_masks' / 'clean_mask.fits'
            model = SimpleNamespace(data=np.zeros((2,2)), dq=np.zeros((2,2)))
            with patch('nirspec_ninja.artifacts.leggos.score_cleaned', return_value=dict(version='0.3', status='ok', glow_score=2., column_score=3.)) as score:
                score_ifu_rate(path, mask, model=model)
            self.assertIs(score.call_args.args[0], model.data)
            self.assertTrue(score.call_args.args[-1])  # PNG default
            report = summarize_l2a(l2a)
            self.assertEqual(next(csv.DictReader(report.open()))['glow_score'], '2.0')
            with fits.open(path, mode='update') as hdus:
                hdus[0].header['TEST'] = 1
            summarize_l2a(l2a)
            self.assertEqual(next(csv.DictReader(report.open()))['status'], 'stale_record')
            with patch('nirspec_ninja.artifacts.leggos.score_ifu_rate', return_value=dict(status='ok', glow_score=4., column_score=5.)) as backfill:
                summarize_l2a(l2a, backfill=True, save_png=False)
            backfill.assert_called_once_with(path, mask, save_png=False)
            unclean = self.make_rate(l2a, 'unclean', cleaned=False)
            with patch('nirspec_ninja.artifacts.leggos.score_cleaned') as score:
                record = score_ifu_rate(unclean, mask)
            score.assert_not_called()
            self.assertEqual(record['status'], 'not_cleaned')


if __name__ == '__main__':
    unittest.main()
