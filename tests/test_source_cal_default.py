"""Default CAL routing, cache invalidation and unchanged source output naming."""
from pathlib import Path
from types import SimpleNamespace
import tempfile
import json
import unittest
from unittest.mock import patch
import numpy as np
from stdatamodels.jwst import datamodels
from nirspec_ninja.fixed_slit.source_preparation import prepare_source_s2d
from nirspec_ninja.fixed_slit.source_extraction import wrap_extract_sources


def fake_prepare(cal,outdir,**settings):
    outdir=Path(outdir);path=outdir/'group_S2Dnod1.fits'
    with datamodels.SlitModel(data=np.ones((8,8),np.float32)) as m:
        m.meta.cal_step.outlier_detection='SKIPPED'
        m.save(path)
    artifact=outdir/'group_cal_artifacts.json';artifact.write_text('{}')
    report=dict(groups=[dict(selected=True,fits=str(path),source_center_row=4.,
        cal_artifacts=dict(status='complete',flagged_samples=1,report=str(artifact)))])
    (outdir/'source_cal_extraction.json').write_text(json.dumps(report))
    return report


class DefaultCALTests(unittest.TestCase):
    def test_cache_preserves_inputs_and_invalidates_on_cal_changes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'example_s2d.fits';source.write_bytes(b'original S2D')
            cal=root/'example_cal.fits';cal.write_bytes(b'first CAL')
            with patch('nirspec_ninja.fixed_slit.source_cal.extract_source_cal',side_effect=fake_prepare) as make:
                first=prepare_source_s2d(source,root/'sources')
                again=prepare_source_s2d(source,root/'sources')
                self.assertEqual(first,again);self.assertEqual(make.call_count,1)
                self.assertEqual(Path(first['s2d']).name,source.name)
                self.assertTrue(Path(first['cal_artifacts']['report']).exists())
                self.assertTrue(make.call_args.kwargs['cal_artifact_detection'])
                self.assertFalse(make.call_args.kwargs['extract_1d'])
                cal.write_bytes(b'changed CAL')
                changed=prepare_source_s2d(source,root/'sources')
                self.assertNotEqual(first['s2d'],changed['s2d']);self.assertTrue(Path(first['s2d']).exists())
            self.assertEqual(source.read_bytes(),b'original S2D')
            self.assertEqual(cal.read_bytes(),b'changed CAL')

    def test_missing_cal_fails_instead_of_silently_using_s2d(self):
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'example_s2d.fits';source.touch()
            with self.assertRaisesRegex(FileNotFoundError,'original CAL'):
                prepare_source_s2d(source,Path(tmp)/'out')
            with patch('nirspec_ninja.fixed_slit.source_extraction.extract_source_s2d') as extract:
                report=wrap_extract_sources(tmp,Path(tmp)/'out')
                self.assertEqual(report[0]['status'],'failed');extract.assert_not_called()

    def test_cache_rejects_a_product_with_generic_rejection(self):
        from astropy.io import fits
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);source=root/'example_s2d.fits';source.touch()
            (root/'example_cal.fits').write_bytes(b'CAL')
            with patch('nirspec_ninja.fixed_slit.source_cal.extract_source_cal',side_effect=fake_prepare):
                first=prepare_source_s2d(source,root/'out')
                with fits.open(first['s2d'],mode='update') as h:
                    h[0].header['S_OUTLIR']='COMPLETE'
                with self.assertRaisesRegex(ValueError,'must skip generic'):
                    prepare_source_s2d(source,root/'out')

    def test_default_routes_to_cal_and_disables_posthoc_masking(self):
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'example_s2d.fits';source.touch();clean=Path(tmp)/'cache'/source.name
            prepared=dict(status='ok',s2d=str(clean),center_hint=12.,manifest='manifest',cal_artifacts={'status':'complete'})
            with patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d',return_value=prepared) as prepare, patch('nirspec_ninja.fixed_slit.source_extraction.extract_source_s2d',return_value=dict(status='ok')) as extract:
                rows=wrap_extract_sources(tmp,Path(tmp)/'out')
                self.assertEqual(extract.call_args.args[0],clean)
                self.assertFalse(extract.call_args.kwargs['mask_nod_artifacts'])
                self.assertEqual(extract.call_args.kwargs['center_hint'],12.)
                self.assertEqual(rows[0]['input'],str(source.resolve()))
                self.assertTrue(prepare.call_args.kwargs['cal_artifact_detection'])
            with patch('nirspec_ninja.fixed_slit.source_preparation.prepare_source_s2d') as prepare, patch('nirspec_ninja.fixed_slit.source_extraction.extract_source_s2d',return_value=dict(status='ok')) as extract:
                wrap_extract_sources(tmp,Path(tmp)/'legacy',cal_based=False)
                prepare.assert_not_called();self.assertTrue(extract.call_args.kwargs['mask_nod_artifacts'])

if __name__=='__main__':unittest.main()
