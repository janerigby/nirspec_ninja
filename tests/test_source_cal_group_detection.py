"""Across-slit groups cannot contribute evidence to each other's rejection."""
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from astropy.io import fits
from nirspec_ninja.fixed_slit.source_cal import extract_source_cal


class WCS:
    def __call__(self,x,y): return 0.,0.,2.
    def invert(self,ra,dec,wave): return 10.,12.


class Product:
    def __init__(self):
        self.data=np.ones((25,30));self.err=np.ones((25,30));self.wht=np.ones((25,30))
        self.wavelength=np.broadcast_to(np.linspace(.6,5.3,30),self.data.shape).copy()
        self.meta=SimpleNamespace(wcs=WCS(),cal_step=SimpleNamespace())
    def save(self,path):
        primary=fits.PrimaryHDU()
        primary.header['S_OUTLIR']=self.meta.cal_step.outlier_detection
        fits.HDUList([primary,fits.ImageHDU(self.data,name='SCI')]).writeto(path)
    def close(self):pass


class GroupIsolationTests(unittest.TestCase):
    def test_detector_runs_before_resampling_inside_each_transverse_group(self):
        with tempfile.TemporaryDirectory() as tmp:
            cal=Path(tmp)/'example_cal.fits';cal.write_bytes(b'CAL')
            models=[SimpleNamespace(name='S200A1',dq=np.zeros((25,30),np.uint32),meta=SimpleNamespace(
                wcsinfo=SimpleNamespace(s_region='unused'),dither=SimpleNamespace(position_number=i%3+1))) for i in range(6)]
            groups=[]
            def apply(group,enabled=True):
                groups.append([next(i for i,m in enumerate(models) if m is a) for a in group]);group[0].dq[0,0]=1
                return dict(status='complete',flagged_samples=1,candidates=[])
            def resampler(container,**kwargs):
                self.assertEqual(container[0].dq[0,0],1)
                self.assertEqual(kwargs['weight_type'],'ivm')
                return SimpleNamespace(resample_many_to_one=Product)
            geometry=dict(centers=np.array([0,0,0,.8,.8,.8]),widths=np.full(6,.2),
                origin=np.zeros(2),scale=np.ones(2),across=np.array([1.,0.]))
            # Container keeps these simple objects unchanged; no pipeline references needed.
            with patch('nirspec_ninja.fixed_slit.source_cal._load_cal_models',return_value=(models,[dict(exposure=str(i)) for i in range(6)])), \
                 patch('nirspec_ninja.fixed_slit.source_cal.footprint_geometry',return_value=geometry), \
                 patch('nirspec_ninja.fixed_slit.cal_artifacts.apply_cal_artifacts',side_effect=apply), \
                 patch('jwst.datamodels.ModelContainer',side_effect=lambda a:a), \
                 patch('jwst.resample.resample_spec.ResampleSpec',side_effect=resampler), \
                 patch('jwst.lib.wcs_utils.get_wavelengths',side_effect=lambda a:a.wavelength), \
                 patch('nirspec_ninja.fixed_slit.source_cal.diagnostic_trace',return_value=dict(status='ok',significance=20.,center=12.)), \
                 patch('nirspec_ninja.fixed_slit.source_cal._brightness',return_value=(1.,.1)), \
                 patch('nirspec_ninja.fixed_slit.source_cal.extract_source_s2d',return_value=dict(status='ok')) as extract, \
                 patch('jwst.outlier_detection.spec.detect_outliers',side_effect=AssertionError('Generic rejection must stay off')) as reject, \
                 patch('jwst.outlier_detection.utils.flag_crs_in_models_with_resampling',side_effect=AssertionError('Reference rejection must stay off')) as reference_reject:
                result=extract_source_cal(cal,Path(tmp)/'out',reference=(0.,0.))
                reject.assert_not_called()
                reference_reject.assert_not_called()
            self.assertEqual(groups,[[0,1,2],[3,4,5]])
            self.assertFalse(extract.call_args.kwargs['mask_nod_artifacts'])
            self.assertEqual(sum(r['selected'] for r in result['groups']),1)
            for group in result['groups']:
                self.assertEqual(fits.getheader(group['fits'])['SRCREJ'],'CALV2')
                self.assertEqual(fits.getheader(group['fits'])['S_OUTLIR'],'SKIPPED')

if __name__=='__main__':unittest.main()
