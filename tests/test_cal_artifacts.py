"""CAL detector safety: sky alignment, transient specificity and shared errors."""
from types import SimpleNamespace
import unittest
import warnings
import numpy as np
from nirspec_ninja.fixed_slit.cal_artifacts import (
    detect_cal_artifacts, apply_cal_artifacts, json_safe)


class ShiftWCS:
    def __init__(self, shift): self.shift = shift
    def __call__(self, x, y): return np.asarray(x), np.asarray(y)+self.shift, .6+np.asarray(x)*.01
    def invert(self, x, y, wavelength): return np.asarray(x), np.asarray(y)-self.shift


def models(repeats=1):
    rng = np.random.default_rng(42)
    result = []
    for n, shift in enumerate([-5., 0., 5.]):
        for r in range(repeats):
            a = SimpleNamespace(data=1.+rng.normal(0,.01,(40,70)), err=np.full((40,70),.01),
                dq=np.zeros((40,70),np.uint32), var_flat=np.full((40,70),1.e-6),
                xstart=1, ystart=1, name='S200A1')
            a.meta = SimpleNamespace(filename=f'nod{n}_exposure{r}_cal.fits',
                dither=SimpleNamespace(position_number=n+1), wcs=ShiftWCS(shift),
                instrument=SimpleNamespace(detector='NRS1',grating='PRISM',filter='CLEAR'),
                bunit_data='MJy/sr')
            result.append(a)
    return result


class CALArtifactTests(unittest.TestCase):
    def test_single_exposure_defect_does_not_mask_other_exposures(self):
        a=models();a[0].data[20,35]+=.3
        before=[m.data.copy() for m in a]
        flags,_=detect_cal_artifacts(a)
        self.assertEqual([bool(f[20,35]) for f in flags],[True,False,False])
        report=apply_cal_artifacts(a)
        self.assertEqual(report['status'],'complete')
        self.assertTrue(a[0].dq[20,35]&1)
        self.assertFalse(a[1].dq[20,35]&1)
        for m,b in zip(a,before): np.testing.assert_array_equal(m.data,b)

    def test_broad_sky_line_moves_with_wcs_and_is_retained(self):
        a=models();Y,X=np.mgrid[:40,:70]
        for m in a:
            m.data += np.exp(-.5*((X-35)/.85)**2-.5*((Y+m.meta.wcs.shift-20)/6.8)**2)
        flags,_=detect_cal_artifacts(a)
        for m,f in zip(a,flags):
            core=np.exp(-.5*((X-35)/.85)**2-.5*((Y+m.meta.wcs.shift-20)/6.8)**2)>.05
            self.assertFalse(np.any(f&core))

    def test_repeated_flags_and_shared_uncertainty_floor(self):
        a=models(4)
        for m in a:m.data[20,35]+=.1
        flags,report=detect_cal_artifacts(a)
        self.assertTrue(all(f[20,35] for f in flags))
        c=next(c for c in report['candidates'] if c['detector']==[36,21])
        for error,floor,n in zip(c['nod_group_uncertainty'],c['nod_group_shared_floor'],c['nod_group_effective_repeats']):
            self.assertGreaterEqual(error,floor)
            self.assertLessEqual(n,4)
        with self.assertRaisesRegex(ValueError,'duplicated'):
            detect_cal_artifacts([a[0],a[0],a[4]])

    def test_unsupported_nods_are_explicit_and_do_not_change_dq(self):
        a=models()[:2]
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            report=apply_cal_artifacts(a)
        self.assertEqual(caught, [])
        self.assertEqual(report['status'],'skipped')
        self.assertTrue(all(not m.dq.any() for m in a))
        self.assertEqual(apply_cal_artifacts(a,False)['status'],'disabled')

    def test_mixed_configuration_rejected_and_json_is_strict(self):
        a=models();a[0].meta.instrument.detector='NRS2'
        with self.assertRaisesRegex(ValueError,'configuration'):
            apply_cal_artifacts(a)
        self.assertEqual(json_safe(dict(a=np.nan,b=np.array([np.inf,2.]),n=np.int64(3))),
                         dict(a=None,b=[None,2.],n=3))

if __name__=='__main__':unittest.main()
