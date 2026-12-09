"""Across-slit isolation, faint-group selection and CAL input safeguards."""
from contextlib import ExitStack
from pathlib import Path
import tempfile
import unittest
import numpy as np
from stdatamodels.jwst import datamodels
from nirspec_ninja.fixed_slit.source_cal import (
    footprint_geometry, group_transverse_positions, choose_bright_groups, _load_cal_models)


def polygon(x=0., y=0., angle=0., ra=53., dec=-27.):
    xy=np.array([[-.1,-1.6],[-.1,1.6],[.1,1.6],[.1,-1.6]])
    theta=np.deg2rad(angle);rotation=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
    xy=xy@rotation.T+[x,y]
    sky=xy/[3600*np.cos(np.deg2rad(dec)),3600]+[ra,dec]
    sky[:,0]%=360
    return 'POLYGON ICRS '+' '.join(f'{v:.12f}' for v in sky.ravel())


def record(group,brightness,error=.01,coverage='inside'):
    return dict(group=group,brightness=brightness,brightness_error=error,coverage=coverage)


class CalSourceTests(unittest.TestCase):
    def test_along_nods_do_not_split_transverse_groups(self):
        regions=[polygon(x,y,angle=0) for x in [-.8,0,.8] for y in [-.5,0,.5]]
        g=footprint_geometry(regions)
        groups=group_transverse_positions(g['centers'])
        self.assertEqual(sorted(map(len,groups)),[3,3,3])
        np.testing.assert_allclose(g['widths'],.2,atol=1e-6)
        for indices in groups:
            self.assertEqual(len(set(i//3 for i in indices)),1)

    def test_rotated_slit_and_ra_wrap(self):
        for ra in [53.,0.]:
            # Rotate the displacement as well as the slit.
            theta=np.deg2rad(38.)
            regions=[polygon(x*np.cos(theta),x*np.sin(theta),angle=38.,ra=ra) for x in [-.8,0,.8]]
            g=footprint_geometry(regions)
            self.assertAlmostEqual(np.ptp(g['centers']),1.6,places=5)
            np.testing.assert_allclose(g['widths'],.2,atol=1e-6)

    def test_chained_offsets_cannot_merge(self):
        groups=group_transverse_positions([0,.02,.04],.03)
        self.assertEqual(groups,[[0,1],[2]])
        for bad in [0,-1,np.nan]:
            with self.assertRaises(ValueError):group_transverse_positions([0],bad)

    def test_mixed_rolls_refuse_unsafe_grouping(self):
        with self.assertRaisesRegex(ValueError,'orientations'):
            footprint_geometry([polygon(),polygon(angle=1.)])

    def test_faint_groups_skipped_comparable_groups_separate(self):
        records=[record(1,1.),record(2,.05),record(3,.8),record(4,2.,coverage='edge')]
        best=choose_bright_groups(records,best_only=False)
        self.assertEqual(best,1)
        self.assertEqual([r['selected'] for r in records],[True,False,True,False])

    def test_uncertain_flux_difference_is_not_automatic_rejection(self):
        records=[record(1,1.,.2),record(2,.1,.2)]
        choose_bright_groups(records,best_only=False)
        self.assertTrue(records[1]['selected'])
        choose_bright_groups(records,best_only=True)
        self.assertFalse(records[1]['selected'])

    def test_default_extracts_only_brightest_eligible_position(self):
        records=[record(1,1.),record(2,.95),record(3,10.,coverage='outside')]
        self.assertEqual(choose_bright_groups(records),1)
        self.assertEqual([r['selected'] for r in records],[True,False,False])

    def test_original_cal_required(self):
        with ExitStack() as stack:
            with self.assertRaisesRegex(ValueError,'pre-Stage3'):
                _load_cal_models([Path('fake_crf.fits')],stack,None)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'sample_cal.fits'
            model=datamodels.SlitModel(data=np.ones((4,6),dtype=np.float32),dq=np.full((4,6),16,dtype=np.uint32))
            model.name='S200A2';model.meta.filename='sample_cal.fits';model.save(path);model.close()
            with ExitStack() as stack:
                with self.assertRaisesRegex(ValueError,'OUTLIER'):
                    _load_cal_models([path],stack,None)

    def test_source_hint_cannot_switch_to_a_brighter_neighbor(self):
        from nirspec_ninja.fixed_slit.spatial_diagnostics import diagnostic_trace
        from nirspec_ninja.subtract_background.fs_background import SlitPixels
        rows=np.arange(40)[:,None]
        data=np.broadcast_to(2.+5*np.exp(-.5*((rows-12)/1.5)**2)
                             +np.exp(-.5*((rows-26)/1.5)**2),(40,100)).copy()
        wave=np.broadcast_to(np.linspace(.6,5.3,100),data.shape).copy()
        pixels=SlitPixels('S200A2',data,wave,np.full_like(data,.03),None)
        free=diagnostic_trace(pixels,clip_nan=2)
        target=diagnostic_trace(pixels,clip_nan=2,center_hint=26.)
        self.assertLess(abs(free['center']-12),2.)
        self.assertLessEqual(abs(target['center']-26),2.)

    def test_multislit_parent_metadata_and_duplicate_safeguard(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'sample_cal.fits';model=datamodels.MultiSlitModel()
            model.meta.instrument.name='NIRSPEC';model.meta.instrument.detector='NRS1'
            model.meta.instrument.grating='PRISM';model.meta.instrument.filter='CLEAR'
            model.meta.filename=path.name
            slit=datamodels.SlitModel(data=np.ones((4,6),dtype=np.float32),dq=np.zeros((4,6),dtype=np.uint32));slit.name='S200A2'
            model.slits.append(slit);model.save(path);model.close()
            with ExitStack() as stack:
                models,origins=_load_cal_models([path],stack,'S200A2')
                self.assertEqual(models[0].meta.instrument.grating,'PRISM')
                self.assertEqual(origins[0]['exposure'],path.name)
            with ExitStack() as stack:
                with self.assertRaisesRegex(ValueError,'Duplicate'):
                    _load_cal_models([path,path],stack,'S200A2')

if __name__=='__main__':unittest.main()
