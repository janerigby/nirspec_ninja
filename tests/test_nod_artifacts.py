"""Repeated detector spikes are removed; isolated source lines survive."""
import json,tempfile,unittest
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from nirspec_ninja.fixed_slit.nod_artifacts import find_nod_artifacts
from nirspec_ninja.fixed_slit.source_extraction import extract_source_s2d
from tests.test_source_extraction import SourceExtractionTests

class NodArtifactTests(unittest.TestCase):
    def arrays(self):
        y=np.arange(40)[:,None];x=np.arange(50)[None,:]
        data=np.broadcast_to(2+5*np.exp(-.5*((y-20)/1.2)**2),(40,50)).copy()
        wave=np.broadcast_to(np.linspace(.7,5.2,50),(40,50)).copy()
        return data,np.ones_like(data),wave

    def test_repeated_compact_spots_and_padding(self):
        data,error,wave=self.arrays()
        for y in [10,15,20]:data[y:y+2,12:14]+=100
        mask,r=find_nod_artifacts(data,error,wave,[0,.525,1.05])
        self.assertEqual(len(r['groups']),1)
        self.assertEqual(r['groups'][0]['copies'],3)
        self.assertTrue(mask[9:13,11:15].all())
        self.assertFalse(mask[:,25].any())

    def test_isolated_real_line_and_extended_stripe_remain(self):
        data,error,wave=self.arrays()
        data[19:21,12:14]+=100
        data[:,30:32]+=100
        mask,r=find_nod_artifacts(data,error,wave,[0,.525,1.05])
        self.assertFalse(mask.any())

    def test_no_nod_metadata_is_unassessed(self):
        data,error,wave=self.arrays()
        mask,r=find_nod_artifacts(data,error,wave,[])
        self.assertEqual(r['status'],'unassessed')
        self.assertFalse(mask.any())

    def test_extraction_missing_bins_input_preservation_and_schema(self):
        helper=SourceExtractionTests()
        with tempfile.TemporaryDirectory() as tmp:
            path,_=helper.make_s2d(tmp)
            with fits.open(path,mode='update') as h:
                for y in [10,15,20]:h['SCI'].data[y:y+2,10:12]+=100
                h['SCI'].data[19:21,20:22]+=100
                h.append(fits.BinTableHDU.from_columns([fits.Column(name='YOFFSET',format='D',array=[0,.525,1.05])],name='HDRTAB'))
            before=path.read_bytes()
            result=extract_source_s2d(path,Path(tmp)/'out',trace=helper.trace(),flatness={'fractional_departure':.02})
            self.assertEqual(result['status'],'ok',result)
            frame=pd.read_csv(result['output'],comment='#')
            self.assertTrue(frame.fnu.iloc[9:13].isna().all())
            self.assertTrue(frame.fnu.iloc[20:22].notna().all())
            self.assertEqual(path.read_bytes(),before)
            self.assertEqual(len(json.loads(Path(result['nod_artifacts_output']).read_text())['groups']),1)

if __name__=='__main__':unittest.main()

class JointScoreTests(unittest.TestCase):
    def make_pattern(self, amplitudes=(6.,6.,6.)):
        data=np.zeros((45,60));error=np.ones_like(data)
        wave=np.broadcast_to(np.linspace(.7,5.2,60),data.shape).copy()
        for y,amp in zip((12,17,22),amplitudes):
            data[y,25]+=amp;data[y+1,25]+=.4*amp
            data[y,26]+=.4*amp;data[y+1,26]+=.16*amp
        return data,error,wave

    def test_weak_three_copy_score_detects_below_old_threshold(self):
        data,error,wave=self.make_pattern()
        mask,r=find_nod_artifacts(data,error,wave,[0,.525,1.05])
        groups=[g for g in r['groups'] if g['method']=='three_copy_joint']
        self.assertEqual(len(groups),1)
        self.assertGreaterEqual(groups[0]['joint_score'],7.)
        self.assertTrue(mask[12,25] and mask[17,25] and mask[22,25])

    def test_missing_negative_unequal_and_wrong_spacing_do_not_mask(self):
        for amps in [(9.,0.,0.),(9.,9.,-9.),(100.,3.,3.)]:
            data,error,wave=self.make_pattern(amps)
            self.assertFalse(find_nod_artifacts(data,error,wave,[0,.525,1.05])[0].any(),amps)
        data,error,wave=self.make_pattern()
        self.assertFalse(find_nod_artifacts(data,error,wave,[0,.735,1.47])[0].any())

    def test_smooth_extended_line_not_three_knots(self):
        data,error,wave=self.make_pattern((0,0,0))
        data[:,25]+=30*np.exp(-.5*((np.arange(45)-20)/6.)**2)
        self.assertFalse(find_nod_artifacts(data,error,wave,[0,.525,1.05])[0].any())
