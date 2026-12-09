"""Instrument-independent numerical recovery, units, constraints and CLI tests."""
import unittest,tempfile,subprocess,sys,os,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting import Line,FitConfig,LineFitter,GaussianResponse,Spectrum,fit_spectrum
from nirspec_ninja.line_fitting.profiles import gaussian_probability,probability_to_ujy,C_UM_S

ROOT=Path(__file__).resolve().parents[1]

def setup_model(lines=None):
    edges=np.linspace(1.02,1.36,241);x=(edges[1:]+edges[:-1])/2
    bins=np.column_stack([edges[:-1],edges[1:]])
    lines=lines or [Line('blend',(.64,.66),(1.,3.),group='optical',label='Test doublet')]
    config=FitConfig(redshift=.8,continuum_knots_um=np.linspace(x.min(),x.max(),5),anchor_group=next((l.group for l in lines if l.frame=='rest'),None),
                     lsf_bounds=(1-1e-7,1+1e-7))
    return LineFitter(x,bins,np.full(len(x),.2),np.full(len(x),.004),np.ones(len(x),bool),
                     lines=lines,response=GaussianResponse(200.),config=config)

class FittingTests(unittest.TestCase):
    def test_native_bin_integrated_flux_is_conserved(self):
        for count in [40,400]:
            edges=np.geomspace(1.,2.,count+1);bins=np.column_stack([edges[:-1],edges[1:]])
            prob=gaussian_probability(bins,1.4,GaussianResponse(100.).kernel(1.4))
            fnu=probability_to_ujy(bins,prob)*2.5
            delta_nu=C_UM_S*(1/bins[:,0]-1/bins[:,1])
            self.assertAlmostEqual(float(np.sum(fnu*1e-29*delta_nu)/1e-17),2.5,places=12)

    def test_recover_blend_flux_and_nonnegative_bootstrap(self):
        model=setup_model();truth=np.r_[np.full(model.nc,.2),2.5,model.nonlin0]
        rng=np.random.default_rng(9);model.f=model.predict(truth)+rng.normal(size=len(model.x))*model.e
        result=fit_spectrum(model,bootstrap=20,seed=13,noise_rho=0.)
        self.assertLess(abs(result.parameters[model.nc]-2.5),.12)
        self.assertTrue((result.samples[:,model.nc:model.off]>=0).all())
        self.assertTrue((model.lo[model.nc:model.off]==0).all())
        self.assertGreater(result.flux_table().bootstrap_sd_cgs.iloc[0],0)

    def test_foreground_is_observed_frame_and_cannot_cancel_emission(self):
        lines=[Line('foreground',(1.0833,),group=-1,frame='observed',label='Foreground')]
        model=setup_model(lines);design,_=model.design(model.nonlin0)
        self.assertLess(abs(model.x[np.argmax(design[:,0])]-1.0833),.002)
        model.f=np.full(len(model.x),.2)-.2*design[:,0]
        result=model.fit(max_nfev=240)
        self.assertTrue(result.success)
        self.assertGreaterEqual(result.x[model.nc],0.)
        self.assertLess(result.x[model.nc],1e-3)

    def test_missing_flux_bins_do_not_widen_neighbors(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'s.csv'
            path.write_text('##BUNIT Jy\nwave,fnu,fnu_err\n1.0,1e-6,1e-7\n1.1,,1e-7\n1.2,1e-6,1e-7\n')
            spectrum=Spectrum.from_csv(path)
            np.testing.assert_allclose(spectrum.edges_um[:,1]-spectrum.edges_um[:,0],.1)
            np.testing.assert_array_equal(spectrum.usable,[True,False,True])
            np.testing.assert_allclose(spectrum.flux_ujy[[0,2]],1.)

    def test_core_import_has_no_instrument_or_fixed_slit_dependency(self):
        code='import sys; import nirspec_ninja.line_fitting; assert not any(x.startswith(("nirspec_ninja.fixed_slit", "nirspec_ninja.nirspec_instrument")) for x in sys.modules)'
        subprocess.run([sys.executable,'-c',code],check=True,cwd=ROOT)

    def test_cli_and_report_refresh(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp);model=setup_model([Line('Halpha',(.656461,),group=2)])
            truth=np.r_[np.full(model.nc,.2),2.5,model.nonlin0]
            data=path/'spectrum.csv'
            pd.DataFrame(dict(wave=model.x,fnu=model.predict(truth),fnu_err=model.e)).to_csv(data,index=False)
            out=path/'results'
            cmd=[sys.executable,str(ROOT/'scripts/fit_prism_lines.py')]
            subprocess.run(cmd+[str(data),'--flux-unit','uJy','--redshift','.8','--resolving-power','200','--bootstrap','0','--output',str(out)],check=True,cwd=ROOT,capture_output=True,text=True)
            saved=hashlib.sha256((out/'fit_parameters.npz').read_bytes()).hexdigest()
            subprocess.run(cmd+['--refresh','--output',str(out)],check=True,cwd=ROOT,capture_output=True,text=True)
            self.assertEqual(saved,hashlib.sha256((out/'fit_parameters.npz').read_bytes()).hexdigest())
            text=(out/'REPORT.md').read_text();self.assertEqual(sum(x.startswith('|---') for x in text.splitlines()),1)
            table=pd.read_csv(out/'line_measurements.csv');self.assertTrue(table.sort_wavelength_um.is_monotonic_increasing)
            self.assertTrue((table.flux_cgs>=0).all());self.assertTrue((out/'fit_overview.png').exists())

if __name__=='__main__':unittest.main()
