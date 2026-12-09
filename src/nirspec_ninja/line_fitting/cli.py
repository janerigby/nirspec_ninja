#!/usr/bin/env python3
"""Fit existing extracted 1D spectra; update reports in the selected directory."""
import argparse,copy,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting import Spectrum,LineFitter,GaussianResponse,load_lines,prism_config,covered_lines,fit_spectrum
from nirspec_ninja.line_fitting.report import write_report

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spectrum',type=Path,nargs='?')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--redshift',type=float)
    parser.add_argument('--slit',choices=['S200A1','S200A2','S200B1','S400A1','S1600A1'])
    parser.add_argument('--resolving-power',type=float,help='Use a generic Gaussian response at constant R instead of NIRSpec')
    parser.add_argument('--flux-unit',choices=['Jy','mJy','uJy'])
    parser.add_argument('--foreground',action='store_true',help='Include nonnegative observed-frame He I and 3.3 micron PAH nuisance emission')
    parser.add_argument('--line-catalog',type=Path)
    parser.add_argument('--spatial-widths',type=Path,help='CSV: wave_um,sigma_intrinsic_arcsec (intrinsic Gaussian sigma, not FWHM)')
    parser.add_argument('--spatial-likelihoods',type=Path,help='NPZ: sigma_grid,delta_chi2; resample external spatial likelihoods')
    parser.add_argument('--continuum-knots',help='Comma-separated observed micron knots')
    parser.add_argument('--point-calibration',choices=['msa_and_fs','slit'],default='msa_and_fs')
    parser.add_argument('--bootstrap',type=int,default=100)
    parser.add_argument('--seed',type=int,default=501524)
    parser.add_argument('--noise-rho',type=float,help='Fixed AR1 rho; otherwise estimate from sidebands')
    parser.add_argument('--upper-limits',action='store_true',help='Calculate approximate conditional profile limits for weak features (additional fitting)')
    parser.add_argument('--exclude',nargs=2,type=float,action='append',default=[],metavar=('LO','HI'))
    parser.add_argument('--refresh',action='store_true',help='Redraw saved results without a refit')
    args=parser.parse_args(argv)
    if args.refresh:
        print(write_report(args.output));return
    if args.spectrum is None or args.redshift is None:parser.error('spectrum and --redshift are required for fitting')
    if args.resolving_power is None and args.slit is None:parser.error('Specify --slit for PRISM or --resolving-power for another response')
    if args.resolving_power is not None and (args.spatial_widths or args.spatial_likelihoods):parser.error('Spatial calibration inputs require a NIRSpec slit response')
    if args.spatial_likelihoods and not args.spatial_widths:parser.error('--spatial-likelihoods requires --spatial-widths')
    spectrum=Spectrum.from_csv(args.spectrum,flux_unit=args.flux_unit,exclusions=args.exclude,
        wavelength_range=(.65,5.3) if args.resolving_power is None else None)
    sample_response=None
    if args.resolving_power is not None:response=GaussianResponse(args.resolving_power)
    else:
        from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse
        options={}
        if args.spatial_widths:
            spatial=pd.read_csv(args.spatial_widths);options=dict(size_wavelength_um=spatial.wave_um.to_numpy(),intrinsic_sigma_arcsec=spatial.sigma_intrinsic_arcsec.to_numpy(),illumination='extended')
        response=NIRSpecPrismResponse(args.slit,point_calibration=args.point_calibration,**options)
        if args.spatial_likelihoods:
            cache=np.load(args.spatial_likelihoods);grid=cache['sigma_grid'];delta=cache['delta_chi2']
            if delta.shape!=(len(response.size_wavelength_um),len(grid)) or np.any(~np.isfinite(delta)):parser.error('Spatial likelihood shape does not match spatial-width nodes')
            probabilities=np.exp(-.5*(delta-delta.min(axis=1)[:,None]));probabilities/=probabilities.sum(axis=1)[:,None]
            def sample_response(rng,nominal):
                sampled=copy.deepcopy(nominal);sampled.intrinsic_sigma_arcsec=np.array([rng.choice(grid,p=prob) for prob in probabilities]);return sampled
    lines,excluded=covered_lines(load_lines(args.line_catalog,foreground=args.foreground),spectrum.wavelength_um[spectrum.usable],args.redshift)
    if not lines:parser.error('No catalog features in the usable wavelength range')
    lo,hi=spectrum.wavelength_um[spectrum.usable][[0,-1]]
    if args.continuum_knots:knots=np.array([float(v) for v in args.continuum_knots.split(',')])
    else:
        default=prism_config(args.redshift).continuum_knots_um
        knots=np.unique(np.r_[lo,np.asarray(default)[(np.asarray(default)>lo)&(np.asarray(default)<hi)],hi])
        if len(knots)<3:knots=np.linspace(lo,hi,5)
    config=prism_config(args.redshift,knots=knots,lines=lines)
    model=LineFitter(spectrum.wavelength_um,spectrum.edges_um,spectrum.flux_ujy,spectrum.error_ujy,spectrum.usable,lines=lines,response=response,config=config)
    def progress(done,total):
        if done%20==0 or done==total:print(f'Bootstrap {done}/{total}',flush=True)
    result=fit_spectrum(model,bootstrap=args.bootstrap,seed=args.seed,noise_rho='estimate' if args.noise_rho is None else args.noise_rho,response_sampler=sample_response,upper_limits=args.upper_limits,progress=progress)
    inputs=[args.spectrum]+[p for p in [args.spatial_widths,args.spatial_likelihoods,args.line_catalog] if p]
    result.metadata.update(title=args.spectrum.stem,input_metadata=spectrum.metadata,excluded_features=excluded,
        input_sha256={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        response='constant Gaussian R' if args.resolving_power is not None else 'NIRSpec PRISM',
        slit=args.slit,point_calibration=args.point_calibration,spatial_extent_supplied=args.spatial_widths is not None,
        foreground=args.foreground,exclusions_um=args.exclude)
    result.write(args.output);print(write_report(args.output))

if __name__=='__main__':main()
