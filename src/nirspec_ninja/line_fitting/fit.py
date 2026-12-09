"""Optimization, conditional bootstrap errors, and approximate profile limits."""
from dataclasses import dataclass, field
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from .profiles import FLUX_UNIT, FWHM_SIGMA, response_kernel

@dataclass
class FitResult:
    model: object
    optimization: object
    samples: np.ndarray
    noise_rho: float
    upper_limits: dict = field(default_factory=dict)
    metadata: dict = field(default_factory=dict)

    @property
    def parameters(self):return self.optimization.x
    def centers(self,line):
        m=self.model;n=self.parameters[m.off:];shape=m.shape_values(n)
        cen=np.asarray(line.wavelengths_um)*(1+m.config.redshift+n[0] if line.frame=='rest' else 1.)
        if line.center_parameter:cen=np.array([shape[line.center_parameter]])
        if line.frame=='rest':cen+=m.group_offsets(n)[line.group]*np.interp(cen,m.x,m.edges[:,1]-m.edges[:,0])
        return cen
    def flux_table(self):
        m=self.model;p=self.parameters;_,coverage=m.design(p[m.off:]);rows=[]
        for j,line in enumerate(m.lines):
            samples=self.samples[:,m.nc+j] if len(self.samples) else np.array([])
            sd=float(np.std(samples,ddof=1)) if len(samples)>1 else np.nan
            quant=np.quantile(samples,[.16,.84,.95]) if len(samples) else np.full(3,np.nan)
            centers=self.centers(line)
            rows.append(dict(feature=line.name,label=line.label or line.name,
                rest_wavelengths_um=';'.join(map(str,line.wavelengths_um)),
                modeled_observed_um=';'.join(f'{c:.7f}' for c in centers),sort_wavelength_um=float(min(centers)),
                frame=line.frame,flux_cgs=float(p[m.nc+j]*FLUX_UNIT),bootstrap_sd_cgs=sd*FLUX_UNIT,
                bootstrap_q16_cgs=quant[0]*FLUX_UNIT,bootstrap_q84_cgs=quant[1]*FLUX_UNIT,
                bootstrap_q95_cgs=quant[2]*FLUX_UNIT,covered_fraction=coverage[j],
                conditional_approx95_upper_limit_cgs=self.upper_limits.get(line.name,np.nan),
                notes=line.notes or 'Total integrated flux of listed component(s).'))
        return pd.DataFrame(rows).sort_values('sort_wavelength_um',kind='stable').reset_index(drop=True)
    def write(self,output):
        """Update fixed filenames in the selected output directory."""
        output=Path(output);output.mkdir(parents=True,exist_ok=True)
        m=self.model;p=self.parameters;design,_=m.design(p[m.off:]);model=m.predict(p)
        self.flux_table().to_csv(output/'line_measurements.csv',index=False)
        pd.DataFrame(dict(wave_um=m.x,bin_lo_um=m.edges[:,0],bin_hi_um=m.edges[:,1],fnu_ujy=m.f,
            error_ujy=m.e,used=m.good,continuum_ujy=m.B@p[:m.nc],line_model_ujy=design@p[m.nc:m.off],
            foreground_ujy=sum((design[:,j]*p[m.nc+j] for j,l in enumerate(m.lines) if l.frame=='observed'),np.zeros_like(m.x)),
            model_ujy=model,residual_sigma=(m.f-model)/m.e)).to_csv(output/'model.csv',index=False)
        np.savez_compressed(output/'fit_parameters.npz',best=p,samples=self.samples,
                            parameter_names=np.asarray(m.parameter_names))
        if len(self.samples)>1:
            cov=np.atleast_2d(np.cov(self.samples[:,m.nc:m.off].T))*FLUX_UNIT**2
            pd.DataFrame(cov,index=[l.name for l in m.lines],columns=[l.name for l in m.lines]).to_csv(output/'flux_covariance.csv')
        else:(output/'flux_covariance.csv').unlink(missing_ok=True)
        summary=dict(redshift=float(m.config.redshift+p[m.off]),success=bool(self.optimization.success),
            bootstrap_replicates=len(self.samples),noise_rho=self.noise_rho,flux_unit='erg s^-1 cm^-2',
            input_flux_unit='microJy',line_flux_constraint='nonnegative for every source and foreground feature',
            LSF_scale=float(p[m.off+m.width_index]),anchor_group=m.anchor_group,
            parameters=dict(zip(m.parameter_names,p.tolist())),
            intervals='Conditional parametric bootstrap estimator distributions, not posterior credible intervals.',
            upper_limits='Approximate conditional 2.71 robust-profile threshold; not calibrated for boundaries or robust likelihood.',
            limitations=['Full resampling covariance is not supplied; AR1 is an optional approximation.',
                        'Continuum, source geometry and response-model assumptions affect fluxes.',
                        'Blended component estimates may depend strongly on bounds and ratios.'],metadata=self.metadata)
        (output/'fit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
        return output

def estimate_noise_rho(model,parameters):
    """Continuum-sideband AR1 estimate, retaining supplied marginal ERR values."""
    residual=(model.f-model.predict(parameters))/model.e
    side=model.good&(np.abs(residual)<3)
    n=parameters[model.off:];shape=model.shape_values(n)
    for line in model.lines:
        for rest in line.wavelengths_um:
            center=shape.get(line.center_parameter,rest*(1+model.config.redshift+n[0]) if line.frame=='rest' else rest)
            kernel=response_kernel(model.response,center,n[model.width_index],line.illumination)
            sigma=np.sqrt(kernel[0]**2+np.sum(kernel[2]*(kernel[1]-np.sum(kernel[2]*kernel[1]))**2))
            half=2*sigma*FWHM_SIGMA
            if line.profile=='drude':half=max(half,5*shape.get(line.width_parameter,line.width_um))
            side&=np.abs(model.x-center)>half
    pairs=side[:-1]&side[1:]
    if pairs.sum()<20:return 0.
    rho=np.corrcoef(residual[:-1][pairs],residual[1:][pairs])[0,1]
    return float(np.clip(rho,0,.6)) if np.isfinite(rho) else 0.

def conditional_upper_limit(model,optimization,index,scale):
    """Approximate nonnegative profile limit; all other parameters refitted."""
    p=optimization.x;free=np.arange(len(p))!=index;base=2*optimization.cost
    def cost(value):
        def expand(q):
            v=p.copy();v[free]=q;v[index]=value;return v
        r=least_squares(lambda q:model.residual(expand(q),model.f),p[free],
            jac=lambda q:model.jacobian(expand(q),model.f)[:,free],
            bounds=(model.lo[free],model.hi[free]),loss=model.loss_function(),
            f_scale=model.config.robust_scale,x_scale='jac',max_nfev=120)
        if not r.success:return np.nan
        return 2*r.cost-base
    upper=min(p[index]+max(4*scale,.3),model.hi[index]-1e-8)
    for _ in range(5):
        values=np.linspace(p[index],upper,9);deviance=np.array([cost(v) for v in values])
        if np.isfinite(deviance).all() and deviance[-1]>=2.71:
            return float(np.interp(2.71,np.maximum.accumulate(deviance),values)*FLUX_UNIT)
        if upper>=model.hi[index]-1e-8:break
        upper=min(p[index]+2*(upper-p[index]),model.hi[index]-1e-8)
    return np.nan

def fit_spectrum(model,*,bootstrap=100,seed=501524,noise_rho='estimate',
                 response_sampler=None,upper_limits=False,progress=None,max_nfev=240,start=None):
    """Fit a LineFitter and simulate/refit uncertainty realizations.

    Optional response_sampler(rng, nominal_response) supplies independent source
    size/calibration realizations. By default uncertainties are conditional on
    the supplied response and any Gaussian nuisance regularization. This is not
    Bayesian posterior sampling. No input spectrum is modified.
    """
    if bootstrap<0 or bootstrap==1:raise ValueError('Use zero or at least two bootstrap draws')
    best=model.fit(max_nfev=max_nfev,start=start)
    if not best.success:raise RuntimeError(f'Fit did not converge: {best.message}')
    rho=estimate_noise_rho(model,best.x) if noise_rho=='estimate' else float(noise_rho)
    if not np.isfinite(rho) or abs(rho)>=1:raise ValueError('Noise correlation must be between -1 and 1')
    rng=np.random.default_rng(seed);samples=[];truth=model.predict(best.x);nominal=model.response
    try:
        for i in range(bootstrap):
            noise=rng.normal(size=len(model.x))
            for k in range(1,len(noise)):noise[k]=rho*noise[k-1]+np.sqrt(1-rho*rho)*noise[k]
            model.response=response_sampler(rng,nominal) if response_sampler else nominal
            result=model.fit(truth+noise*model.e,start=best.x,max_nfev=120)
            if not result.success:result=model.fit(truth+noise*model.e,start=result.x,max_nfev=300)
            if not result.success:raise RuntimeError(f'Bootstrap fit {i+1} did not converge')
            samples.append(result.x)
            if progress:progress(i+1,bootstrap)
    finally:model.response=nominal
    array=np.asarray(samples) if samples else np.empty((0,len(best.x)))
    result=FitResult(model,best,array,rho,metadata=dict(seed=seed,response_resampled=response_sampler is not None))
    if upper_limits:
        for j,line in enumerate(model.lines):
            index=model.nc+j;sd=np.std(array[:,index],ddof=1) if len(array)>1 else max(best.x[index],.1)
            if not len(array) or best.x[index]/max(sd,1e-12)<3:
                result.upper_limits[line.name]=conditional_upper_limit(model,best,index,sd)
    return result
