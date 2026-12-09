"""Joint continuum/emission model; no NIRSpec or fixed-slit dependencies."""
from dataclasses import dataclass, field
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares, lsq_linear
from .profiles import response_kernel, gaussian_probability, probability_to_ujy, drude_probability

@dataclass(frozen=True)
class ShapeParameter:
    name: str
    initial: float
    lower: float
    upper: float
    def __post_init__(self):
        if not (np.isfinite([self.initial,self.lower,self.upper]).all()
                and self.lower < self.upper and self.lower <= self.initial <= self.upper):
            raise ValueError(f'Invalid shape parameter {self.name}')

@dataclass(frozen=True)
class Line:
    """A fitted feature: its flux is the TOTAL of the listed components.

    ``frame='observed'`` defines foreground features without redshift. Ratio
    and fraction rules tie component fluxes without tying unrelated features.
    """
    name: str
    wavelengths_um: tuple
    weights: tuple = ()
    group: object = 0
    frame: str = 'rest'
    profile: str = 'gaussian'
    illumination: str = 'source'
    weight_parameter: str | None = None
    weight_mode: str = 'fixed'
    complement_index: int = 0
    center_parameter: str | None = None
    width_parameter: str | None = None
    width_um: float = .04
    asymmetry: float = .52
    label: str = ''
    notes: str = ''
    def __post_init__(self):
        wave = np.asarray(self.wavelengths_um, float)
        weights = np.asarray(self.weights or tuple(np.ones(len(wave))),float)
        if (not self.name or wave.ndim != 1 or not len(wave)
                or np.any(~np.isfinite(wave)) or np.any(wave <= 0)
                or weights.shape != wave.shape or np.any(~np.isfinite(weights))
                or np.any(weights < 0) or weights.sum() <= 0):
            raise ValueError(f'Invalid wavelengths or weights for {self.name}')
        if self.frame not in ('rest','observed') or self.profile not in ('gaussian','drude'):
            raise ValueError('Unsupported line frame or profile')
        if self.weight_mode not in ('fixed','ratio','fraction'):
            raise ValueError('Unsupported component-weight rule')
        if self.weight_mode == 'ratio' and len(wave) != 2:
            raise ValueError('Ratio weights require a doublet')
        if self.weight_mode != 'fixed' and not self.weight_parameter:
            raise ValueError('A fitted component ratio/fraction needs a parameter')
        if not 0 <= self.complement_index < len(wave):
            raise ValueError('Invalid complementary component index')
        if self.profile == 'drude' and len(wave) != 1:
            raise ValueError('A Drude feature needs one reference wavelength')

@dataclass
class FitConfig:
    redshift: float
    continuum_knots_um: object
    anchor_group: object = None
    redshift_half_range: float = .025
    wavelength_prior_bins: float = .25
    wavelength_bound_bins: float = 1.
    lsf_initial: float = 1.
    lsf_bounds: tuple = (.3,1.5)
    lsf_prior_sd: float | None = .3
    continuum_curvature_sd_ujy: float | None = None
    continuum_bounds_ujy: tuple = (-np.inf,np.inf)
    flux_upper_1e17: float = np.inf
    shape_parameters: tuple = ()
    robust_scale: float = 2.
    loss: str = 'soft_l1'
    drude_grid_um: tuple | None = None
    drude_normalization_bounds_um: tuple = (1e-6,100.)

class LineFitter:
    """Fit native-bin mean fnu (microJy) with nonnegative fluxes (1e-17 cgs).

    Parameter order: continuum knot values, feature-total fluxes, delta-z,
    offsets for non-anchor groups, LSF scale, configured shape parameters.
    The explicit order is available as ``parameter_names`` for saved samples.
    """
    def __init__(self, wave, edges, flux_ujy, error_ujy, usable, *, lines, response, config):
        self.x=np.asarray(wave,float);self.edges=np.asarray(edges,float)
        self.f=np.asarray(flux_ujy,float);self.e=np.asarray(error_ujy,float)
        self.good=np.asarray(usable,bool).copy();self.lines=tuple(lines)
        self.response=response;self.config=config
        if (self.x.ndim != 1 or len(self.x)<2 or self.edges.shape != (len(self.x),2)
                or self.f.shape != self.x.shape or self.e.shape != self.x.shape
                or self.good.shape != self.x.shape or not np.isfinite(self.x).all()
                or np.any(np.diff(self.x)<=0) or not np.isfinite(self.edges).all()
                or np.any(self.edges[:,0]<=0) or np.any(self.edges[:,1]<=self.edges[:,0])):
            raise ValueError('Expected increasing wavelengths and positive native bin edges')
        self.good &= np.isfinite(self.f)&np.isfinite(self.e)&(self.e>0)
        if not self.good.any() or not self.lines or len({l.name for l in self.lines})!=len(self.lines):
            raise ValueError('Require usable samples and uniquely named features')
        self.knots=np.asarray(config.continuum_knots_um,float)
        if (self.knots.ndim != 1 or len(self.knots)<3 or np.any(np.diff(self.knots)<=0)
                or not np.isfinite(self.knots).all()
                or self.knots[0]>self.x[self.good].min() or self.knots[-1]<self.x[self.good].max()):
            raise ValueError('At least three increasing continuum knots must cover usable data')
        self.B=CubicSpline(self.knots,np.eye(len(self.knots)),bc_type='natural')(self.x)
        self.nc=len(self.knots);self.nl=len(self.lines);self.off=self.nc+self.nl
        self.groups=list(dict.fromkeys(l.group for l in self.lines if l.frame=='rest'))
        anchor=config.anchor_group if config.anchor_group is not None else (self.groups[0] if self.groups else None)
        if anchor is not None and anchor not in self.groups:
            raise ValueError('Anchor group is not represented in the line list')
        self.anchor_group=anchor;self.free_groups=[g for g in self.groups if g!=anchor]
        self.width_index=1+len(self.free_groups);self.shape_start=self.width_index+1
        self.shape_names=[p.name for p in config.shape_parameters]
        if len(set(self.shape_names))!=len(self.shape_names):raise ValueError('Duplicate shape parameter')
        needed={p for l in self.lines for p in (l.weight_parameter,l.center_parameter,l.width_parameter) if p}
        if not needed<=set(self.shape_names):raise ValueError(f'Missing shape parameters: {needed-set(self.shape_names)}')
        self.nonlin0=np.r_[0.,np.zeros(len(self.free_groups)),config.lsf_initial,[p.initial for p in config.shape_parameters]]
        self.nonlo=np.r_[-config.redshift_half_range,np.full(len(self.free_groups),-config.wavelength_bound_bins),config.lsf_bounds[0],[p.lower for p in config.shape_parameters]]
        self.nonhi=np.r_[config.redshift_half_range,np.full(len(self.free_groups),config.wavelength_bound_bins),config.lsf_bounds[1],[p.upper for p in config.shape_parameters]]
        self.lo=np.r_[np.full(self.nc,config.continuum_bounds_ujy[0]),np.zeros(self.nl),self.nonlo]
        self.hi=np.r_[np.full(self.nc,config.continuum_bounds_ujy[1]),np.full(self.nl,config.flux_upper_1e17),self.nonhi]
        if (np.any(self.lo>=self.hi) or config.wavelength_prior_bins<=0
                or config.redshift_half_range<=0 or config.lsf_bounds[0]<=0
                or not np.isfinite(config.redshift) or config.robust_scale<=0
                or (config.lsf_prior_sd is not None and config.lsf_prior_sd<=0)
                or (config.continuum_curvature_sd_ujy is not None and config.continuum_curvature_sd_ujy<=0)):
            raise ValueError('Invalid fit bounds or regularization scales')
        self.parameter_names=([f'continuum_{w:g}' for w in self.knots]+[l.name for l in self.lines]
          +['delta_z']+[f'shift_{g}' for g in self.free_groups]+['LSF_scale']+self.shape_names)
        self.shift_prior=config.wavelength_prior_bins;self.loss=config.loss
        self.weight_overrides={};self.profile_options={};self.profile_cache={};self.pah_cache={}
        grid=config.drude_grid_um
        if grid is None:grid=(max(1e-5,float(self.edges[:,0].min())-1.),float(self.edges[:,1].max())+1.,.001)
        self.pah_grid=np.arange(*grid);self.pah_dx=float(grid[2])
        if self.pah_dx<=0 or len(self.pah_grid)<2:raise ValueError('Invalid profile integration grid')

    def profile(self,center,widthscale,illumination='source'):
        kernel=response_kernel(self.response,center,widthscale,illumination)
        key=(float(center),kernel[0],tuple(kernel[1]),tuple(kernel[2]))
        if key not in self.profile_cache:
            prob=gaussian_probability(self.edges,center,kernel)
            if len(self.profile_cache)>2048:self.profile_cache.clear()
            self.profile_cache[key]=(probability_to_ujy(self.edges,prob),prob)
        return self.profile_cache[key]

    def drude_profile(self,center,width,widthscale,illumination='source',asymmetry=.52):
        kernel=response_kernel(self.response,center,widthscale,illumination)
        key=(float(center),float(width),float(asymmetry),kernel[0],tuple(kernel[1]),tuple(kernel[2]),len(self.pah_grid),float(self.pah_grid[0]),self.pah_dx)
        if key not in self.pah_cache:
            prob=drude_probability(self.edges,center,width,asymmetry,self.pah_grid,kernel,self.config.drude_normalization_bounds_um)
            if len(self.pah_cache)>300:self.pah_cache.clear()
            self.pah_cache[key]=(probability_to_ujy(self.edges,prob),prob)
        return self.pah_cache[key]

    def shape_values(self,n):return dict(zip(self.shape_names,n[self.shape_start:]))
    def group_offsets(self,n):return {self.anchor_group:0.,**dict(zip(self.free_groups,n[1:self.width_index]))}
    def component_weights(self,line,shape):
        weights=np.array(self.weight_overrides.get(line.name,line.weights or tuple(np.ones(len(line.wavelengths_um)))),float)
        if line.weight_mode=='ratio':weights=np.array([1.,shape[line.weight_parameter]])
        elif line.weight_mode=='fraction':
            fraction=shape[line.weight_parameter];weights*=fraction;weights[line.complement_index]+=1-fraction
        if np.any(weights<0) or weights.sum()<=0:raise ValueError('Invalid component weights')
        return weights/weights.sum()

    def design(self,n):
        shape=self.shape_values(n);offsets=self.group_offsets(n);z=self.config.redshift+n[0]
        cols=[];coverage=[]
        for line in self.lines:
            weights=self.component_weights(line,shape);column=np.zeros_like(self.x);cover=0.
            for rest,weight in zip(line.wavelengths_um,weights):
                center=shape.get(line.center_parameter,rest*(1+z) if line.frame=='rest' else rest)
                if line.frame=='rest':center+=offsets[line.group]*np.interp(center,self.x,self.edges[:,1]-self.edges[:,0])
                if line.profile=='gaussian':pr,prob=self.profile(center,n[self.width_index],line.illumination)
                else:
                    options=self.profile_options.get(line.name,{})
                    pr,prob=self.drude_profile(center,shape.get(line.width_parameter,line.width_um),n[self.width_index],line.illumination,options.get('asymmetry',line.asymmetry))
                column+=weight*pr;cover+=weight*prob[self.good].sum()
            cols.append(column);coverage.append(cover)
        return np.column_stack(cols),np.asarray(coverage)

    def predict(self,p):
        lines,_=self.design(p[self.off:]);return self.B@p[:self.nc]+lines@p[self.nc:self.off]
    def _priors(self,p):
        n=p[self.off:];parts=[n[1:self.width_index]/self.shift_prior]
        if self.config.lsf_prior_sd is not None:parts.append(np.array([(n[self.width_index]-1)/self.config.lsf_prior_sd]))
        if self.config.continuum_curvature_sd_ujy is not None:parts.append(np.diff(p[:self.nc],n=2)/self.config.continuum_curvature_sd_ujy)
        return np.concatenate(parts)
    def residual(self,p,y):return np.r_[(self.predict(p)[self.good]-y[self.good])/self.e[self.good],self._priors(p)]
    def jacobian(self,p,y):
        lines,_=self.design(p[self.off:]);ng=int(self.good.sum());jac=np.zeros((ng+len(self._priors(p)),len(p)))
        jac[:ng,:self.nc]=self.B[self.good]/self.e[self.good,None]
        jac[:ng,self.nc:self.off]=lines[self.good]/self.e[self.good,None]
        base=self.predict(p)
        for j in range(len(self.nonlin0)):
            eps=1e-6 if j==0 else 1e-4
            index=self.off+j
            if p[index]+eps>self.hi[index]:
                forward=self.hi[index]-p[index];backward=p[index]-self.lo[index]
                eps=min(eps,forward) if forward>=backward else -min(eps,backward)
            q=p.copy();q[index]+=eps
            jac[:ng,self.off+j]=(self.predict(q)[self.good]-base[self.good])/eps/self.e[self.good]
        count=len(self.free_groups)
        jac[ng:ng+count,self.off+1:self.off+self.width_index]=np.eye(count)/self.shift_prior
        row=ng+count
        if self.config.lsf_prior_sd is not None:jac[row,self.off+self.width_index]=1/self.config.lsf_prior_sd;row+=1
        if self.config.continuum_curvature_sd_ujy is not None:jac[row:,:self.nc]=np.diff(np.eye(self.nc),n=2,axis=0)/self.config.continuum_curvature_sd_ujy
        return jac
    def loss_function(self):
        if self.loss=='linear':return 'linear'
        if self.loss!='soft_l1':raise ValueError('loss must be linear or soft_l1')
        ng=int(self.good.sum())
        def rho(z):
            root=np.sqrt(1+z);r=np.array([2*(root-1),1/root,-.5/root**3]);r[0,ng:]=z[ng:];r[1,ng:]=1.;r[2,ng:]=0.;return r
        return rho
    def fit(self,y=None,start=None,max_nfev=100):
        if y is None:y=self.f
        if start is None:
            # Seed fluxes at the supplied redshift before robust optimization.
            # Otherwise a bright narrow line can be mistaken for an outlier
            # while both its initial amplitude and continuum are far off.
            lines,_=self.design(self.nonlin0)
            matrix=np.column_stack([self.B,lines])[self.good]/self.e[self.good,None]
            values=y[self.good]/self.e[self.good]
            if self.config.continuum_curvature_sd_ujy is not None:
                smooth=np.column_stack([np.diff(np.eye(self.nc),n=2,axis=0),np.zeros((self.nc-2,self.nl))])/self.config.continuum_curvature_sd_ujy
                matrix=np.vstack([matrix,smooth]);values=np.r_[values,np.zeros(self.nc-2)]
            seed=lsq_linear(matrix,values,bounds=(self.lo[:self.off],self.hi[:self.off]),tol=1e-8,max_iter=200)
            start=np.r_[seed.x,self.nonlin0]

        start=np.maximum(self.lo+1e-9,np.minimum(self.hi-1e-9,start))
        return least_squares(self.residual,start,jac=self.jacobian,args=(y,),bounds=(self.lo,self.hi),loss=self.loss_function(),f_scale=self.config.robust_scale,x_scale='jac',max_nfev=max_nfev,ftol=3e-6,xtol=3e-6,gtol=3e-6)
