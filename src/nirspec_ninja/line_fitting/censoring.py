"""Conditional spectral-profile limits, including deblended Halpha and Av.

Thresholds refer to the fitter's robust deviance, not calibrated Gaussian
coverage. Every profile refits the spectral nuisance parameters. Units of
line coefficients are 1e-17 erg/s/cm2, matching LineFitter.
"""
import numpy as np
from scipy.optimize import least_squares, brentq


class ProfileCalculator:
    def __init__(self, model, optimization, *, threshold=9.,multistart=False):
        self.model=model;self.best=optimization.x.copy()
        self.base_cost=float(optimization.cost);self.threshold=float(threshold)
        self.lowest_cost=self.base_cost
        self.lowest_parameters=self.best.copy()
        self.multistart=multistart
        self._warm={}

    def _solve(self, expand, transform, free, lo, hi, initial):
        m=self.model
        margin=np.minimum(1e-9,(hi-lo)/4)
        initial=np.clip(initial,lo+margin,hi-margin)
        def residual(q):return m.residual(expand(q),m.f)
        def jacobian(q):return transform(m.jacobian(expand(q),m.f),q)
        key=tuple(free)
        starts=[initial]
        if self.multistart:
            starts.extend(np.clip(q,lo+margin,hi-margin) for q in self._warm.get(key,[]))
        fits=[]
        for start in starts:
            fit=least_squares(residual,start,jac=jacobian,bounds=(lo,hi),
                loss=m.loss_function(),f_scale=m.config.robust_scale,x_scale='jac',
                ftol=1e-7,xtol=1e-7,gtol=1e-7,max_nfev=400)
            if not fit.success:
                fit=least_squares(residual,fit.x,jac=jacobian,bounds=(lo,hi),
                    loss=m.loss_function(),f_scale=m.config.robust_scale,x_scale='jac',
                    ftol=1e-7,xtol=1e-7,gtol=1e-7,max_nfev=1600)
            if fit.success:fits.append(fit)
        if not fits:raise RuntimeError('Constrained spectral profile did not converge')
        fit=min(fits,key=lambda r:r.cost)
        self._warm[key]=(self._warm.get(key,[])+[fit.x.copy()])[-2:]
        if fit.cost<self.lowest_cost:
            self.lowest_cost=float(fit.cost)
            self.lowest_parameters=expand(fit.x).copy()
        return float(2*(fit.cost-self.base_cost))

    def flux_profile(self,index,value,*,fraction_index=None):
        """Fix a line flux; for Halpha fix total*(1-NII_fraction), not the blend."""
        m=self.model;free=np.flatnonzero(np.arange(len(self.best))!=index)
        lo=m.lo[free].copy();hi=m.hi[free].copy();initial=self.best[free].copy()
        fraction_position=None
        if fraction_index is not None:
            fraction_position=int(np.flatnonzero(free==fraction_index)[0])
            hi[fraction_position]=min(hi[fraction_position],1-value/m.hi[index])
            if hi[fraction_position]<=lo[fraction_position]:
                raise ValueError('Halpha profile exceeds the total-feature flux bound')
        def expand(q):
            p=self.best.copy();p[free]=q
            weight=1-p[fraction_index] if fraction_index is not None else 1.
            p[index]=value/weight
            return p
        def transform(jac,q):
            result=jac[:,free].copy()
            if fraction_position is not None:
                weight=1-q[fraction_position]
                result[:,fraction_position]+=jac[:,index]*value/weight**2
            return result
        return self._solve(expand,transform,free,lo,hi,initial)

    def flux_upper(self,index,sd,*,fraction_index=None):
        trace=[]
        weight=1-self.best[fraction_index] if fraction_index is not None else 1.
        best=float(self.best[index]*weight)
        cap=self.model.hi[index]*(1-self.model.lo[fraction_index] if fraction_index is not None else 1.)
        cap=float(cap-1e-7)
        def objective(value):
            deviance=self.flux_profile(index,value,fraction_index=fraction_index)
            trace.append(dict(value=float(value),deviance=deviance))
            return deviance-self.threshold
        try:
            low=best
            if objective(low)>0:raise RuntimeError('Saved optimum lies outside its profile confidence set')
            step=max(3*float(sd),.01)
            high=min(best+step,cap)
            while objective(high)<0:
                if high>=cap:
                    return dict(status='prior_limited',upper_1e17=None,trace=trace)
                step*=2;high=min(best+step,cap)
            upper=brentq(objective,low,high,xtol=1e-6,rtol=1e-6)
            if abs(objective(upper))>.1:
                raise RuntimeError('Flux-profile threshold crossing is not numerically stable')
            return dict(status='ok',upper_1e17=float(upper),trace=trace)
        except (ValueError,RuntimeError) as exc:
            return dict(status='failed',upper_1e17=None,error=str(exc),trace=trace)

    def av_profile(self,red_index,blue_index,av,case_b_ratio,delta_extinction,*,fraction_index=None):
        """Fix Av via red/blue ratio; the red amplitude remains free.

        delta_extinction = A(blue)/Av - A(red)/Av. The ratio constraint uses
        isolated Halpha when fraction_index identifies its fitted NII fraction.
        A bounded fractional red-amplitude coordinate preserves both original
        feature-flux bounds even when Halpha's NII fraction varies.
        """
        m=self.model
        ratio=float(case_b_ratio*np.exp(np.clip(.4*np.log(10)*delta_extinction*av,-600,600)))
        free=np.flatnonzero(np.arange(len(self.best))!=blue_index)
        red_position=int(np.flatnonzero(free==red_index)[0])
        fraction_position=int(np.flatnonzero(free==fraction_index)[0]) if fraction_index is not None else None
        lo=m.lo[free].copy();hi=m.hi[free].copy()
        lo[red_position]=0.;hi[red_position]=1.
        def geometry(q):
            weight=1-q[fraction_position] if fraction_position is not None else 1.
            blue_cap=m.hi[blue_index]*ratio*weight
            red_limited=m.hi[red_index]<=blue_cap
            maximum=m.hi[red_index] if red_limited else blue_cap
            return weight,maximum,red_limited
        initial=self.best[free].copy()
        weight,maximum,_=geometry(initial)
        initial[red_position]=self.best[red_index]/maximum
        def expand(q):
            p=self.best.copy();p[free]=q
            weight,maximum,_=geometry(q)
            p[red_index]=q[red_position]*maximum
            p[blue_index]=p[red_index]/(ratio*weight)
            return p
        def transform(jac,q):
            result=jac[:,free].copy()
            weight,maximum,red_limited=geometry(q)
            result[:,red_position]=jac[:,red_index]*maximum+jac[:,blue_index]*maximum/(ratio*weight)
            if fraction_position is not None:
                if red_limited:
                    result[:,fraction_position]+=jac[:,blue_index]*q[red_position]*maximum/(ratio*weight**2)
                else:
                    result[:,fraction_position]-=jac[:,red_index]*q[red_position]*m.hi[blue_index]*ratio
            return result
        return self._solve(expand,transform,free,lo,hi,initial)

    def av_lower(self,red_index,blue_index,case_b_ratio,delta_extinction,*,fraction_index=None):
        trace=[]
        blue=self.best[blue_index]*(1-self.best[fraction_index] if fraction_index is not None else 1.)
        nominal=2.5*np.log10(max(self.best[red_index],1e-100)/max(blue,1e-100)/case_b_ratio)/delta_extinction
        def objective(av):
            deviance=self.av_profile(red_index,blue_index,av,case_b_ratio,delta_extinction,fraction_index=fraction_index)
            trace.append(dict(value=float(av),deviance=deviance))
            return deviance-self.threshold
        try:
            high=float(np.clip(nominal,-100,150))
            if objective(high)>0:raise RuntimeError('Nominal line ratio lies outside the profile confidence set')
            step=1.;low=max(-100.,high-step)
            while objective(low)<0:
                if low<=-100.:
                    return dict(status='unbounded',lower_Av=None,trace=trace)
                step*=2;low=max(-100.,high-step)
            lower=brentq(objective,low,high,xtol=1e-4,rtol=1e-5)
            if abs(objective(lower))>.1:
                raise RuntimeError('Attenuation-profile threshold crossing is not numerically stable')
            return dict(status='ok',lower_Av=float(lower),trace=trace)
        except (ValueError,RuntimeError) as exc:
            return dict(status='failed',lower_Av=None,error=str(exc),trace=trace)
