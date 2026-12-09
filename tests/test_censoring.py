"""Profile limits must recover analytic Gaussian cases and include red errors."""
from types import SimpleNamespace
import numpy as np
from scipy.optimize import OptimizeResult
from nirspec_ninja.line_fitting.censoring import ProfileCalculator


class GaussianFluxModel:
    def __init__(self,flux,sd):
        self.f=np.asarray(flux,float);self.sd=np.asarray(sd,float)
        self.lo=np.zeros(len(flux));self.hi=np.full(len(flux),100.)
        self.config=SimpleNamespace(robust_scale=1.)
    def residual(self,p,y):return (p-y)/self.sd
    def jacobian(self,p,y):return np.diag(1/self.sd)
    def loss_function(self):return 'linear'


def test_three_sigma_flux_upper():
    m=GaussianFluxModel([2.,5.],[.5,1.])
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.))
    result=p.flux_upper(0,.5)
    assert result['status']=='ok'
    np.testing.assert_allclose(result['upper_1e17'],3.5,rtol=1e-5)


def test_negative_noise_at_nonnegative_flux_boundary():
    m=GaussianFluxModel([-1.,5.],[1.,1.])
    p=ProfileCalculator(m,OptimizeResult(x=np.array([0.,5.]),cost=.5))
    result=p.flux_upper(0,1.)
    assert result['status']=='ok'
    np.testing.assert_allclose(result['upper_1e17'],-1+np.sqrt(10),rtol=1e-5)


def test_attenuation_lower_profiles_both_fluxes():
    m=GaussianFluxModel([10.,0.],[1.,1.])
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.))
    delta=1/(.4*np.log(10))
    result=p.av_lower(0,1,1.,delta)
    assert result['status']=='ok'
    # Minimum chi2 at ratio R is 100/(1+R**2). Set it to 9.
    expected=np.log(np.sqrt(100/9-1))
    np.testing.assert_allclose(result['lower_Av'],expected,rtol=1e-4)
    assert result['lower_Av']<np.log(10/3)  # Red flux is not treated as exact.


def test_warm_start_retry_preserves_analytic_limits():
    m=GaussianFluxModel([10.,0.],[1.,1.])
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.),multistart=True)
    upper=p.flux_upper(1,1.)
    np.testing.assert_allclose(upper['upper_1e17'],3.,rtol=1e-5)
    lower=p.av_lower(0,1,1.,1/(.4*np.log(10)))
    np.testing.assert_allclose(lower['lower_Av'],np.log(np.sqrt(100/9-1)),rtol=1e-4)


def test_deblended_halpha_is_not_a_blend_total_limit():
    m=GaussianFluxModel([2.,.2],[.5,.1]);m.hi[1]=.8
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.))
    isolated=p.flux_upper(0,.5,fraction_index=1)
    blend=p.flux_upper(0,.5)
    assert isolated['status']==blend['status']=='ok'
    assert isolated['upper_1e17']<blend['upper_1e17']


def test_prior_bound_is_not_reported_as_a_confidence_limit():
    m=GaussianFluxModel([99.,5.],[1.,1.])
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.))
    result=p.flux_upper(0,1.)
    assert result['status']=='prior_limited'
    assert result['upper_1e17'] is None


def test_ratio_profile_propagates_blend_fraction_and_preserves_flux_bounds():
    from scipy.optimize import least_squares
    m=GaussianFluxModel([10.,2.,.2],[1.,.4,.1]);m.hi[2]=.8
    p=ProfileCalculator(m,OptimizeResult(x=m.f,cost=0.))
    for ratio in [.05,5.]:
        def residual(q):
            weight=1-q[1]
            maximum=min(100.,100.*ratio*weight)
            red=q[0]*maximum
            return m.residual(np.array([red,red/(ratio*weight),q[1]]),m.f)
        independent=least_squares(residual,[.1,.2],bounds=([0.,0.],[1.,.8]),
                                  ftol=1e-11,xtol=1e-11,gtol=1e-11)
        profiled=p.av_profile(0,1,0.,ratio,1.,fraction_index=2)
        np.testing.assert_allclose(profiled,2*independent.cost,rtol=1e-6,atol=1e-6)
