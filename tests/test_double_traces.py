"""Independent synthetic recovery of overlapping spatial sources and sky."""
import numpy as np
from nirspec_ninja.fixed_slit.experimental.double_traces import profiles,linear_fit,fit_geometry


def synthetic(two=True):
    wave=np.linspace(.8,5.2,180);rows=np.arange(40);geo=[15.,.12,20.,.07]
    p=profiles(rows,wave,geo);error=np.full((40,len(wave)),.003)
    amplitudes=np.array([.2+.02*wave,.06+.01*wave])
    sky=.1+.001*(rows[:,None]-20)+np.zeros((40,len(wave)))
    data=sky+p[0]*amplitudes[0]+(p[1]*amplitudes[1] if two else 0)
    data+=np.random.default_rng(114).normal(size=data.shape)*error
    good=np.ones(data.shape,bool);good[0:4]=False;good[-4:]=False
    return wave,geo,data,error,good,amplitudes


def test_joint_fit_recovers_two_spectra_and_background():
    wave,geo,data,error,good,truth=synthetic()
    fit=linear_fit(data,error,good,wave,geo)
    recovered=fit['coef'][:,2:].T
    sigma=np.sqrt(np.diagonal(fit['cov'][:,2:,2:],axis1=1,axis2=2)).T
    assert np.abs(np.mean((recovered-truth)/sigma))<.2
    assert np.mean(np.abs((recovered-truth)/sigma)<2)<1.
    assert np.mean(np.abs((recovered-truth)/sigma)<2)>.9
    assert np.median(np.abs(fit['coef'][:,0]-.0995))<.002


def test_geometry_recovers_a_distinct_secondary():
    wave,geo,data,error,good,_=synthetic()
    result=fit_geometry(data,error,wave,good,15.)
    assert result['candidate']
    assert abs(result['double_geometry'][0]-15)<.5
    assert abs(result['double_geometry'][2]-20)<.5


def test_single_gaussian_is_not_a_double_detection():
    wave,_,data,error,good,_=synthetic(False)
    assert not fit_geometry(data,error,wave,good,15.)['candidate']


def test_joint_three_source_fit_recovers_faint_third_and_covariance():
    wave=np.linspace(.8,5.2,180);rows=np.arange(44);geo=[27.,.65,23.,.14,12.,.12]
    p=profiles(rows,wave,geo);truth=np.array([.3+.01*wave,.035+.003*wave,.014+.002*wave])
    error=np.full((44,len(wave)),.002)
    data=.08+.001*(rows[:,None]-22)+sum(t*a for t,a in zip(p,truth))
    data+=np.random.default_rng(208).normal(size=data.shape)*error
    good=np.ones(data.shape,bool);good[:5]=False;good[-5:]=False
    fit=linear_fit(data,error,good,wave,geo)
    sigma=np.sqrt(np.diagonal(fit['cov'][:,2:,2:],axis1=1,axis2=2)).T
    residual=(fit['coef'][:,2:].T-truth)/sigma
    assert np.all(np.abs(np.mean(residual,axis=1))<.2)
    assert np.mean(np.abs(residual)<2)>.9
    assert np.all(np.linalg.eigvalsh(fit['cov'][fit['available']])>0)
    missing=linear_fit(data,error,good,wave,geo[:4])
    assert np.sum(missing['chi2']-fit['chi2'])>500
