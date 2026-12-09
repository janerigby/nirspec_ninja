import numpy as np
from nirspec_ninja.fixed_slit.experimental.spectral_metrics import line_profile_ujy
from nirspec_ninja.fixed_slit.experimental.priority_ew import measure_priority_ew,HALPHA,COMPLEX


def spectrum():
    bounds=np.linspace(.7,1.6,451);wave=(bounds[:-1]+bounds[1:])/2;edges=np.column_stack((bounds[:-1],bounds[1:]))
    flux=np.ones_like(wave)
    for rest,amplitude in [(HALPHA,1.),(COMPLEX[0],1.),(COMPLEX[1],3/2.98),(COMPLEX[2],3.)]:
        center=rest*2;profile,_=line_profile_ujy(wave,edges,center,center/100);flux+=amplitude*profile
    return wave,flux*1e-6,np.full(len(wave),.01e-6),edges


def test_halpha_is_preferred_over_brighter_oiii_hbeta():
    w,f,e,edges=spectrum();result=measure_priority_ew(w,f,e,edges,np.ones(len(w),bool),np.full(len(w),100.),1.)
    assert result['best']['feature']=='Hα blend'
    np.testing.assert_allclose(result['best']['flux_cgs'],1e-17,rtol=.05)


def test_masked_halpha_falls_back_to_combined_oiii_hbeta():
    w,f,e,edges=spectrum();keep=abs(w-HALPHA*2)>.04
    result=measure_priority_ew(w,f,e,edges,keep,np.full(len(w),100.),1.)
    assert result['best']['feature']=='[O III]+Hβ'
    np.testing.assert_allclose(result['best']['flux_cgs'],(1+3+3/2.98)*1e-17,rtol=.05)
    assert len(result['best']['observed_wavelengths_um'])==3


def test_human_rejection_remains_unavailable():
    w,f,e,edges=spectrum();result=measure_priority_ew(w,f,e,edges,np.ones(len(w),bool),np.full(len(w),100.),1.,reject=True)
    assert result['status']=='human_rejected' and result['best'] is None
