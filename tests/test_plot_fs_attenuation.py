"""The extinction ranking must follow continuum light, not raw coefficients."""
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd


def test_attenuation_uses_integrated_light(tmp_path):
    spec=importlib.util.spec_from_file_location('fs_plot',Path(__file__).parents[1]/'scripts/experimental/source_analysis/plot_good_fs_spectra.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    low=tmp_path/'low.dat';high=tmp_path/'high.dat'
    wave=np.linspace(1000,60000,40)
    np.savetxt(low,np.column_stack((wave,np.ones_like(wave))),header='Av = 0.0')
    np.savetxt(high,np.column_stack((wave,np.ones_like(wave)*100)),header='Av = 3.0')
    diagnostic={'fits':{'Galaxy':{'best':{'z':1.,'templates':[str(low),str(high),'line OIII'],
                                          'coefficients':[10.,1.,999.]}}}}
    table=pd.DataFrame({'wave':[1.,2.,3.],'Galaxy_used':[True,True,True]})
    result=module.leading_continuum_attenuation(diagnostic,table)
    assert result['leading_continuum_av_mag']==3.
    assert np.isclose(result['leading_continuum_fraction'],100/110)
