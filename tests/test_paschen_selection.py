"""Guard the restarted sample against inherited cuts and threshold rounding."""
from pathlib import Path
import json,sys
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from restart_paschen_sample import qualifying_paschen,summarize


def test_paschen_selection_is_strict_and_needs_only_one_feature():
    table=pd.DataFrame(dict(feature=['Pabeta','Paalpha','Hbeta','Pagamma','Padelta'],
        flux_cgs=[5.,5.0001,100.,6.,6.],bootstrap_sd_cgs=[1.,1.,1.,1.,0.],
        covered_fraction=[1.,.8,1.,.79,1.]))
    assert qualifying_paschen(table)==['Paalpha']
    assert qualifying_paschen(table.iloc[[1]])==['Paalpha']


def test_summary_distinguishes_selection_and_measurement_thresholds(tmp_path):
    root=tmp_path/'reddy_figure20/attenuation_snr3';root.mkdir(parents=True)
    pd.DataFrame(dict(source=['a','a','a','b','b'],
        feature=['Paalpha','Pabeta','Hbeta','Pabeta','Halpha_NII_total'],
        snr=[6.,5.,3.2,7.,2.],covered_fraction=[1.]*5)).to_csv(root/'hydrogen_lines.csv',index=False)
    (tmp_path/'manifest.json').write_text(json.dumps({'sources':[{'source':'a'},{'source':'b'}]}))
    rows={r['threshold']:r for r in summarize(tmp_path)}
    assert rows['SNR>=3']['at_least_two_paschen']==1
    assert rows['SNR>=3']['two_paschen_one_balmer']==1
    assert rows['SNR>5']['at_least_two_paschen']==0
    assert rows['SNR>5']['at_least_one_paschen']==2
