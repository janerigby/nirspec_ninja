"""Compare saved and alternative galaxy redshifts for human spectral review.

Writes separate exploratory diagnostics; never replaces the extraction or fit.
Continuum-only scans test whether line complexes drive the reported minimum.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from eazy.igm import Inoue14
from grizli import utils
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum, scan_family, grizli_compat
from nirspec_ninja.fixed_slit.redshift import load_grizli_templates, spectral_response, PRISM_R


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('review', type=Path)
    args = parser.parse_args()
    d = json.loads(args.review.read_text())
    frame = pd.read_csv(d['input'], comment='#')
    wave, flux, error, edges, usable = prepare_spectrum(frame)
    r = np.polynomial.polynomial.polyval(wave, PRISM_R['point'][d['metadata']['SLTNAME'].upper()])
    response = spectral_response(wave, edges, r)
    with grizli_compat(utils):
        templates, _ = load_grizli_templates()
    zgrid = np.array(d['fits']['Galaxy']['z'])
    scores = np.array(d['fits']['Galaxy']['score'], float)
    high = np.flatnonzero(zgrid > 8)
    alternative = float(zgrid[high[np.nanargmin(scores[high])]])
    candidates = [d['fits']['Galaxy']['best']['z'], alternative]
    continuum = {k: v for k, v in templates.items() if not k.startswith('line ')}
    cont = scan_family(wave, flux, error, edges, usable, response, continuum, zgrid, Inoue14())
    results = [scan_family(wave, flux, error, edges, usable, response, templates, [z], Inoue14())['best'] for z in candidates]
    summary = {'continuum_only_minimum': {k: cont['best'][k] for k in ('z','score','chi2','bins')}, 'candidates': []}
    fig, axes = plt.subplots(3, 1, figsize=(12, 9), layout='constrained', gridspec_kw={'height_ratios':[2,1,1]})
    axes[0].plot(wave, flux * 1e6, color='black', lw=1, label='Measured')
    axes[0].fill_between(wave, (flux-error)*1e6, (flux+error)*1e6, color='.85')
    for b, color in zip(results, ['tab:blue', 'tab:orange']):
        axes[0].plot(wave, b['model']*1e6, color=color, label=f"Galaxy z={b['z']:.3f}; χ²/bin={b['score']:.2f}")
        residual = (flux-b['model'])/error
        axes[1].plot(wave, residual, color=color, lw=.8)
        regions = []
        for lo,hi in [(.6,1.5),(1.5,3.15),(3.45,3.8),(3.8,4.4),(4.4,5.3)]:
            m=b['used'] & (wave>=lo) & (wave<hi)
            regions.append(dict(wavelength_um=[lo,hi], bins=int(m.sum()), chi2=float(np.sum(residual[m]**2))))
        summary['candidates'].append({**{k:b[k] for k in ('z','score','chi2','bins')}, 'regions':regions, 'nonzero_components': {k:v for k,v in zip(b['templates'], b['coefficients']) if v>0}})
    axes[0].set(ylabel='fν (µJy)', title='Alternative galaxy fits — exploratory, both retain large residuals')
    axes[0].legend(fontsize=9)
    axes[1].axhline(0,color='.4',lw=.7)
    axes[1].set(xlabel='Wavelength (µm)', ylabel='Residual / ERR')
    for ax in axes[:2]:
        for lo,hi in [(1.03,1.14),(3.15,3.45)]: ax.axvspan(lo,hi,color='.8',alpha=.5)
    axes[2].plot(zgrid,scores,label='Continuum + line complexes')
    axes[2].plot(zgrid,cont['score'],label='Continuum only',ls='--')
    axes[2].set(xlim=(0,12),xlabel='Redshift',ylabel='χ² / fitted bin',ylim=(20,80))
    axes[2].legend(fontsize=9)
    output=args.review.with_name(args.review.stem+'_redshift_exploration')
    fig.savefig(output.with_suffix('.png'),dpi=160)
    output.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__ == '__main__': main()
