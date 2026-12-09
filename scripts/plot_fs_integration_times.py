#!/usr/bin/env python3
"""Histogram selected nod-aware source-group integration times in an assessment."""
import argparse
import csv
import json
from pathlib import Path
import re
import numpy as np
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.ticker import MaxNLocator, FuncFormatter


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assessment',type=Path)
    args=parser.parse_args();output=args.assessment.resolve()
    rows=json.loads((output/'run_summary.json').read_text())
    review_file=output/'human_review_decisions.json'
    decisions=json.loads(review_file.read_text()).get('decisions',{}) if review_file.exists() else {}
    products=[];omitted=[]
    for row in rows:
        s2d=row.get('cal_preparation',{}).get('s2d')
        if not s2d:
            omitted.append(dict(input=row['input'],reason='No selected transverse group'))
            continue
        with fits.open(s2d) as hdus:
            exposure=hdus['SCI'].header.get('XPOSURE',hdus[0].header.get('XPOSURE'))
            if hdus[0].header.get('S_OUTLIR')!='SKIPPED':
                raise ValueError(f'Unexpected generic-rejection policy: {s2d}')
        if exposure is None or not np.isfinite(float(exposure)) or float(exposure)<=0:
            raise ValueError(f'Missing/invalid XPOSURE: {s2d}')
        stem=Path(row['input']).stem
        match=re.match(r'(\d{4}-\d{2}-\d{2})_VID(\d{11})_(s\d+[ab]\d)_',stem)
        label=f'{match[1]}_V{match[2]}_{match[3].upper()}'
        products.append(dict(source=label,xposure_s=float(exposure),status=row['status'],
            human_review=decisions.get(stem,{}).get('status','unreviewed'),s2d=s2d))
    products.sort(key=lambda r:r['xposure_s'])
    assessed=np.array([r['xposure_s'] for r in products if r['status']=='ok'])
    skipped=np.array([r['xposure_s'] for r in products if r['status']!='ok'])
    times=np.array([r['xposure_s'] for r in products])
    fig=Figure(figsize=(12,5.5),layout='constrained');FigureCanvasAgg(fig)
    axes=fig.subplots(1,2)
    bins=np.geomspace(min(times)*.95,max(times)*1.05,19)
    colors=['#286c98','#e3a15b']
    labels=[f'Spectral assessment (n={len(assessed)})',f'Extraction / significance skip (n={len(skipped)})']
    for ax,edges in zip(axes,[bins,np.arange(0,2001,100)]):
        ax.hist([assessed,skipped],bins=edges,stacked=True,color=colors,label=labels,edgecolor='white',linewidth=.6)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True));ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
        ax.set(xlabel='Selected-group integration time, XPOSURE (s)',ylabel='Number of source products')
    axes[0].set_xscale('log');axes[0].set_xticks([300,500,1000,2000,5000,10000,30000,70000])
    axes[0].xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:,.0f}'))
    axes[0].tick_params(axis='x',labelrotation=35)
    axes[0].set_title('Full range · logarithmic time bins')
    axes[0].legend(fontsize=8,loc='upper right')
    axes[1].set(xlim=(0,2000),title=f'Short integrations · {int((times<2000).sum())} products below 2,000 s')
    axes[1].text(.98,.96,f'Below 500 s: {int((times<500).sum())}\nBelow 1,000 s: {int((times<1000).sum())}\nMedian, full sample: {np.median(times):,.0f} s',transform=axes[1].transAxes,ha='right',va='top',fontsize=10)
    fig.suptitle(f'Integration times for selected nod-aware fixed-slit groups (N={len(products)})',fontsize=15)
    fig.text(.5,-.04,f'Current {len(rows)}-source assessment; one selected transverse group per source. {len(omitted)} sources without a selected group omitted.\nGroup-level SCI.XPOSURE; not wall-clock duration or per-wavelength effective coverage. No exposure-time cut applied.',ha='center',fontsize=9)
    prefix=output/'nod_aware_integration_times'
    fig.savefig(prefix.with_suffix('.png'),dpi=180,bbox_inches='tight',facecolor='white')
    fig.savefig(prefix.with_suffix('.svg'),bbox_inches='tight',facecolor='white')
    with prefix.with_suffix('.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(products[0]));writer.writeheader();writer.writerows(products)
    summary=dict(sample_sources=len(rows),selected_group_products=len(products),spectral_assessments=len(assessed),
        skipped_selected_products=len(skipped),minimum_s=float(times.min()),median_s=float(np.median(times)),maximum_s=float(times.max()),
        below_400_s=int((times<400).sum()),below_500_s=int((times<500).sum()),below_1000_s=int((times<1000).sum()),
        omitted=omitted,exposure_keyword='SCI.XPOSURE',unit='s',counting_unit='one selected nod-aware transverse group per source')
    prefix.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));print(prefix.with_suffix('.png'))


if __name__=='__main__':main()
