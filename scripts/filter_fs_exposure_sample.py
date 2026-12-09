#!/usr/bin/env python3
"""Create a new active FS sample with a minimum selected-nod XPOSURE.

Previous products and decisions are preserved. Only measured times below the
cut are removed; candidates without a selected nod remain unavailable entries.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import shutil
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from astropy.io import fits
from nirspec_ninja.fixed_slit.experimental.assessment import write_assessment
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assessment',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--minimum',type=float,required=True,help='Minimum selected-group XPOSURE in seconds, inclusive')
    args=parser.parse_args();previous=args.assessment.resolve();output=args.output.resolve()
    if not math.isfinite(args.minimum) or args.minimum<=0:parser.error('minimum must be finite and positive')
    if output.exists():raise FileExistsError(output)
    rows=json.loads((previous/'run_summary.json').read_text());selection=json.loads((previous/'selected_inputs.json').read_text());decisions=json.loads((previous/'human_review_decisions.json').read_text())
    retained=[];removed=[];missing=[]
    for original in rows:
        row=json.loads(json.dumps(original));source=row.get('cal_preparation',{}).get('s2d');exposure=None
        if source:
            with fits.open(source) as hdus:exposure=hdus['SCI'].header.get('XPOSURE',hdus[0].header.get('XPOSURE'))
            if exposure is not None and (not math.isfinite(float(exposure)) or float(exposure)<=0):raise ValueError(f'Invalid XPOSURE: {source}')
        if exposure is None:missing.append(row['input'])
        if exposure is not None and float(exposure)<args.minimum:
            removed.append(dict(input=row['input'],xposure_s=float(exposure),
                human_review=decisions['decisions'].get(Path(row['input']).stem,{}).get('status','unreviewed'),
                processing_status=row['status'],reason=f'Selected-nod XPOSURE < {args.minimum:g} s'))
        else:retained.append(row)
    retained_ids={Path(r['input']).stem for r in retained}
    filtered_selection=[r for r in selection if Path(r['input']).stem in retained_ids]
    output.mkdir();(output/'previous_products').symlink_to(previous,target_is_directory=True)
    for row in retained:
        for key in ('png','skip_png'):
            if not row.get(key):continue
            source=Path(row[key]);dest=output/source.name
            if key=='png':
                for extension in ('.png','.json','.csv'):shutil.copy2(source.with_suffix(extension),dest.with_suffix(extension))
            else:shutil.copy2(source,dest)
            row[key]=str(dest)
        for key in ('extraction','extraction_png'):
            if row.get(key):row[key]=str(output/'previous_products'/Path(row[key]).relative_to(previous))
    for f in previous.glob('*_fit_masks.json'):
        if f.name.removesuffix('_fit_masks.json') in retained_ids:shutil.copy2(f,output/f.name)
    for name in ('assessment_settings.json','screening_policy.json'):
        if (previous/name).exists():shutil.copy2(previous/name,output/name)
    decisions['dataset']=hashlib.sha256(json.dumps([Path(r['input']).stem for r in sorted(filtered_selection,key=lambda r:r['rank'])]).encode()).hexdigest()
    decisions['decisions']={k:v for k,v in decisions['decisions'].items() if k in retained_ids}
    policy=dict(minimum_selected_nod_exposure_s=args.minimum,exposure_keyword='SCI.XPOSURE',
        comparison='Retain measured exposure >= minimum; exclude measured exposure < minimum',
        excluded_count=len(removed),unavailable_selected_nod_count=len(missing),
        missing_exposure_policy='Retain unavailable entries; do not assume they fall below the cut')
    for name,data in [('run_summary.json',retained),('selected_inputs.json',filtered_selection),('human_review_decisions.json',decisions),
                      ('sample_policy.json',policy),('exposure_cut_provenance.json',dict(previous_assessment=str(previous),excluded=removed,unavailable_exposure_inputs=missing))]:
        (output/name).write_text(json.dumps(data,indent=2)+'\n')
    with (output/'excluded_by_exposure.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['input','xposure_s','human_review','processing_status','reason']);writer.writeheader();writer.writerows(removed)
    write_html_review(output);write_assessment(retained,output,total=len(retained))
    print(f'Retained {len(retained)}; excluded {len(removed)}; unavailable group exposure {len(missing)}')
    print(output)


if __name__=='__main__':main()
