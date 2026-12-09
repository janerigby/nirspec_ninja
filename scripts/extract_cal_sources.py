#!/usr/bin/env python3
"""Extract one discrete source from CAL exposures, separating across-slit positions.

Every position writes a *_S2DnodN.fits even if unsuitable for 1D extraction.
N denotes a transverse group, not the telescope's along-slit nod number.
Repeat with explicit source positions/IDs for additional sources in a slit.
"""
import argparse
import json
from pathlib import Path
from nirspec_ninja.fixed_slit.source_cal import extract_source_cal, reference_from_review


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cal',type=Path,nargs='+')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--slit',help='Required when CALs contain multiple slits')
    p.add_argument('--source-id',default='source001')
    anchor=p.add_mutually_exclusive_group()
    anchor.add_argument('--radec',type=float,nargs=2,metavar=('RA_DEG','DEC_DEG'))
    anchor.add_argument('--reference-review',type=Path,help='Locate an already selected source from its saved review JSON')
    p.add_argument('--position-tolerance',type=float,default=.03,help='Maximum across-slit group span in arcsec')
    p.add_argument('--threshold',type=float,default=10.)
    p.add_argument('--clip-nan',type=int,default=5)
    p.add_argument('--prism-smoothing-um',type=float,default=.5)
    p.add_argument('--no-cal-artifacts', action='store_true',
                   help='Disable the default CAL detector v2')
    a=p.parse_args(argv);reference=a.radec
    if a.reference_review:
        reference=reference_from_review(a.reference_review)
    result=extract_source_cal(a.cal,a.output,slit=a.slit,source_id=a.source_id,reference=reference,
        position_tolerance=a.position_tolerance,best_only=True,
        threshold=a.threshold,clip_nan=a.clip_nan,prism_smoothing_um=a.prism_smoothing_um,
        cal_artifact_detection=not a.no_cal_artifacts)
    print(json.dumps({k:result[k] for k in ['source_id','reference_radec_deg','best_group']},indent=2))
    for r in result['groups']:
        print(f"S2Dnod{r['group']}: {r['coverage']}; {r['extraction']['status']}; {r['fits']}")

if __name__=='__main__':main()
