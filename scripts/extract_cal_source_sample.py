#!/usr/bin/env python3
"""Extract existing assessment sources from matching CALs into separate products."""
import argparse
from pathlib import Path
from nirspec_ninja.fixed_slit.source_cal import extract_cal_assessment


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('assessment',type=Path)
    p.add_argument('--cal-dir',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--ranks',help='Comma-separated assessment ranks; omit for all selected sources')
    p.add_argument('--position-tolerance',type=float,default=.03)
    p.add_argument('--no-cal-artifacts', action='store_true',
                   help='Disable the default CAL detector v2')
    a=p.parse_args()
    rows=extract_cal_assessment(a.assessment,a.cal_dir,a.output,
        ranks={int(v) for v in a.ranks.split(',')} if a.ranks else None,
        best_only=True,position_tolerance=a.position_tolerance,
        cal_artifact_detection=not a.no_cal_artifacts)
    for row in rows: print(f"Rank {row['rank']}: {row['status']} {row.get('reason','')}")
    return int(any(r['status']=='failed' for r in rows))

if __name__=='__main__':raise SystemExit(main())
