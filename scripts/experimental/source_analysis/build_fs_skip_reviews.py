#!/usr/bin/env python3
"""Add unsubtracted 2D/background diagnostics for aperture-skipped FS sources."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
from pathlib import Path
import argparse
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))
from nirspec_ninja.fixed_slit.experimental.skip_review import write_skip_review
from nirspec_ninja.fixed_slit.experimental.assessment import write_assessment
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    output=args.output.resolve()
    rows=json.loads((output/'run_summary.json').read_text())
    count=0
    for row in rows:
        png=write_skip_review(row,output)
        if png:
            row['skip_png']=png
            count+=1
            print('Background diagnostic:',row['rank'],flush=True)
    (output/'run_summary.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    total=len(json.loads((output/'selected_inputs.json').read_text()))
    write_assessment(rows,output,total=total)
    write_html_review(output)
    print(f'Added {count} background diagnostics',flush=True)
