#!/usr/bin/env python3
"""EXPERIMENTAL: redraw source/extraction PNGs from saved spectra and fits."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'src'))

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('output',type=Path)
 parser.add_argument('--workers',type=int,default=3)
 parser.add_argument('--reviews-only',action='store_true',help='Redraw review PNGs using saved fits and morphology; preserve all diagnostics and extraction plots')
 args=parser.parse_args()
 from nirspec_ninja.fixed_slit.experimental.refresh import refresh_assessment
 refresh_assessment(args.output,args.workers,reviews_only=args.reviews_only)

if __name__=='__main__':main()
