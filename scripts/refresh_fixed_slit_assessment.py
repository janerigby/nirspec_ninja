#!/usr/bin/env python3
"""EXPERIMENTAL: redraw source/extraction PNGs from saved spectra and fits."""
import argparse,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('output',type=Path)
 parser.add_argument('--workers',type=int,default=3)
 parser.add_argument('--reviews-only',action='store_true',help='Redraw review PNGs using saved fits and morphology; preserve all diagnostics and extraction plots')
 args=parser.parse_args()
 from nirspec_ninja.fixed_slit.experimental.refresh import refresh_assessment
 refresh_assessment(args.output,args.workers,reviews_only=args.reviews_only)

if __name__=='__main__':main()
