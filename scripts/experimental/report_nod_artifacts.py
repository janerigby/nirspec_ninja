#!/usr/bin/env python3
"""EXPERIMENTAL: write a visual nod-artifact score report without changing fits."""
import argparse,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('output',type=Path,help='Existing assessment output directory')
 args=parser.parse_args()
 from nirspec_ninja.fixed_slit.experimental.artifact_report import build_report
 print(build_report(args.output))

if __name__=='__main__':main()
