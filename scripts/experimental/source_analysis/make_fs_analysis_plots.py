#!/usr/bin/env python3
"""Rebuild the standard Good-source science plots from saved reviews and metrics.

No extraction, redshift fitting or human decisions are changed. The metrics and
visual group assignments must already exist; the latter are never inferred here.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import os
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assessment',type=Path,nargs='?',help='Defaults to the directory containing the repo ASSESSMENT.md target')
    parser.add_argument('--metrics',type=Path,help='Explicit metrics CSV; otherwise require exactly one good_source_metrics_*/good_source_spectral_metrics.csv')
    args=parser.parse_args();repo=Path(__file__).resolve().parents[3]
    assessment=args.assessment.resolve() if args.assessment else (repo/'docs/experimental/source_analysis/ASSESSMENT.md').resolve().parent
    candidates=[args.metrics.resolve()] if args.metrics else sorted(assessment.glob('good_source_metrics_*/good_source_spectral_metrics.csv'))
    if len(candidates)!=1:parser.error('Specify --metrics when zero or multiple metrics tables exist')
    metrics=candidates[0];groups=assessment/'good_spectra_emission_groups.json';decisions=assessment/'human_review_decisions.json'
    for path in (metrics,groups,decisions,assessment/'run_summary.json'):
        if not path.is_file():parser.error(f'Missing required input: {path}')
    environment=os.environ.copy();environment.setdefault('OPENBLAS_NUM_THREADS','1')
    environment.setdefault('MPLCONFIGDIR',str(assessment/'mplconfig'))
    common=[sys.executable,str(repo/'scripts/experimental/source_analysis/plot_good_fs_spectra.py'),str(assessment),'--decisions',str(decisions),'--metrics',str(metrics)]
    recipes=[
        ['--groups',str(groups),'--only-group','strong','--order','ew','--show-hei'],
        ['--groups',str(groups),'--only-group','without_strong','--order','fnu'],
        ['--top-exposure','10','--galaxy-only','--order','exposure','--columns','2'],
        ['--top-attenuation','10','--columns','2'],
        ['--max-exposure','1000','--order','redshift'],
    ]
    for recipe in recipes:subprocess.run(common+recipe,check=True,cwd=repo,env=environment)
    print(f'Updated five plot sets (PNG, SVG, JSON): {assessment}')


if __name__=='__main__':main()
