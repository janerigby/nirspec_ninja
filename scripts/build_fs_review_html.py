#!/usr/bin/env python3
"""Build an offline HTML review page beside an existing FS ASSESSMENT.md."""
from pathlib import Path
import argparse
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from nirspec_ninja.fixed_slit.experimental.html_review import write_html_review

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Assessment directory containing run_summary.json')
    args = parser.parse_args()
    print(write_html_review(args.output))
