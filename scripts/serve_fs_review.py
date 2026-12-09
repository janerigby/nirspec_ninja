#!/usr/bin/env python3
"""Serve the FS review page locally with mask-and-refit support."""
from pathlib import Path
import argparse
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from nirspec_ninja.fixed_slit.experimental.live_review import serve

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--port', type=int, default=8765)
    args = parser.parse_args()
    serve(args.output, args.port)
