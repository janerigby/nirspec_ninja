#!/usr/bin/env python3
"""Analyze existing FS source spectra; write reviews and ASSESSMENT.md in FS_sources.

Run with the JWST/grizli/eazy Python environment. See --help for paths/workers.
No extraction or reduction is rerun; input spectra and sidecars are preserved.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from nirspec_ninja.fixed_slit.experimental.analyze_extracted import main

if __name__ == '__main__':
    raise SystemExit(main())
