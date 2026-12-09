#!/usr/bin/env python3
"""EXPERIMENTAL: rerun selected fixed-slit spectra and write ASSESSMENT.md."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.fixed_slit.experimental.workflow import main

if __name__=='__main__':raise SystemExit(main())
