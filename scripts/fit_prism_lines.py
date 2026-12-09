#!/usr/bin/env python3
"""Repository entry point for extracted-spectrum line fitting."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.line_fitting.cli import main

if __name__=='__main__':main()
