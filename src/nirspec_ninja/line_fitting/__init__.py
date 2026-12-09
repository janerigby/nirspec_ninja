"""Experimental, instrument-independent fitting of extracted 1D spectra."""
from .model import Line, ShapeParameter, FitConfig, LineFitter
from .profiles import GaussianResponse
from .io import Spectrum
from .catalog import load_lines, prism_config, covered_lines
from .fit import FitResult, fit_spectrum
from .results import load_line_results

__all__=['Line','ShapeParameter','FitConfig','LineFitter','GaussianResponse',
         'Spectrum','load_lines','prism_config','covered_lines','FitResult','fit_spectrum',
         'load_line_results']
