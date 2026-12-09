"""Portable vacuum-wavelength feature definitions and explicit pilot defaults."""
import csv,json
from importlib.resources import files
from pathlib import Path
import numpy as np
from .model import Line, ShapeParameter, FitConfig

def load_lines(path=None, *, foreground=False):
    """Read the bundled/custom CSV catalog. Foreground components are opt-in.

    JSON arrays are used in wavelength/weight cells. A feature coefficient is
    the integrated TOTAL of its listed wavelengths, including fixed doublets.
    """
    resource=files(__package__).joinpath('data/lines.csv') if path is None else Path(path)
    with resource.open() as handle:
        rows=list(csv.DictReader(handle))
    result=[]
    for r in rows:
        if not foreground and r['frame']=='observed':continue
        result.append(Line(name=r['name'],wavelengths_um=tuple(json.loads(r['wavelengths_um'])),
          weights=tuple(json.loads(r['weights'])),group=int(r['group']),frame=r['frame'],
          profile=r['profile'],illumination=r['illumination'],weight_parameter=r['weight_parameter'] or None,
          weight_mode=r['weight_mode'],complement_index=int(r['complement_index']),
          center_parameter=r['center_parameter'] or None,width_parameter=r['width_parameter'] or None,
          width_um=float(r['width_um']),asymmetry=float(r['asymmetry']),label=r['label'],notes=r['notes']))
    return result

def prism_config(redshift, *, knots=None, lines=None):
    """The explicit configuration used by the pilot, configurable by callers.

    These continuum priors/bounds are in microJy and should be checked before
    applying to much brighter spectra. They are not generic instrument defaults.
    """
    raw=json.loads(files(__package__).joinpath('data/prism_defaults.json').read_text())
    shapes=tuple(ShapeParameter(**p) for p in raw.pop('shape_parameters'))
    if lines is not None:
        needed={p for l in lines for p in (l.weight_parameter,l.center_parameter,l.width_parameter) if p}
        shapes=tuple(p for p in shapes if p.name in needed)
        groups=list(dict.fromkeys(l.group for l in lines if l.frame=='rest'))
        if raw['anchor_group'] not in groups:raw['anchor_group']=groups[0] if groups else None
    if knots is not None:raw['continuum_knots_um']=np.asarray(knots,float)
    return FitConfig(redshift=redshift,shape_parameters=shapes,**raw)

def covered_lines(lines, wave, redshift):
    """Conservatively retain features with every component inside wave coverage.

    Returns (retained, excluded_names). A later native-bin profile-coverage check
    can still reject edge/masked features. This avoids extrapolating calibrations.
    """
    lo,hi=np.min(wave),np.max(wave);keep=[];excluded=[]
    for line in lines:
        centers=np.asarray(line.wavelengths_um)*(1+redshift if line.frame=='rest' else 1.)
        if np.all((centers>=lo)&(centers<=hi)):keep.append(line)
        else:excluded.append(line.name)
    return keep,excluded
