"""Translate a brighter-[N II]/Halpha constraint to the three-line blend."""
from dataclasses import asdict, replace
import numpy as np
from .model import ShapeParameter


def constrain_nii(config, lines, log10_bounds=(-2.6,-.3)):
    """Apply hard bounds to F(6583 air)/F(Halpha), not total [N II]/Halpha.

    Uses the actual catalog's fixed doublet weights. No probability density
    inside the interval is specified. Returns configuration and provenance.
    """
    line=next(l for l in lines if l.name=='Halpha_NII_total')
    ni=np.asarray(line.weights,float).copy();ni[line.complement_index]=0.
    bright=int(np.argmax(line.wavelengths_um));bright_share=float(ni[bright]/ni.sum())
    faint=int(np.flatnonzero((ni>0)&(np.arange(len(ni))!=bright))[0])
    doublet_ratio=float(ni[bright]/ni[faint])
    logs=np.asarray(log10_bounds,float)
    if logs.shape!=(2,) or not np.isfinite(logs).all() or logs[0]>=logs[1]:
        raise ValueError('Need increasing finite log10 brighter-[N II]/Halpha bounds')
    ratios=10**logs
    fractions=ratios/(bright_share+ratios)
    shapes=tuple(replace(p,lower=float(fractions[0]),upper=float(fractions[1]),
                         initial=float(np.clip(p.initial,*fractions)))
                 if p.name=='NII_fraction' else p for p in config.shape_parameters)
    config=replace(config,shape_parameters=shapes)
    return config,dict(definition='log10(F_[NII]6583_air / F_Halpha)',
        log10_bounds=logs.tolist(),brighter_vacuum_wavelength_um=line.wavelengths_um[bright],
        brighter_to_fainter_doublet_ratio=doublet_ratio,total_NII_blend_fraction_bounds=fractions.tolist(),
        interpretation='Hard bounds; no probability density inside the interval imposed',
        motivation='User-specified HII-region range attributed to Pettini & Pagel (2004)')


def restore_shapes(config,metadata):
    """Restore saved bounds; legacy results retain their original pilot bounds."""
    if 'shape_parameters' in metadata:
        return replace(config,shape_parameters=tuple(ShapeParameter(**p) for p in metadata['shape_parameters']))
    return config


def shape_metadata(config):
    return [asdict(p) for p in config.shape_parameters]
