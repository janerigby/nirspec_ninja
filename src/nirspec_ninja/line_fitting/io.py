"""Read existing extracted spectra without extraction or instrument imports."""
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
import pandas as pd

@dataclass
class Spectrum:
    wavelength_um: np.ndarray
    edges_um: np.ndarray
    flux_ujy: np.ndarray
    error_ujy: np.ndarray
    usable: np.ndarray
    metadata: dict = field(default_factory=dict)

    @classmethod
    def from_csv(cls,path,*,flux_unit=None,exclusions=(),wavelength_range=None):
        """Read wave/fnu/fnu_err, with metadata BUNIT or an explicit flux_unit.

        Native edges are derived BEFORE removing bad flux bins, so missing bins
        never become artificially wide valid bins. No sky masks are automatic.
        """
        path=Path(path);meta={}
        with path.open() as h:
            for line in h:
                if line.startswith('##'):
                    fields=line[2:].strip().split(None,1)
                    if fields:meta[fields[0]]=fields[1] if len(fields)>1 else ''
                elif not line.startswith('#'):break
        unit=flux_unit or meta.get('BUNIT')
        factors={'Jy':1e6,'mJy':1e3,'uJy':1.,'µJy':1.}
        if unit not in factors:raise ValueError('Specify flux_unit as Jy, mJy or uJy (or BUNIT metadata)')
        frame=pd.read_csv(path,comment='#');native=frame.wave.to_numpy(float)
        valid=np.isfinite(native);indices=np.flatnonzero(valid);x=native[valid]
        if len(x)<2 or np.any(np.diff(x)<=0):raise ValueError('Wavelengths must increase')
        positions=np.arange(len(native));mapped=np.interp(positions,indices,x)
        left=(x[1]-x[0])/(indices[1]-indices[0]);right=(x[-1]-x[-2])/(indices[-1]-indices[-2])
        mapped[positions<indices[0]]=x[0]+(positions[positions<indices[0]]-indices[0])*left
        mapped[positions>indices[-1]]=x[-1]+(positions[positions>indices[-1]]-indices[-1])*right
        all_edges=np.r_[mapped[0]-left/2,(mapped[1:]+mapped[:-1])/2,mapped[-1]+right/2]
        edges=np.column_stack([all_edges[indices],all_edges[indices+1]])
        if {'bin_lo_um','bin_hi_um'}<=set(frame):edges=frame.loc[valid,['bin_lo_um','bin_hi_um']].to_numpy(float)
        f=frame.fnu.to_numpy(float)[valid]*factors[unit];e=frame.fnu_err.to_numpy(float)[valid]*factors[unit]
        usable=np.isfinite(f)&np.isfinite(e)&(e>0)
        if wavelength_range is not None:usable&=(x>=wavelength_range[0])&(x<=wavelength_range[1])
        for lo,hi in exclusions:
            if not np.isfinite([lo,hi]).all() or lo>=hi:raise ValueError('Invalid exclusion interval')
            usable&=(edges[:,1]<lo)|(edges[:,0]>hi)
        meta.update(input_path=str(path.resolve()),input_flux_unit=unit)
        return cls(x,edges,f,e,usable,meta)
