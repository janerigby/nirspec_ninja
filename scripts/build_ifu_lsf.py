"""Build slice-dependent uniform IFU LSF tables from calibrated exposure WCSs.

Use the embedded slice optical transforms and the matching IFUSLICER reference
to measure apparent wavelength shifts across a slice. Raw exposures stay outside
the repository. Usage: python scripts/build_ifu_lsf.py calfiles.tar crds_directory
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tarfile
import tempfile

import numpy as np
from astropy.io import fits
from scipy.optimize import minimize_scalar, brentq
from scipy.special import ndtr
from stdatamodels.jwst import datamodels
from jwst.assign_wcs.nirspec import get_slit_location_model
from nirspec_ninja.nirspec_instrument.spectral_resolution import (
    grating_point_sigma_kms, C_KMS, FWHM_SIGMA,
)


def gaussian_summary(a):
    """Fit a Gaussian to a unit-sigma Gaussian convolved with width 2*a box.

    Fit amplitude and sigma with unweighted least squares, as in Rigby's
    notebook. Also return the actual profile FWHM; these are distinct summaries.
    """
    x = np.linspace(-a-9, a+9, 2401)
    y = (ndtr(x+a)-ndtr(x-a))/(2*a)

    def objective(s):
        g = np.exp(-.5*(x/s)**2)
        amp = np.dot(g, y)/np.dot(g, g)
        return np.sum((y-amp*g)**2)

    result = minimize_scalar(objective, bounds=(1., 2.+2*a), method='bounded',
                             options={'xatol': 1e-11})
    if not result.success:
        raise RuntimeError('Gaussian fit failed')
    peak = (ndtr(a)-ndtr(-a))/(2*a)
    half = brentq(lambda z: (ndtr(z+a)-ndtr(z-a))/(2*a)-peak/2, 0, a+9)
    return result.x, 2*half


def build(archive, crds_dir, output_dir, count=161):
    output_dir.mkdir(parents=True, exist_ok=True)
    rows, sources, seen = [], [], set()
    with tarfile.open(archive) as tar, tempfile.TemporaryDirectory() as temp:
        for member in tar:
            if not member.name.endswith('_cal.fits'):
                continue
            with fits.open(tar.extractfile(member), memmap=False) as hdus:
                hdr = hdus[0].header
                key = tuple(hdr.get(k) for k in ('GRATING', 'FILTER', 'DETECTOR'))
                if hdr.get('EXP_TYPE') != 'NRS_IFU' or key[0] == 'PRISM' or key in seen:
                    continue
            seen.add(key)
            path = Path(temp)/Path(member.name).name
            raw = tar.extractfile(member).read()
            path.write_bytes(raw)
            with datamodels.open(path) as model:
                refname = model.meta.ref_file.ifuslicer.name.split('/')[-1]
                ref = crds_dir/refname
                if not ref.exists():
                    raise FileNotFoundError(f'Missing matching reference: {ref}')
                sources.append(dict(archive_member=member.name, sha256=hashlib.sha256(raw).hexdigest(),
                                    ifuslicer=refname,
                                    ifuslicer_sha256=hashlib.sha256(ref.read_bytes()).hexdigest()))
                with datamodels.IFUSlicerModel(ref) as slicer:
                    transforms = model.meta.wcs.get_transform('detector', 'slicer')
                    # These supplied calibrated WCSs use RegionsSelector labels 1..30.
                    # Their forward solution assumes the slice center, while the
                    # inverse retains the optical response to across-slice position.
                    for label, transform in transforms.selector.items():
                        slice_id = int(label)-1
                        location = get_slit_location_model(slicer.data[slice_id]) | slicer.model
                        center = location(0., 0.)
                        left, right = location(-.5, 0.), location(.5, 0.)
                        low = model.meta.wcsinfo.waverange_start * 1e6
                        high = model.meta.wcsinfo.waverange_end * 1e6
                        waves = np.linspace(low, high, count)
                        xs, ys = transform.inverse(*center, waves/1e6)
                        edges = [transform.inverse(*edge, waves/1e6) for edge in (left, right)]
                        apparent_edges = [np.asarray(transform(*p)[2])*1e6 for p in edges]
                        widths = np.abs(apparent_edges[1]-apparent_edges[0])
                        dispersions = np.abs(transform(xs+.5, ys)[2]-transform(xs-.5, ys)[2])*1e6
                        for j, (wave, x, y) in enumerate(zip(waves, xs, ys)):
                            if not (np.isfinite(x+y) and 2 < x < 2045 and 2 < y < 2045):
                                continue
                            positions = [(p[0][j], p[1][j]) for p in edges]
                            if not all(1 < p[0] < 2046 and 1 < p[1] < 2046 for p in positions):
                                continue
                            width = widths[j]
                            if not np.isfinite(width) or width <= 0:
                                continue
                            sigma = float(grating_point_sigma_kms(wave, disperser=key[0],
                                          blocking_filter=key[1])) * wave/C_KMS
                            fit_sigma, actual_fwhm = gaussian_summary(width/(2*sigma))
                            dispersion = dispersions[j]
                            rows.append((*key, slice_id, wave, dispersion, width,
                                         wave/(FWHM_SIGMA*sigma),
                                         wave/(FWHM_SIGMA*sigma*fit_sigma),
                                         wave/(sigma*actual_fwhm)))
            print(key, 'cumulative rows:', len(rows), flush=True)
    columns = ['disperser', 'filter', 'detector', 'slice_id', 'wavelength_um',
               'dispersion_um_per_pixel', 'slice_width_um', 'R_point',
               'R_uniform_gaussian', 'R_uniform_profile_fwhm']
    with (output_dir/'ifu_uniform_lsf.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(rows)
    (output_dir/'ifu_uniform_provenance.json').write_text(json.dumps({
        'sources': sources, 'wavelength_nodes_per_slice': count,
        'slice_position': 'along-slice center; across-slice edges -0.5 and +0.5',
        'method': 'Inverse optical WCS at slice edges, then forward center-assumed wavelength; Gaussian convolved with top hat of full edge-to-edge apparent wavelength width.',
        'limitations': 'Approximation following Rigby notebook; not a full optical or cube reconstruction simulation. Point Gaussian already includes empirical optical and extraction effects.',
    }, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('crds_directory', type=Path)
    parser.add_argument('--output', type=Path,
                        default=Path('src/nirspec_ninja/nirspec_instrument/data'))
    parser.add_argument('--count', type=int, default=161)
    args = parser.parse_args()
    build(args.archive, args.crds_directory, args.output, args.count)
