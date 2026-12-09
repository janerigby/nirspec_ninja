"""EXPERIMENTAL: Galaxy-template redshift profile likelihoods for extracted FS spectra.

Uses grizli FSPS continua and line complexes with nonnegative coefficients.
This is a 1D template scan, not grizli's beam fitting or a marginalized photo-z
posterior. Independent Gaussian errors and a Gaussian spectral LSF are assumed.
"""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.sparse import csr_matrix
from scipy.special import ndtr
from .fit_masks import FIT_EXCLUSIONS_UM, fit_wavelength_mask

DEFAULT_OUTPUT = Path('/Users/jrrigby1/SCIENCE/JWST_Data/NIRSpec_FS/FS_source/Redshift_likelyhood')

# Compatibility re-export; calibration data now have one shared implementation.
from ..nirspec_instrument.lsf import PRISM_R


def read_metadata(filename):
    metadata = {}
    with Path(filename).open() as handle:
        for line in handle:
            if line.startswith('##'):
                fields = line[2:].strip().split(None, 1)
                if not fields:
                    continue
                key, value = fields[0], fields[1] if len(fields) > 1 else ''
                metadata[key] = value
            elif not line.startswith('#'):
                break
    return metadata


def screen_spectrum(metadata, max_nonflat=None, min_significance=10.):
    """Require detection significance; non-flat screening is optional."""
    from .visit_screening import median_glow_record
    glow = median_glow_record(metadata)
    if glow['rejected']:
        return glow['reasons'][0]
    if not np.isfinite(min_significance) or min_significance < 0:
        raise ValueError('Minimum significance must be finite and non-negative')
    if max_nonflat is not None and (not np.isfinite(max_nonflat) or max_nonflat < 0):
        raise ValueError('Non-flat limit must be finite and non-negative, or None')
    try:
        sig = float(metadata['trace_sig2'])
    except (KeyError, ValueError):
        return 'missing or invalid trace_sig2'
    if not np.isfinite(sig):
        return 'trace_sig2 unavailable'
    if sig <= min_significance:
        return f'trace_sig2 {sig:g} <= {min_significance:g}'
    if max_nonflat is not None:
        try:
            nonflat = float(metadata.get('non-flat', 'unavailable'))
        except (KeyError, ValueError):
            return 'missing or invalid non-flat'
        if not np.isfinite(nonflat):
            return 'non-flat unavailable'
        if nonflat > max_nonflat:
            return f'non-flat {nonflat:g}% > {max_nonflat:g}%'
    return None


def load_grizli_templates():
    """Use installed grizli, with its bundled FSPS no-line templates explicitly."""
    import grizli
    from grizli import utils
    directory = Path(grizli.__file__).resolve().parent / 'data' / 'templates' / 'fsps'
    paths = [directory / f'fsps_QSF_12_v3_nolines_{i:03d}.dat' for i in range(1, 13)]
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(f'Missing grizli template: {path}')
    templates = utils.load_templates(fwhm=400, line_complexes=True,
                                    continuum_list=[str(path) for path in paths])
    provenance = dict(grizli_version=grizli.__version__, grizli_module=str(Path(grizli.__file__).resolve()),
                      continuum_files={str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                      line_complexes=True, intrinsic_line_fwhm_kms=400)
    return templates, provenance


def spectral_response(wave, edges, resolving_power):
    """Flux-conserving Gaussian LSF then native-bin averaging, in F_lambda.

    A log wavelength grid resolves the 400 km/s intrinsic line templates.
    The response uses source-wavelength-dependent sigma and actual bin edges.
    """
    r = np.asarray(resolving_power, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError('Invalid resolving power')
    edges = np.asarray(edges)
    lower, upper = (edges[:-1], edges[1:]) if edges.ndim == 1 else (edges[:, 0], edges[:, 1])
    if np.any(upper <= lower):
        raise ValueError('Native bin widths must be positive')
    sigma = wave / r / 2.354820045
    lo = max(.05, lower[0] - 6 * sigma[0])
    hi = upper[-1] + 6 * sigma[-1]
    grid_edges = np.exp(np.arange(np.log(lo), np.log(hi) + .0001, .0001))
    grid = (grid_edges[:-1] + grid_edges[1:]) / 2
    widths = np.diff(grid_edges)
    grid_r = np.interp(grid, wave, r)
    grid_sigma = grid / grid_r / 2.354820045
    row, col, val = [], [], []
    for i in range(len(wave)):
        use = np.flatnonzero((grid + 6 * grid_sigma >= lower[i]) & (grid - 6 * grid_sigma <= upper[i]))
        response = (ndtr((upper[i] - grid[use]) / grid_sigma[use])
                    - ndtr((lower[i] - grid[use]) / grid_sigma[use])) * widths[use] / (upper[i] - lower[i])
        row.extend([i] * len(use)); col.extend(use.tolist()); val.extend(response.tolist())
    return grid, csr_matrix((val, (row, col)), shape=(len(wave), len(grid)))


def scan_redshift(wave, flux, error, edges, r, templates, zgrid, igm):
    """Profile out nonnegative template amplitudes at each redshift."""
    grid, response = spectral_response(wave, edges, r)
    angstrom = grid * 1.e4
    chi2 = np.full(len(zgrid), np.inf)
    best = None
    for j, z in enumerate(zgrid):
        rest = angstrom / (1 + z)
        attenuation = igm.full_IGM(float(z), angstrom)
        design = []
        for name, template in templates.items():
            # Continuum must span the entire model grid at every z. Emission
            # templates have deliberately finite support and are zero elsewhere.
            if not name.startswith('line ') and (rest.min() < template.wave.min() or rest.max() > template.wave.max()):
                raise ValueError(f'Continuum template coverage insufficient at z={z:g}: {name}')
            flam = np.interp(rest, template.wave, template.flux, left=0., right=0.) / (1 + z)
            observed = response @ (flam * attenuation)
            # Template F_lambda per Angstrom -> F_nu Jy. Overall template
            # normalization is arbitrary and fitted below.
            design.append(observed * (wave * 1.e4)**2 / 2.99792458e18 * 1.e23)
        matrix = np.array(design).T
        weighted = matrix / error[:, None]
        norms = np.linalg.norm(weighted, axis=0)
        active = np.isfinite(norms) & (norms > 0)
        if not active.any():
            continue
        coefficients, _ = nnls(weighted[:, active] / norms[active], flux / error,
                                maxiter=100 * active.sum())
        model = matrix[:, active] @ (coefficients / norms[active])
        chi2[j] = np.sum(((flux - model) / error)**2)
        if best is None or chi2[j] < best['chi2']:
            best = dict(z=float(z), chi2=float(chi2[j]), model=model,
                        templates=np.array(list(templates))[active].tolist(),
                        coefficients=(coefficients / norms[active]).tolist())
    if best is None:
        raise ValueError('No successful redshift fit')
    return chi2, best


def fit_source_redshift(infile, outdir=DEFAULT_OUTPUT, max_nonflat=None, min_significance=10.,
                        zmin=0., zmax=12., dlog1pz=.002, resolution_cases=('point',),
                        templates=None, template_provenance=None):
    """Write redshift likelihood/model CSVs, JSON provenance and a PNG.

    Native measured fnu is used. No additional spectral smoothing, background
    fit, photometry, or aperture correction is introduced. Initial LSF support
    is PRISM only; other gratings are reported skipped pending calibration.
    """
    infile = Path(infile)
    metadata = read_metadata(infile)
    reason = screen_spectrum(metadata, max_nonflat, min_significance)
    report = dict(input=str(infile.resolve()), status='skipped', reason=reason)
    if reason:
        return report
    if metadata.get('GRATING', '').upper() != 'PRISM':
        report['reason'] = 'Grating spectral LSF calibration not yet supplied'
        return report
    if not (0 <= zmin < zmax and dlog1pz > 0) or not np.isfinite(zmin + zmax + dlog1pz):
        raise ValueError('Require finite 0 <= zmin < zmax and dlog1pz > 0')
    if not resolution_cases or any(c not in PRISM_R for c in resolution_cases):
        raise ValueError('Resolution cases must be point and/or uniform')
    if metadata.get('BUNIT') != 'Jy':
        raise ValueError('Require calibrated fnu/fnu_err in Jy')
    frame = pd.read_csv(infile, comment='#')
    native = frame.wave.to_numpy(dtype=float)
    flux, error = (frame[c].to_numpy(dtype=float) for c in ('fnu', 'fnu_err'))
    valid_wave = np.isfinite(native)
    x = native[valid_wave]
    if len(x) < 2 or np.any(np.diff(x) <= 0):
        raise ValueError('Wavelengths must increase strictly')
    # Edges come from all finite native wavelengths, before bad flux bins are
    # removed. Do not bridge bad flux bins by inventing larger bin widths.
    index = np.flatnonzero(valid_wave)
    positions = np.arange(len(native))
    mapped = np.interp(positions, index, x)
    # Interpolate missing wavelength coordinates only to locate bin edges;
    # never turn missing flux samples into data or span them with a large bin.
    left_step = (x[1] - x[0]) / (index[1] - index[0])
    right_step = (x[-1] - x[-2]) / (index[-1] - index[-2])
    mapped[positions < index[0]] = x[0] + (positions[positions < index[0]] - index[0]) * left_step
    mapped[positions > index[-1]] = x[-1] + (positions[positions > index[-1]] - index[-1]) * right_step
    full_edges = np.r_[mapped[0] - left_step / 2, (mapped[:-1] + mapped[1:]) / 2,
                       mapped[-1] + right_step / 2]
    edge = np.column_stack((full_edges[index], full_edges[index + 1]))
    f, e = flux[valid_wave], error[valid_wave]
    usable = (np.isfinite(f) & np.isfinite(e) & (e > 0) & (x >= .6) & (x <= 5.3)
              & fit_wavelength_mask(x, edge))
    if usable.sum() < 20:
        raise ValueError('Fewer than 20 usable calibrated PRISM bins')
    # Keep the full native grid in the response, then give invalid bins zero
    # weight via a very large error. This retains edges and spectral gaps.
    f = np.where(usable, f, 0.)
    e = np.where(usable, e, 1.e100)
    if templates is None:
        templates, template_provenance = load_grizli_templates()
    # Grizli silently omits IGM absorption if eazy is absent; require it here.
    from eazy.igm import Inoue14
    igm = Inoue14()
    zgrid = np.expm1(np.r_[np.arange(np.log1p(zmin), np.log1p(zmax), dlog1pz), np.log1p(zmax)])
    curves, bests = {}, {}
    for case in resolution_cases:
        r = np.polynomial.polynomial.polyval(x, PRISM_R[case][metadata['SLTNAME'].upper()])
        curves[case], bests[case] = scan_redshift(x, f, e, edge, r, templates, zgrid, igm)
    profiled = np.min(np.array(list(curves.values())), axis=0)
    minimum = np.min(profiled)
    delta = profiled - minimum
    relative = np.exp(-delta / 2)
    density = relative / np.trapezoid(relative, zgrid)
    best_case = min(bests, key=lambda case: bests[case]['chi2'])
    best = bests[best_case]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    root = outdir / infile.stem
    likelihood = pd.DataFrame(dict(z=zgrid, chi2_profile=profiled, delta_chi2=delta,
                                    relative_likelihood=relative, normalized_profile_likelihood=density))
    for case, curve in curves.items():
        likelihood['chi2_' + case] = curve
    header = dict(filename=infile.name, non_flat=metadata.get('non-flat', 'unavailable'), trace_sig2=metadata['trace_sig2'],
                  max_nonflat=max_nonflat, min_significance=min_significance, best_z=best['z'],
                  chi2_per_used_bin=best['chi2'] / int(usable.sum()),
                  best_resolution_case=best_case, likelihood_type='profile; no redshift prior; not marginalized')
    likelihood_path = root.with_name(root.name + '_redshift_likelihood.csv')
    with likelihood_path.open('w') as handle:
        handle.write('# Spectrum-derived galaxy redshift likelihood using grizli templates\n')
        for key, value in header.items():
            handle.write(f'##{key}  {value}\n')
        likelihood.to_csv(handle, index=False)
    model_path = root.with_name(root.name + '_redshift_model.csv')
    pd.DataFrame(dict(wave=x, fnu=np.where(usable, f, np.nan), fnu_err=np.where(usable, e, np.nan),
                      model_fnu=best['model'], used=usable)).to_csv(model_path, index=False)
    provenance = dict(input=str(infile.resolve()), input_sha256=hashlib.sha256(infile.read_bytes()).hexdigest(),
                      metadata=metadata, templates=template_provenance, settings=header,
                      fit_exclusions_um=FIT_EXCLUSIONS_UM,
                      zmin=zmin, zmax=zmax, dlog1pz=dlog1pz, usable_bins=int(usable.sum()),
                      resolution_coefficients={c: PRISM_R[c][metadata['SLTNAME'].upper()] for c in resolution_cases},
                      fit_cases={c: {k: v for k, v in result.items() if k != 'model'} for c, result in bests.items()},
                      at_grid_boundary=best['z'] in (zgrid[0], zgrid[-1]),
                      nearly_flat_likelihood=bool(np.nanmax(delta) < 4),
                      assumptions='Galaxy templates; Gaussian LSF; independent Gaussian errors; no fitted background; no redshift prior; no template-amplitude marginalization')
    root.with_name(root.name + '_redshift.json').write_text(json.dumps(provenance, indent=2) + '\n')
    png_path = root.with_name(root.name + '_redshift.png')
    _plot_redshift(png_path, x, f, e, usable, best, curves, zgrid, minimum, metadata, best_case)
    report.update(status='ok', reason=None, best_z=best['z'], best_resolution_case=best_case,
                  likelihood_csv=str(likelihood_path), model_csv=str(model_path), png=str(png_path))
    return report


def _plot_redshift(path, wave, flux, error, usable, best, curves, zgrid, minimum, metadata, case):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    figure = Figure(figsize=(12, 9), layout='constrained')
    FigureCanvasAgg(figure)
    spectrum, residual, likelihood = figure.subplots(3, 1, gridspec_kw={'height_ratios': [2, 1, 1.5]})
    shown = np.where(usable, flux, np.nan) * 1.e6
    err = np.where(usable, error, np.nan) * 1.e6
    spectrum.plot(wave, shown, color='black', linewidth=.7, label='Measured aperture flux')
    spectrum.fill_between(wave, shown - err, shown + err, color='.8')
    spectrum.plot(wave, best['model'] * 1.e6, color='red', label=f"Galaxy model z={best['z']:.4f} ({case})")
    spectrum.set(xlabel='Wavelength (µm)', ylabel='fν (µJy)')
    spectrum.legend(fontsize=9)
    residual.plot(wave, np.where(usable, (flux - best['model']) / error, np.nan), color='black', linewidth=.7)
    residual.axhline(0, color='.5')
    residual.set(xlabel='Wavelength (µm)', ylabel='Residual / ERR')
    for name, chi2 in curves.items():
        likelihood.plot(zgrid, np.exp(-.5 * (chi2 - minimum)), label=name)
    likelihood.set(xlabel='Redshift', ylabel='Relative profile likelihood', ylim=(0, 1.05))
    likelihood.axvline(best['z'], color='.5', linestyle='--')
    likelihood.legend(title='Spectral LSF', fontsize=9)
    figure.suptitle(f"{path.stem}\ntrace_sig2={metadata['trace_sig2']}; non-flat={metadata.get('non-flat', 'unavailable')}%; galaxy-template hypothesis", fontsize=10)
    figure.savefig(path, dpi=150)
    figure.clear()
