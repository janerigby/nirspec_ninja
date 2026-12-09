"""EXPERIMENTAL: Compact PRISM templates from the user's local Bobcat 2018 tar archive.

No download or archive extraction. Store flux-conserving F_lambda bin means;
these are finely sampled spectra, not spectra convolved with an instrumental LSF.
"""
from pathlib import Path
from types import SimpleNamespace
import gzip
import hashlib
import io
import json
import re
import tarfile

import numpy as np
from scipy.integrate import cumulative_trapezoid

DEFAULT_ARCHIVE = Path.home() / 'AI_experiments/References_and_Tools/spectra.tar'
DEFAULT_CACHE = Path.home() / 'AI_experiments/Temp/nirspec_ninja_templates/bobcat2018_prism.npz'
CACHE_VERSION = 1
SAMPLING_R = 4000
MEMBER_PATTERN = re.compile(r'spectra/sp_t(\d+)g(\d+)nc_m([+-]?\d+\.\d+)\.gz$')


def read_member(archive, member):
    """Return ascending microns and F_lambda per Angstrom, plus header values."""
    raw = gzip.decompress(archive.extractfile(member).read())
    header = raw.splitlines()[0].decode()
    values = [float(v) for v in header.split()[:8]]
    wave, fnu = np.loadtxt(io.BytesIO(raw), skiprows=2).T
    order = np.argsort(wave)
    wave, fnu = wave[order], fnu[order]
    if (np.any(~np.isfinite(wave)) or np.any(wave <= 0) or np.any(np.diff(wave) <= 0)
            or np.any(~np.isfinite(fnu)) or np.any(fnu < 0)):
        raise ValueError(f'Invalid Bobcat spectrum: {member.name}')
    return wave, fnu * 2.99792458e18 / (wave * 1.e4) ** 2, values


def bin_mean(wave, flux, edges):
    """Integrate the piecewise-linear native spectrum, including bin edges."""
    if edges[0] < wave[0] or edges[-1] > wave[-1]:
        raise ValueError('Bobcat spectrum does not cover cache bins')
    # Cumulative trapezoids evaluated with exact partial-interval integrals,
    # rather than linearly interpolating the cumulative integral itself.
    cumulative = cumulative_trapezoid(flux, wave, initial=0.)
    idx = np.minimum(np.searchsorted(wave, edges, side='right') - 1, len(wave) - 2)
    dx = edges - wave[idx]
    slope = (flux[idx + 1] - flux[idx]) / (wave[idx + 1] - wave[idx])
    integral = cumulative[idx] + flux[idx] * dx + .5 * slope * dx ** 2
    return np.diff(integral) / np.diff(edges)


def load_bobcat_templates(archive_path=DEFAULT_ARCHIVE, cache_path=DEFAULT_CACHE):
    """Build/reuse a validated cache; fail clearly if the archive is absent.

    Hash the archive to invalidate replaced files. Labels use log(g) in cgs;
    the native filename/header gravity is in m/s². Each model is fitted alone.
    """
    archive_path, cache_path = Path(archive_path).expanduser(), Path(cache_path).expanduser()
    digest = hashlib.sha256()
    with archive_path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 ** 2), b''):
            digest.update(block)
    signature = dict(version=CACHE_VERSION, archive_sha256=digest.hexdigest(), sampling_R=SAMPLING_R,
                     range_um=[.5, 5.8], flux_unit='erg/cm2/s/Angstrom',
                     rebinning='piecewise-linear native F_lambda integrals / bin width')
    cached = False
    if cache_path.exists():
        try:
            with np.load(cache_path, allow_pickle=False) as stored:
                provenance = json.loads(str(stored['provenance']))
                if all(provenance.get(k) == v for k, v in signature.items()):
                    wave, flux = stored['wave'].copy(), stored['flux'].copy()
                    names = stored['names'].tolist()
                    if flux.shape != (len(names), len(wave)) or not np.isfinite(flux).all():
                        raise ValueError('Invalid cache dimensions/flux')
                    cached = True
        except (ValueError, KeyError, OSError):
            cached = False
    if not cached:
        edges = np.exp(np.linspace(np.log(.5), np.log(5.8),
                                   int(np.ceil(SAMPLING_R * np.log(5.8 / .5))) + 1))
        wave = (edges[:-1] + edges[1:]) / 2 * 1.e4
        names, arrays, members = [], [], []
        with tarfile.open(archive_path) as archive:
            for member in archive.getmembers():
                match = MEMBER_PATTERN.fullmatch(member.name)
                if not match or not member.isfile():
                    continue
                temperature, gravity, metallicity = map(float, match.groups())
                native_wave, native_flux, header = read_member(archive, member)
                if (not np.isclose(temperature, header[0], rtol=0., atol=1.)
                        or not np.isclose(metallicity, header[5])
                        or not np.isclose(gravity, header[1], rtol=.005, atol=1.)):
                    raise ValueError(f'Filename/header mismatch: {member.name}')
                # Filenames truncate/round gravity (e.g. g17 vs 18 m/s²).
                # Preserve the actual header gravity for labels and provenance.
                gravity = header[1]
                nominal_temperature = temperature
                temperature = header[0]  # Five models differ by 1 K from filenames.
                names.append(f'Bobcat {temperature:g}K logg={np.log10(gravity * 100):.2f} [M/H]={metallicity:g}')
                arrays.append(bin_mean(native_wave, native_flux, edges).astype(np.float32))
                members.append(dict(name=member.name, teff_K=temperature, gravity_m_s2=gravity,
                                    nominal_teff_K=nominal_temperature,
                                    logg_cgs=float(np.log10(gravity * 100)), metallicity=metallicity,
                                    native_range_um=[float(native_wave[0]), float(native_wave[-1])]))
                if len(names) % 50 == 0:
                    print(f'Bobcat cache: {len(names)} spectra read', flush=True)
        if not names or len(set(names)) != len(names):
            raise ValueError('Empty or duplicate Bobcat model grid')
        flux = np.array(arrays)
        provenance = dict(signature, members=members, count=len(names),
                          limitations='cloud-free nc, supplied archive metallicities only; not a mass inference',
                          release='Bobcat 2018 designation supplied by user')
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        # Atomic replacement prevents incomplete caches after interrupted builds.
        import tempfile
        with tempfile.NamedTemporaryFile(dir=cache_path.parent, suffix='.npz', delete=False) as handle:
            temporary = Path(handle.name)
        try:
            np.savez_compressed(temporary, wave=wave, flux=flux, names=np.array(names),
                                provenance=json.dumps(provenance))
            temporary.replace(cache_path)
        finally:
            temporary.unlink(missing_ok=True)
    templates = {name: SimpleNamespace(wave=wave, flux=values.astype(float))
                 for name, values in zip(names, flux)}
    return templates, dict(provenance, archive=str(archive_path.resolve()),
                           cache=str(cache_path.resolve()), cache_reused=cached)
