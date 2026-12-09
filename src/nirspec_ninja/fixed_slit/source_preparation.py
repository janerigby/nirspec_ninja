"""Prepare a source-only S2D from paired CALs, preserving background products.

Content-addressed outputs retain separate transverse groups and CAL-detector
provenance. Source CSV names stay unchanged through a canonical S2D filename.
"""
from pathlib import Path
import hashlib
import importlib.metadata
import json
import os
import tempfile


def _hash_file(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def _rewrite_paths(value, old, new):
    if isinstance(value, dict):
        return {k: _rewrite_paths(v, old, new) for k, v in value.items()}
    if isinstance(value, list):
        return [_rewrite_paths(v, old, new) for v in value]
    if isinstance(value, str) and value.startswith(old + os.sep):
        return new + value[len(old):]
    return value


def _require_source_rejection_policy(path):
    """Never reuse a source product that underwent generic Level3 rejection.

    CAL masks remain required. Generic rejection can clip an undersampled
    trace ridge even within one transverse group; see docs/experimental/
    FS_OUTLIER_REJECTION_POLICY.md. Final IVM resampling is unaffected.
    """
    from astropy.io import fits
    if fits.getheader(path).get('S_OUTLIR') != 'SKIPPED':
        raise ValueError(f'Discrete-source product must skip generic outlier rejection: {path}')


def prepare_source_s2d(infile, outdir, *, threshold=10., clip_nan=5,
                       cal_artifact_detection=True):
    """Return the selected CAL-derived S2D and source center, or an explicit skip.

    Requires the original paired *_cal.fits; never silently falls back to a
    combined S2D. Inputs and earlier cache generations are not modified.
    """
    from stdatamodels.jwst import datamodels
    from . import source_cal, cal_artifacts, spatial_diagnostics, source_detection
    infile = Path(infile).absolute()
    if not infile.name.endswith('_s2d.fits'):
        raise ValueError('CAL source preparation requires a standard *_s2d.fits input name')
    cal = infile.with_name(infile.name.removesuffix('_s2d.fits') + '_cal.fits')
    if not cal.is_file():
        raise FileNotFoundError(f'Default discrete-source extraction requires original CAL: {cal}; '
                                'use cal_based=False explicitly for legacy S2D-only extraction')
    settings = dict(threshold=threshold, clip_nan=clip_nan,
                    cal_artifact_detection=bool(cal_artifact_detection),
                    position_tolerance=.03, minimum_fraction=.25, best_only=True)
    provenance = dict(cal=str(cal), cal_sha256=_hash_file(cal), settings=settings,
        detector_parameters=dict(cal_artifacts.PARAMETERS),
        code_sha256={Path(m.__file__).name: _hash_file(m.__file__) for m in
                     (source_cal, cal_artifacts, spatial_diagnostics, source_detection)},
        runtime={name: importlib.metadata.version(name) for name in
                 ('jwst', 'stcal', 'stdatamodels', 'drizzle', 'gwcs')})
    provenance['code_sha256'][Path(__file__).name] = _hash_file(__file__)
    key = hashlib.sha256(json.dumps(provenance, sort_keys=True).encode()).hexdigest()[:24]
    parent = Path(outdir).resolve() / '_cal_source_s2d' / infile.stem
    target = parent / key
    manifest = target / 'source_preparation.json'
    if manifest.is_file():
        saved = json.loads(manifest.read_text())
        if saved['provenance'] != provenance:
            raise RuntimeError(f'Source cache provenance mismatch: {manifest}')
        if saved['status'] == 'ok' and not Path(saved['s2d']).is_file():
            raise FileNotFoundError(f'Incomplete source cache: {manifest}')
        if saved['status'] == 'ok':
            _require_source_rejection_policy(saved['s2d'])
        return saved
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.building-', dir=parent) as tmp:
        work = Path(tmp)
        report = source_cal.extract_source_cal(cal, work, source_id='source',
            extract_1d=False, **settings)
        selected = [r for r in report['groups'] if r['selected']]
        if len(selected) > 1:
            raise RuntimeError('Source preparation requires exactly one selected transverse group')
        saved = dict(status='skipped', reason='no supported source within a transverse group',
                     provenance=provenance, manifest=str(target/'source_cal_extraction.json'))
        if selected:
            group = selected[0]
            with datamodels.open(group['fits']) as model:
                model.save(work/infile.name)
            _require_source_rejection_policy(work/infile.name)
            saved.update(status='ok', reason=None, s2d=str(target/infile.name),
                         center_hint=group['source_center_row'],
                         cal_artifacts=group['cal_artifacts'])
        # All group products and diagnostics remain reviewable after atomic publication.
        for path in work.glob('*.json'):
            data = _rewrite_paths(json.loads(path.read_text()), str(work), str(target))
            path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
        saved = _rewrite_paths(saved, str(work), str(target))
        (work/'source_preparation.json').write_text(json.dumps(saved, indent=2, allow_nan=False)+'\n')
        try:
            os.replace(work, target)
        except OSError:
            # Another worker may have completed the identical content-addressed run.
            if not manifest.is_file():
                raise
            winner = json.loads(manifest.read_text())
            if winner['provenance'] != provenance:
                raise RuntimeError(f'Conflicting source cache: {manifest}')
            return winner
    return saved
