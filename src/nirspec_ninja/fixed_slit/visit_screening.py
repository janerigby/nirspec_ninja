"""EXPERIMENTAL: Visit-level science-sample exclusions, with reproducible screening provenance."""
from pathlib import Path
import hashlib
import re
import math

DEFAULT_REJECT_FILE = Path.home() / 'AI_experiments/Temp/PRISM_L3files_bad_obs_visit_ids.txt'
DEFAULT_GLOW_FILE = Path.home() / 'AI_experiments/Temp/prism_vetted_glow3.txt'
ADDITIONAL_REJECTS = {
    'V01960012001': 'bright GMC',
    'V02957003001': 'visit listed as failed on status page',
    'V08976002001': 'visit listed as failed on status page',
    'V07076023001': 'obviously bad data; solar weather suspected by user',
}
REJECT_VISIT_PREFIXES = {'V1249': 'Neptune targets; user requested exclusion of visit IDs beginning 1249'}


def visit_id(value):
    match = re.search(r'(?:VID|V)(\d{11})(?!\d)', str(value))
    if match is None:
        match = re.search(r'jw(\d{11})_', str(value))
    return 'V' + match.group(1) if match else None


def load_visit_screen(path=DEFAULT_REJECT_FILE, glow_path=DEFAULT_GLOW_FILE):
    path = Path(path).expanduser()
    raw = path.read_bytes()
    entries = {}
    for number, line in enumerate(raw.decode().splitlines(), 1):
        text = line.split('#', 1)[0].strip()
        if not text:
            continue
        value = text.split()[0]
        normalized = visit_id(value)
        if normalized is None:
            raise ValueError(f'Invalid visit entry at {path}:{number}: {value}')
        entries.setdefault(normalized, []).append(value)
    glow_path = Path(glow_path).expanduser()
    glow_raw = glow_path.read_bytes()
    glow_entries = {}
    for number, line in enumerate(glow_raw.decode().splitlines(), 1):
        fields = line.split('#', 1)[0].split()
        if not fields or fields[0] == 'filename':
            continue
        if len(fields) != 2:
            raise ValueError(f'Invalid glow entry at {glow_path}:{number}')
        filename, judgement = fields
        if judgement not in ('confirmed_glow', 'weak_glow'):
            continue
        normalized = visit_id(filename)
        if normalized is None:
            raise ValueError(f'Invalid glow visit at {glow_path}:{number}')
        glow_entries.setdefault(normalized, []).append(dict(filename=filename, human_judgement=judgement))
    return dict(file=str(path.resolve()), sha256=hashlib.sha256(raw).hexdigest(),
                file_entries=entries, additional_rejects=ADDITIONAL_REJECTS.copy(),
                reject_visit_prefixes=REJECT_VISIT_PREFIXES.copy(),
                glow_file=str(glow_path.resolve()), glow_file_sha256=hashlib.sha256(glow_raw).hexdigest(),
                glow_entries=glow_entries, max_glow_score_med=10.)


def median_glow_record(metadata):
    """CSV glow_score_med is the propagated FITS GLOAMED keyword."""
    raw = metadata.get('glow_score_med', metadata.get('GLOAMED'))
    try:
        score = float(raw)
    except (ValueError, TypeError):
        score = None
    if score is not None and not math.isfinite(score):
        score = None
    return dict(glow_score_med=score, glow_score_available=score is not None,
                rejected=score is not None and score > 10.,
                reasons=[f'median glow score {score:g} > 10'] if score is not None and score > 10. else [])


def visit_screen_record(filename, policy, metadata=None):
    normalized = visit_id(Path(filename).name)
    reasons = []
    entries = policy['file_entries'].get(normalized, [])
    if entries:
        reasons.append('hand-vetted reject list')
    if normalized in policy['additional_rejects']:
        reasons.append(policy['additional_rejects'][normalized])
    matched_prefixes = [prefix for prefix in policy.get('reject_visit_prefixes', {})
                        if normalized and normalized.startswith(prefix)]
    reasons.extend(policy['reject_visit_prefixes'][prefix] for prefix in matched_prefixes)
    glow_matches = policy.get('glow_entries', {}).get(normalized, [])
    reasons.extend(sorted({f"vetted glow: {entry['human_judgement']}" for entry in glow_matches}))
    glow = median_glow_record(metadata or {})
    reasons.extend(glow['reasons'])
    return dict(visit=normalized, rejected=bool(reasons), reasons=reasons,
                matched_entries=entries, matched_prefixes=matched_prefixes,
                glow_matches=glow_matches, glow_file=policy.get('glow_file'),
                glow_file_sha256=policy.get('glow_file_sha256'),
                glow_score_med=glow['glow_score_med'], glow_score_available=glow['glow_score_available'],
                reject_file=policy['file'], reject_file_sha256=policy['sha256'])
