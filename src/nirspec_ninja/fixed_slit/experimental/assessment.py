"""EXPERIMENTAL: write a compact index for human review of PRISM sources."""
from pathlib import Path
import re,json
from ..redshift import read_metadata
from .review_ratings import LABELS, PRIORITY, rating_for
from nirspec_ninja.fixed_slit.experimental.catalog_paths import metadata_path, fit_mask_path


def write_assessment(results, output_dir, total=None):
    output = Path(output_dir)
    settings = output / 'assessment_settings.json'
    minimum = json.loads(settings.read_text()).get('min_significance',20.) if settings.exists() else 20.
    decision_file = metadata_path(output,'human_review_decisions.json')
    decisions = json.loads(decision_file.read_text()).get('decisions',{}) if decision_file.exists() else {}
    ratings = LABELS
    total = len(results) if total is None else total
    fitted = sum(r['status'] == 'ok' for r in results)
    skipped = sum(r['status'] == 'skipped' for r in results)
    failed = sum(r['status'] == 'failed' for r in results)
    lines = ['# Fixed-slit PRISM source assessment', '',
             'We are looking for serendipitous sources with interesting science in JWST/NIRSpec fixed-slit PRISM spectra. '
             'These plots let a human inspect the source trace, background subtraction, spatial extent, and competing galaxy, star, and brown-dwarf fits. '
             'The classifications and redshifts are provisional suggestions, not confirmed identifications.', '',
             f'**Current sample:** {len(results)}/{total} processed; {fitted} have spectral assessments and {skipped} skipped and {failed} failed. '
             'Sources are ordered by human review: Unreviewed, Mask requested, Good, Skipped, then Bad. '
             'Within each rating, stellar fits precede galaxy fits ordered by redshift; skipped and failed sources follow fitted sources.', '',
             'Click a source ID for its review PNG, or **Extract** for the extraction/background PNG. '
             'Source IDs use date_Vvisit_aperture (for example, 2026-11-11_V09263005004_S200A1). '
             f'**sig2** is the updated trace-detection statistic (cut: >{minimum:g}; — when no supported extraction); **z_gal** is the best galaxy-fit redshift, even when a stellar template fits better. '
             '**Human review** is the saved reviewer rating; new fitted sources are Unreviewed. '
             'Unavailable, unrated spectra are Skipped and excluded from the review queue.', '',
             'Bad visits, Neptune visits beginning 1249, median glow scores >10, and visits with vetted confirmed/weak glow are excluded. '
             'Sky-contaminated wavelengths 1.03–1.14 and 3.15–3.45 µm are excluded from fits. '
             'CAL detector v2 runs before resampling within separate transverse groups; posthoc nod masking is disabled. '
             'Groups with fewer than three distinct nods skip detector rejection. Background rows are kept away from source wings. '
             'Source/background feature validation remains incomplete.', '',
             (f'[Screening ledger]({output / "screening_ledger.csv"}) · ' if (output / 'screening_ledger.csv').exists() else '')
             + f'[Run records]({metadata_path(output,'run_summary.json')})'
             + (f' · [Interactive review]({output / "REVIEW.html"})'
                if (output / 'REVIEW.html').exists() else '')
             + (f' · [Nod-artifact examples]({output / "NOD_ARTIFACT_REPORT.md"})'
                if (output / 'NOD_ARTIFACT_REPORT.md').exists() else ''), '',
             '| Source | Human review | sig2 | Spatial | Best fit | z_gal |', '|---|---|---:|---|---|---:|']
    if any(r.get('analysis_mode') == 'existing_extractions' for r in results):
        lines[8] = ('Existing extracted source spectra are analyzed without re-extraction or pixel masking. '
                    f'Existing visit/glow exclusions and the corrected significance cut >{minimum:g} are applied. '
                    'Template/LSF fitting is limited to PRISM; other gratings are listed as skips. '
                    'Sky wavelengths 1.03–1.14 and 3.15–3.45 µm are excluded from fits. '
                    'Spatial review uses the extraction sidecar’s matching S2D when available. '
                    'Classifications and redshifts require human review.')
    if any(r.get('cal_preparation') for r in results):
        complete = sum(r.get('cal_preparation',{}).get('cal_artifacts',{}).get('status') == 'complete' for r in results)
        unsupported = sum(r.get('cal_preparation',{}).get('cal_artifacts',{}).get('status') == 'skipped' for r in results)
        lines[4] += f' CAL detection completed for {complete} selected groups and skipped for {unsupported} with insufficient nod evidence.'
    if any(r.get('skip_png') for r in results):
        lines[6] += ' **2D/background** opens an unsubtracted diagnostic for sources without a supported background/aperture; these sources have no extracted spectrum or redshift fit.'
    policy_file = metadata_path(output,'sample_policy.json')
    if policy_file.exists():
        policy = json.loads(policy_file.read_text())
        if 'minimum_selected_nod_exposure_s' in policy:
            lines[8] += (f" Minimum selected-nod exposure: {policy['minimum_selected_nod_exposure_s']:g} s "
                         '(SCI.XPOSURE; inclusive). Candidates without a selected-nod exposure remain unavailable entries.')
    def ordering(r):
        family = r.get('assessment', {}).get('best_family')
        rating = rating_for(r,decisions)
        return (PRIORITY.get(rating,0),
                2 if r['status'] != 'ok' else 0 if family in ('Star', 'Cool dwarf') else 1,
                r.get('galaxy_fit_z', 0.) if family == 'Galaxy' else 0., r['rank'])
    for r in sorted(results, key=ordering):
        name = Path(r['input']).name
        human = ratings.get(rating_for(r,decisions),'Unreviewed')
        vid = re.search(r'VID(\d{11})', name).group(1)
        slit = re.search(r'_(s\d+[ab]\d)_', name).group(1).upper()
        date = re.match(r'\d{4}-\d{2}-\d{2}_', name)
        label = f'{date.group(0) if date else ""}V{vid}_{slit}'
        source = Path(r['extraction']) if r.get('extraction') else None
        sig = float(read_metadata(source)['trace_sig2']) if source and source.exists() else r['trace_sig2']
        sig_text = '—' if not source and r.get('cal_preparation') else f'{sig:.1f}'
        if r['status'] != 'ok':
            link = (f'[{label}]({r["skip_png"]}) · 2D/background' if r.get('skip_png')
                    else f'[{label}]({source.with_suffix(".png")})' if source else label)
            status = ('Skipped: ' if r['status'] == 'skipped' else 'Failed: ') + r.get('reason','unspecified').replace('|','/')
            lines.append(f'| {link} | {human} | {sig_text} | {status} | — | — |')
            continue
        a = r['assessment']; family = a['best_family']; template = a['best_template']
        if family == 'Galaxy':
            model = 'Galaxy'
        else:
            temperature = re.search(r'(\d+)K', template)
            model = (f'{"Star" if family == "Star" else "Dwarf"} {temperature.group(1)} K'
                     if temperature else re.sub(r'\s*\[\d+\]$', '', template))
        spatial = a['morphology'] + ('*' if r.get('extraction_mode') == 'fixed' else '')
        link = f'[{label}]({r["png"]}) · [Extract]({source.with_suffix(".png")})'
        lines.append(f'| {link} | {human} | {sig_text} | {spatial} | {model} | {r["galaxy_fit_z"]:.3f} |')
    lines += ['', '*Fixed-aperture fallback. Extended means broader than the supplied PSF; a size beyond the fitted range is marked separately in the PNG. '
              'Neither a preferred template nor a small fit residual establishes the physical origin of a spectral feature.']
    output.mkdir(parents=True, exist_ok=True)
    report = output / 'ASSESSMENT.md'
    report.write_text('\n'.join(lines) + '\n')
    return report
