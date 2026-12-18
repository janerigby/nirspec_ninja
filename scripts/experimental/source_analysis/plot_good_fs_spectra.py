#!/usr/bin/env python3
"""Plot human-approved FS spectra in panels, ordered by fitted galaxy redshift."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from nirspec_ninja.fixed_slit.source_review import prepare_spectrum, spectrum_display_limits, galaxy_line_guides, _continuum_asset


def leading_continuum_attenuation(diagnostic, table):
    """A_V of the leading integrated-fnu continuum, matching the review legend.

    This is a template attribute, not an inferred attenuation of the mixture.
    """
    best=diagnostic['fits']['Galaxy']['best']
    wave=table.wave.to_numpy(float);rest=wave*1.e4/(1+best['z'])
    used=table.Galaxy_used.to_numpy(bool)&np.isfinite(rest)&(rest>1216.)
    components=[]
    for name,coefficient in zip(best['templates'],best['coefficients']):
        if coefficient<=0 or name.startswith('line '):continue
        if not Path(name).is_file():raise FileNotFoundError(name)
        tw,tf,av=_continuum_asset(name)
        contribution=coefficient*np.interp(rest,tw,tf,left=0.,right=0.)*rest**2
        integral=float(np.trapezoid(np.where(used,contribution,0.),wave))
        components.append((integral,av,name))
    if not components:return None
    total=sum(c[0] for c in components)
    value,av,name=max(components,key=lambda c:c[0])
    if av is None or total<=0:return None
    return dict(leading_continuum_av_mag=av,leading_continuum_template=name,
                leading_continuum_fraction=value/total)


def mark_features(ax, redshift, show_hei=False):
    """Show expected positions; group close lines to keep small panels legible."""
    guides = galaxy_line_guides(redshift, .6, 5.3)
    groups = []
    for name, position in guides:
        ax.axvline(position, color='#286caa', ls='--', lw=.65, alpha=.65, zorder=1)
        if name in ('Paγ', 'Brγ', '[S II]') or (name=='He I' and not show_hei):
            continue
        if name=='He I':name='He I 1.0833'
        if name == 'Hα+[N II]':
            name = 'Hα'
        if groups and position - groups[-1][0][1] < .13:
            groups[-1].append((name, position))
        else:
            groups.append([(name, position)])
    for group in groups:
        label = ' / '.join(dict.fromkeys(name for name, _ in group))
        position = np.mean([position for _, position in group])
        ax.text(position, .98, label, transform=ax.get_xaxis_transform(),
                rotation=90, ha='center', va='top', fontsize=6.5, color='#205a90',
                bbox=dict(facecolor='white', edgecolor='none', alpha=.75, pad=.5))
    balmer = .3646 * (1 + redshift)
    if .6 <= balmer <= 5.3:
        ax.axvline(balmer, color='#c46616', ls=':', lw=1.1, zorder=2)
        ax.text(balmer, .035, 'Balmer break', transform=ax.get_xaxis_transform(),
                rotation=90, ha='right', va='bottom', fontsize=6.5, color='#a34b08',
                bbox=dict(facecolor='white', edgecolor='none', alpha=.75, pad=.5))
    return dict(emission_lines_observed_um=guides, balmer_break_observed_um=balmer)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assessment', type=Path)
    parser.add_argument('--decisions', type=Path, required=True)
    parser.add_argument('--columns', type=int, default=4)
    parser.add_argument('--groups', type=Path, help='Saved visual emission-line group assignments')
    parser.add_argument('--max-exposure', type=float, help='Include only selected-group XPOSURE strictly below this many seconds')
    parser.add_argument('--top-exposure', type=int, help='Plot this many highest selected-nod exposure products')
    parser.add_argument('--top-attenuation', type=int, help='Plot Good galaxy sources with highest leading-continuum template A_V')
    parser.add_argument('--galaxy-only', action='store_true', help='Require preferred spectral family Galaxy')
    parser.add_argument('--order', choices=['redshift','exposure','ew','fnu','attenuation'], default='redshift')
    parser.add_argument('--only-group', choices=['strong','without_strong'], help='Render one group from --groups separately')
    parser.add_argument('--metrics', type=Path, help='Metrics CSV with rough rest-frame EW: Hα blend → [O III]+Hβ → other detected line')
    parser.add_argument('--show-hei', action='store_true', help='Label the redshifted He I 1.0833 micron guide')
    args = parser.parse_args()
    if args.columns < 1:
        parser.error('columns must be positive')
    if args.top_attenuation is not None:
        if args.top_attenuation<1:parser.error('top-attenuation must be positive')
        if args.top_exposure or args.groups:parser.error('top-attenuation cannot be combined with top-exposure or groups')
        args.galaxy_only=True;args.order='attenuation'
    output = args.assessment.resolve()
    records = sorted(json.loads((output/'run_summary.json').read_text()),key=lambda r:r['rank'])
    decisions = json.loads(args.decisions.read_text())
    metrics = pd.read_csv(args.metrics).set_index('source').to_dict('index') if args.metrics else {}
    ids = [Path(r['input']).stem for r in records]
    dataset = hashlib.sha256(json.dumps(ids).encode()).hexdigest()
    if decisions.get('dataset') != dataset:
        raise ValueError('Review decisions do not match the assessment sample')
    selected = [r for r in records if decisions['decisions'].get(Path(r['input']).stem,{}).get('status')=='good']
    if args.galaxy_only:selected=[r for r in selected if r['assessment']['best_family']=='Galaxy']
    attenuations={}
    if args.order=='attenuation':
        for record in selected:
            png=Path(record['png'])
            value=leading_continuum_attenuation(json.loads(png.with_suffix('.json').read_text()),pd.read_csv(png.with_suffix('.csv')))
            if value:attenuations[record['rank']]=value
        selected=[r for r in selected if r['rank'] in attenuations]
        # Equal template A_V values are tied; use redshift then source identity.
        selected.sort(key=lambda r:(-attenuations[r['rank']]['leading_continuum_av_mag'],r['galaxy_fit_z'],r['input']))
        if args.top_attenuation:selected=selected[:args.top_attenuation]
    exposures = {}
    if selected:
        if args.max_exposure is not None and (not math.isfinite(args.max_exposure) or args.max_exposure<=0):
            parser.error('max-exposure must be finite and positive')
        for record in selected:
            diagnostic=json.loads(Path(record['png']).with_suffix('.json').read_text())
            value=diagnostic.get('xposure')
            if value is None or not math.isfinite(float(value)):
                raise ValueError(f'Missing selected-group integration time: {record["input"]}')
            exposures[record['rank']]=float(value)
        if args.max_exposure is not None:selected=[r for r in selected if exposures[r['rank']]<args.max_exposure]
    if args.top_exposure is not None:
        if args.top_exposure<1:parser.error('top-exposure must be positive')
        selected=sorted(selected,key=lambda r:(-exposures[r['rank']],r['input']))[:args.top_exposure]
    if not selected or any(r['status']!='ok' or not math.isfinite(r['galaxy_fit_z']) for r in selected):
        raise ValueError('Need good sources with successful finite redshift fits')
    if args.order in ('ew','fnu'):
        if not args.metrics:parser.error('EW/fnu ordering requires --metrics')
        def ew_order(record):
            name=Path(record['input']).name
            match=re.match(r'(\d{4}-\d{2}-\d{2})_VID(\d{11})_(s\d+[ab]\d)_',name)
            label=f'{match[1]}_V{match[2]}_{match[3].upper()}'
            field='ew_rest_A' if args.order=='ew' else 'median_fnu_2p5_3p5_ujy'
            value=metrics[label][field]
            return (not np.isfinite(value),-value if np.isfinite(value) else 0.,record['rank'])
        selected.sort(key=ew_order)
    elif args.order!='attenuation':
        selected.sort(key=(lambda r:(-exposures[r['rank']],r['input'])) if args.order=='exposure' else (lambda r:(r['galaxy_fit_z'],r['rank'])))
    grouping = json.loads(args.groups.read_text()) if args.groups else None
    if grouping:
        assignments = grouping['groups']
        if any(assignments.get(Path(r['input']).stem) not in ('strong','without_strong') for r in selected):
            raise ValueError('Every selected source needs a valid emission-line group')
        if args.only_group:selected=[r for r in selected if assignments[Path(r['input']).stem]==args.only_group]
        sections = [(grouping.get('section_labels',{}).get(key,label),[r for r in selected if assignments[Path(r['input']).stem]==key],key)
                    for key,label in [('strong','a) Galaxies with strong emission lines'),
                                      ('without_strong','b) Galaxies without strong emission lines')] if not args.only_group or key==args.only_group]
    else:
        if args.only_group:parser.error('only-group requires groups')
        sections = [('',selected,'all')]
    heights = [max(1,math.ceil(len(records)/args.columns)) for _,records,_ in sections]
    fig = Figure(figsize=(4.4*args.columns,2.8*sum(heights)+1.1+.5*len(sections)),layout='constrained')
    FigureCanvasAgg(fig)
    subfigures = fig.subfigures(len(sections),1,height_ratios=heights,squeeze=False).flat
    panels = []
    for subfig,(label,section,key),height in zip(subfigures,sections,heights):
        axes = subfig.subplots(height,args.columns,sharex=True,squeeze=False)
        if label:
            section_order={'redshift':'increasing redshift','exposure':'decreasing exposure time','ew':'decreasing rest-frame EW','fnu':'decreasing median fν near 3 µm'}[args.order]
            subfig.suptitle(f'{label} ({len(section)}) · {section_order}',fontsize=14,weight='bold')
        panels.extend((ax,record,key) for ax,record in zip(axes.flat,section))
        for ax in list(axes.flat)[len(section):]:ax.set_visible(False)
    manifest = []
    for ax,record,group in panels:
        png = Path(record['png'])
        table = pd.read_csv(png.with_suffix('.csv'))
        diagnostic = json.loads(png.with_suffix('.json').read_text())
        # Reconstruct bin edges to verify every requested interval was applied.
        original = pd.read_csv(diagnostic['input'],comment='#')
        wave,_,_,edges,_ = prepare_spectrum(original)
        usable = table.usable.to_numpy(bool)
        for mask in decisions['decisions'][Path(record['input']).stem]['masks']:
            overlaps = (edges[:,1]>=mask['lo']) & (edges[:,0]<=mask['hi'])
            if usable[overlaps].any():
                raise ValueError(f'Unapplied mask for {record["input"]}: {mask}')
        flux,error = table.fnu.to_numpy(float)*1.e6,table.fnu_err.to_numpy(float)*1.e6
        keep = usable & np.isfinite(flux) & np.isfinite(error)
        shown,err = np.where(keep,flux,np.nan),np.where(keep,error,np.nan)
        excluded = np.isfinite(flux) & np.isfinite(error) & ~usable
        ax.plot(wave,np.where(excluded,flux,np.nan),color='#c5c5c5',lw=.8,zorder=2)
        ax.fill_between(wave,shown-err,shown+err,color='#aebbc7',alpha=.4,lw=0)
        ax.plot(wave,shown,color='#182f40',lw=.8)
        lower,upper = spectrum_display_limits(flux,error,keep)
        ax.set_ylim(lower,upper+.45*(upper-lower))
        ax.set_xlim(.6,5.3)
        markers = mark_features(ax,record['galaxy_fit_z'],show_hei=args.show_hei)
        ax.set_xticks([1,2,3,4,5])
        ax.axhline(0,color='.65',lw=.5,zorder=0)
        ax.tick_params(labelsize=8,labelbottom=True)
        ax.set_xlabel('Observed wavelength (µm)',fontsize=8)
        ax.spines[['top','right']].set_visible(False)
        name=Path(record['input']).name
        visit=re.search(r'VID(\d{11})',name).group(1)
        slit=re.search(r'_(s\d+[ab]\d)_',name).group(1).upper()
        time_label=f" · {exposures[record['rank']]/1000:.1f} ks" if record['rank'] in exposures else ''
        ew_label=''
        metric=metrics.get(f'{name[:10]}_V{visit}_{slit}')
        if args.metrics:
            if metric is None:raise ValueError(f'Missing EW metrics for {name}')
            ew=metric['ew_rest_A']
            if np.isfinite(ew):
                flagged=pd.notna(metric.get('ew_quality_notes')) and bool(str(metric.get('ew_quality_notes')).strip())
                ew_label=f"\nEW₀ ≈ {ew:,.0f} Å{'*' if flagged else ''} · {metric['ew_feature']}"
            else:ew_label='\nEW₀ unavailable'
        fnu_label=f"\nMedian fν (2.5–3.5 µm) = {metric['median_fnu_2p5_3p5_ujy']:.3g} µJy" if args.order=='fnu' else ''
        av=attenuations.get(record['rank'])
        av_label=f"\nLeading continuum Aᵥ = {av['leading_continuum_av_mag']:.1f} mag ({av['leading_continuum_fraction']:.0%} of continuum)" if av else ''
        ax.set_title(f"{name[:10]} · {slit}\nV{visit} · z_gal = {record['galaxy_fit_z']:.3f}{time_label}{av_label}{ew_label}{fnu_label}",fontsize=9,loc='left',pad=5)
        manifest.append(dict(rank=record['rank'],source=name,galaxy_fit_z=record['galaxy_fit_z'],
                             extraction=diagnostic['input'],extraction_sha256=diagnostic['input_sha256'],
                             review_csv=str(png.with_suffix('.csv')),fit_exclusions_um=diagnostic['fit_exclusions_um'],
                             markers=markers,emission_group=group,
                             xposure_s=exposures.get(record['rank']),
                             attenuation=av,
                             ew_feature=metric.get('ew_feature') if metric and pd.notna(metric.get('ew_feature')) else None,
                             ew_observed_wavelengths_um=metric.get('ew_observed_wavelengths_um') if metric and pd.notna(metric.get('ew_observed_wavelengths_um')) else None,
                             rough_rest_ew_A=float(metric['ew_rest_A']) if metric and np.isfinite(metric['ew_rest_A']) else None,
                             median_fnu_2p5_3p5_ujy=float(metric['median_fnu_2p5_3p5_ujy']) if metric and np.isfinite(metric['median_fnu_2p5_3p5_ujy']) else None))
    time_title=f' · XPOSURE < {args.max_exposure:g} s' if args.max_exposure is not None else ''
    figure_title=(f'{len(selected)} Good galaxy spectra with highest XPOSURE' if args.galaxy_only else f'{len(selected)} Good spectra with highest XPOSURE') if args.top_exposure else f'{len(selected)} fixed-slit spectra marked good{time_title}'
    if args.top_attenuation:figure_title=f'{len(selected)} Good galaxy spectra with highest leading-continuum Aᵥ'
    fig.suptitle(figure_title,fontsize=15,weight='bold')
    fig.supxlabel('Observed wavelength (µm)',fontsize=12)
    fig.supylabel('Flux density (µJy) · independent vertical scales',fontsize=12)
    order_note={'attenuation':'Decreasing leading-continuum template Aᵥ; ties by increasing redshift','exposure':'Decreasing exposure time','redshift':'Increasing redshift within each section','ew':'Decreasing rest-frame EW; unavailable measurements last','fnu':'Decreasing median fν over 2.5–3.5 µm; brightest first'}[args.order]
    fig.text(.5,-.04,'Blue dashed: expected emission features. Orange dotted: Balmer break (3646 Å). Positions use provisional galaxy-fit redshifts.\n'+order_note+'; left → right, top → bottom. Light-grey spectra: excluded bins. Uncertainty bands: ±1σ.'
             + ('\nEmission-line groups are provisional visual assignments.' if grouping else '')
             + ('\nAᵥ belongs to the leading FSPS continuum template; it is not a fitted extinction of the full mixture.' if attenuations else '')
             + ('\nEW₀: rough rest-frame EW: Hα blend → [O III]+Hβ → other detected line, using z_gal. *Flagged local line fit; inspect before interpreting.' if args.metrics else ''),ha='center',fontsize=10)
    prefix=output/('good_spectra_emission_sections' if grouping else 'good_spectra_redshift_order')
    if args.only_group:prefix=prefix.with_name(prefix.name+'_'+args.only_group)
    if args.top_exposure is not None:prefix=output/f'top{args.top_exposure}_good_{"galaxy_" if args.galaxy_only else ""}spectra_xposure'
    if args.top_attenuation is not None:prefix=output/f'top{args.top_attenuation}_good_galaxy_spectra_attenuation'
    if args.max_exposure is not None:prefix=prefix.with_name(prefix.name+f'_texp_lt_{args.max_exposure:g}s')
    fig.savefig(prefix.with_suffix('.png'),dpi=170,bbox_inches='tight',facecolor='white')
    fig.savefig(prefix.with_suffix('.svg'),bbox_inches='tight',facecolor='white')
    prefix.with_suffix('.json').write_text(json.dumps(dict(decisions=str(args.decisions.resolve()),
        decisions_sha256=hashlib.sha256(args.decisions.read_bytes()).hexdigest(),
        count=len(selected),order='row-major '+args.order,
        grouping=grouping,max_exposure_s=args.max_exposure,top_exposure_count=args.top_exposure,
        top_attenuation_count=args.top_attenuation,
        galaxy_only=args.galaxy_only,sources=manifest),indent=2)+'\n')
    print(prefix.with_suffix('.png'))
    print(f'{len(selected)} sources; z={min(r['galaxy_fit_z'] for r in selected):.3f}–{max(r['galaxy_fit_z'] for r in selected):.3f}')


if __name__=='__main__':
    main()
