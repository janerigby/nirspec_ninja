"""Build a browsable extraction report/contact sheet for a CAL sample run."""
from collections import Counter
from pathlib import Path
import json
import math
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg


def report_cal_sample(output):
    output=Path(output)
    rows=json.loads((output/'cal_run_summary.json').read_text())
    counts=Counter(r['status'] for r in rows)
    good=[];groups_total=0;missing=[];artifact_status=Counter();added=0
    lines=['# CAL source extraction sample','',
           'Across-slit positions are rectified separately. Only the brightest eligible position is extracted.',
           'CAL detector v2 runs within each transverse group before resampling when three independent nod positions are available. The manifests record skips and settings.',
           'No redshift fits are made in this report.','',
           f"**Sample:** {len(rows)} selected sources; {counts['ok']} successful extractions; "
           f"{counts['no_supported_extraction']} without a supported extraction; {counts['failed']} failures; "
           f"{counts['skipped']} skipped.",'',
           '| Rank / source | Result | Groups | Products / reason |','|---|---|---:|---|']
    for r in rows:
        name=Path(r['cal']).stem.removesuffix('_cal')
        products=[];reason=r.get('reason','');number='—'
        if r.get('manifest') and Path(r['manifest']).exists():
            d=json.loads(Path(r['manifest']).read_text());groups=d['groups'];number=str(len(groups));groups_total+=len(groups)
            for group in groups:
                f=Path(group['fits']);products.append(f"[2D {group['group']}]({f})")
                artifacts=group.get('cal_artifacts',{})
                artifact_status[artifacts.get('status','not_recorded')]+=1
                if artifacts.get('report'):
                    a=json.loads(Path(artifacts['report']).read_text())
                    added+=a.get('newly_flagged_samples',0)
                extraction=group.get('extraction',{})
                if extraction.get('status')=='ok':
                    csv=Path(extraction['output']);png=csv.with_suffix('.png')
                    products.extend([f'[Extract]({png})',f'[CSV]({csv})'])
                    good.append((r['rank'],name,csv))
                elif group.get('selected'):
                    reason=extraction.get('reason','')
            if not any(g.get('selected') for g in groups):
                if all(g.get('coverage') in ('outside','edge') for g in groups):
                    reason='Old S2D source reference is outside/near the edge of every CAL slit footprint; source location needs inspection'
                else:
                    reason='No eligible position with a positive supported continuum measurement'
            products.append(f"[Record]({r['manifest']})")
        if r.get('reason')=='CAL input unavailable':missing.append(dict(rank=r['rank'],required_cal=Path(r['cal']).name))
        text=' · '.join(products)+(f' — {reason}' if reason else '')
        lines.append(f"| {r['rank']} {name} | {r['status']} | {number} | {text} |")
    pages=math.ceil(len(good)/12)
    overview_links=' · '.join(f'[Spectra page {i}](spectra_overview_page{i:02d}.png)' for i in range(1,pages+1))
    availability=f'{len(missing)} missing CAL inputs' if missing else 'No missing CAL inputs'
    lines[7:7]=['', f'**Saved 2D groups:** {groups_total}. CAL detector completed for {artifact_status["complete"]} groups; skipped for {artifact_status["skipped"]}; added {added} detector-sample exclusions.', '', overview_links, '', f'**{availability}.** [CAL availability list](missing_cal_inputs.csv)','']
    pd.DataFrame(missing,columns=['rank','required_cal']).to_csv(output/'missing_cal_inputs.csv',index=False)
    for page,start in enumerate(range(0,len(good),12),1):
        selected=good[start:start+12]
        figure=Figure(figsize=(15,3.1*math.ceil(len(selected)/3)),layout='constrained');FigureCanvasAgg(figure)
        axes=figure.subplots(math.ceil(len(selected)/3),3,squeeze=False)
        for ax,(rank,name,csv) in zip(axes.flat,selected):
            f=pd.read_csv(csv,comment='#');ax.plot(f.wave,f.fnu*1e6,color='black',lw=.8)
            ax.fill_between(f.wave,(f.fnu-f.fnu_err)*1e6,(f.fnu+f.fnu_err)*1e6,color='.8',alpha=.6)
            ax.axhline(0,color='.5',lw=.5)
            ax.set(title=f"{rank}: {name.split('_')[1]} / {name.split('_')[2].upper()}",xlabel='Wavelength (µm)',ylabel='fν (µJy)')
            finite=np.isfinite(f.fnu)
            if finite.any():
                lo,hi=np.nanpercentile(f.fnu[finite]*1e6,[1,99]);span=max(hi-lo,.01)
                ax.set_ylim(min(0,lo-.1*span),hi+.2*span)
        for ax in list(axes.flat)[len(selected):]:ax.set_visible(False)
        figure.suptitle(f'CAL source spectra — page {page}/{pages}; brightest transverse position; individual y scales')
        figure.savefig(output/f'spectra_overview_page{page:02d}.png',dpi=150)
        if page==1:figure.savefig(output/'spectra_overview.png',dpi=150)
        figure.clear()
    lines+=['','## Interpretation limits','',
            'These are extraction diagnostics, not confirmed source classifications or redshifts. Different panels use different flux scales; the overview limits may clip narrow peaks. Open each Extract link for the full source/background/mask figure.',
            'Groups without sufficient aperture/background coverage are reported rather than forced into a spectrum. Slit losses, slit-illumination wavelength shifts and resampling covariance remain uncorrected.',
            ('The other selected sources need the CAL files listed above. Their old S2Ds cannot restore source pixels already rejected during combination.' if missing else
             'Matching CALs are available for every selected source. Skips and unsupported extractions reflect source-reference or extraction limitations, not missing CAL files.')]
    (output/'REPORT.md').write_text('\n'.join(lines)+'\n')
    return dict(counts=dict(counts),groups=groups_total,report=str(output/'REPORT.md'))
