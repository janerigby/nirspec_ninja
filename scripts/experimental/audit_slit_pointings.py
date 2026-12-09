"""Measure pointing spans from input slit sky footprints for the assessment sample."""
import argparse,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits


def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('assessment',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 rows=json.loads((a.assessment/'run_summary.json').read_text());inputs=json.loads((a.assessment/'assessment_inputs.json').read_text());lookup={r['rank']:r for r in inputs};results=[]
 for r in rows:
  path=lookup[r['rank']]['s2d']
  with fits.open(path) as h:
   t=h['HDRTAB'].data;polygons=[]
   for region in t['S_REGION']:
    vals=np.array([float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',region)])
    polygons.append(vals.reshape(-1,2))
   polygons=np.array(polygons);origin=polygons[0].mean(axis=0);xy=(polygons-origin)*[np.cos(np.deg2rad(origin[1]))*3600,3600]
   edges=np.roll(xy[0],-1,axis=0)-xy[0];along=edges[np.argmax(np.linalg.norm(edges,axis=1))];along/=np.linalg.norm(along);across=np.array([-along[1],along[0]])
   centers=xy.mean(axis=1);u=centers@across;v=centers@along;width=np.ptp(xy[0]@across)
   # Count distinct transverse positions, allowing 0.03 arcsec numerical/pointing scatter.
   groups=[]
   for x in sorted(u):
    if not groups or x-groups[-1]>.03:groups.append(float(x))
   results.append(dict(rank=r['rank'],source=Path(path).stem,visit=h[0].header.get('VISIT_ID'),slit=h['SCI'].header.get('SLTNAME'),exposures=len(t),across_span_arcsec=float(np.ptp(u)),along_span_arcsec=float(np.ptp(v)),slit_width_arcsec=float(width),across_positions=len(groups),span_exceeds_slit_width=bool(np.ptp(u)>width+.03),s2d=path))
 a.output.parent.mkdir(parents=True,exist_ok=True);pd.DataFrame(results).to_csv(a.output,index=False)
 f=pd.DataFrame(results);print('SOURCES',len(f),'VISITS',f.visit.nunique());print('across >0.1 arcsec',int((f.across_span_arcsec>.1).sum()),'span wider than slit',int(f.span_exceeds_slit_width.sum()));print(f[['rank','visit','slit','across_span_arcsec','slit_width_arcsec','across_positions']].sort_values('across_span_arcsec',ascending=False).to_string(index=False))
if __name__=='__main__':main()
