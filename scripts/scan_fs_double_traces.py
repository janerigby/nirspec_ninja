#!/usr/bin/env python3
"""Search Good-source S2Ds for additional positive spatial traces; experimental."""
from pathlib import Path
import argparse,json,hashlib,sys,warnings
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing as mp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'));sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from compare_fs_nod_trace_significance import extraction_slit
from nirspec_ninja.subtract_background.fs_background import spatial_pixel_mask
from nirspec_ninja.fixed_slit.experimental.double_traces import fit_geometry


def measure(row):
    slit,_=extraction_slit(row['cal_preparation']['s2d']);good,excluded=spatial_pixel_mask(slit,5);good &= ~excluded[:,None]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning);wave=np.nanmedian(np.where(good,slit.wavelength,np.nan),axis=0)
    result=fit_geometry(slit.brightness,slit.error,wave,good,row['cal_preparation']['center_hint'])
    return dict(source=Path(row['input']).stem,catalog_rank=row['rank'],s2d=row['cal_preparation']['s2d'],**result)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('catalog',type=Path);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=3);args=parser.parse_args();p=args.catalog.resolve();o=args.output.resolve();o.mkdir(parents=True,exist_ok=False);(o/'geometry').mkdir()
    rows=json.loads((p/'run_summary.json').read_text());d=json.loads((p/'human_review_decisions.json').read_text())['decisions'];selected=[r for r in rows if d[Path(r['input']).stem]['status']=='good'];results=[]
    (o/'selection.json').write_text(json.dumps(selected,indent=2)+'\n');(o/'protected_catalog_sha256.json').write_text(json.dumps({str(p/name):hashlib.sha256((p/name).read_bytes()).hexdigest() for name in ['run_summary.json','human_review_decisions.json','reports/FS_prism_sources_v1.0.csv']},indent=2)+'\n')
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('spawn')) as pool:
        for future in as_completed([pool.submit(measure,row) for row in selected]):
            result=future.result();results.append(result);(o/'geometry'/(result['source']+'.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
            if len(results)%10==0:print(len(results),'/',len(selected),'scanned',flush=True)
    table=pd.DataFrame(results).sort_values('scaled_delta_bic',ascending=False);table.to_csv(o/'scan.csv',index=False)
    print('Candidates',int(table.candidate.sum()),'of',len(table),flush=True)

if __name__=='__main__':main()
