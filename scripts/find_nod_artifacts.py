#!/usr/bin/env python3
"""Inspect S2Ds for compact nod-repeated artifacts; write JSON, never edit FITS."""
import argparse,json,sys
from pathlib import Path
from astropy.io import fits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nirspec_ninja.fixed_slit.nod_artifacts import mask_from_hdus

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();source=args.input.expanduser();paths=[source] if source.is_file() else sorted(source.rglob('*s2d.fits'));results=[]
    for path in paths:
        try:
            with fits.open(path,memmap=False) as h:mask,report=mask_from_hdus(h)
            results.append(dict(input=str(path.resolve()),**report))
        except Exception as exc:results.append(dict(input=str(path.resolve()),status='failed',reason=str(exc)))
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(results,indent=2)+'\n')
    print(f'{len(results)} files; {sum(bool(r.get("masked_pixels")) for r in results)} with proposed masks')
    return int(any(r['status']=='failed' for r in results))

if __name__=='__main__':raise SystemExit(main())
