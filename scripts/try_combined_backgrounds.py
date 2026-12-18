"""Compare half-FS/half-dedicated backgrounds for 1241 and Sunburst.

Run with the JWST Python environment; supply the existing reduction root.
Reads saved reviewed pools and dedicated spectra, without reduction/subtraction.
"""
import argparse
from pathlib import Path

from nirspec_ninja.subtract_background.experimental_combined import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-root', type=Path, required=True)
    parser.add_argument('--targets', nargs='+', help='Override automatic target directory selection')
    parser.add_argument('--smoothing-factors', nargs='+', type=float, default=[1., .5, .25])
    args = parser.parse_args()
    root = args.output_root.expanduser().resolve()
    if args.targets:
        targets = [root / name for name in args.targets]
    else:
        targets = []
        for aliases in [('S1241', 'J1241+2219', 'WAZ'), ('SUNBURST',)]:
            found = [root / name for name in aliases if (root / name).is_dir()]
            if len(found) != 1:
                parser.error(f'Expected one target from {aliases}; found {found}. Supply --targets explicitly.')
            targets.extend(found)
    for target in targets:
        run(target, smoothing_factors=args.smoothing_factors)


if __name__ == '__main__':
    main()
