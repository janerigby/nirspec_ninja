"""Locations for background measurements, with legacy read compatibility."""
from pathlib import Path


def fs_background_root(fs_root, *, existing=False):
    root = Path(fs_root)
    canonical = root.parent / 'backgrounds' / 'FS'
    legacy = root / 'backgrounds'
    return legacy if existing and not canonical.exists() and legacy.is_dir() else canonical


def fs_root_for_group(directory):
    directory = Path(directory)
    if directory.parent.name == 'FS' and directory.parent.parent.name == 'backgrounds':
        return directory.parents[2] / 'FS'
    return directory.parent.parent


def dedicated_output(cube):
    cube = Path(cube)
    level3 = next((p for p in cube.parents if p.name == 'L3'), None)
    if level3 is not None:
        target = level3.parent
        return target / 'backgrounds' / 'dedicated_IFU' / target.name / cube.stem
    return cube.parent / (cube.stem + '_background')


def dedicated_spectra_root(directory):
    root = Path(directory)
    target = root.parent if root.name == 'L3' else root
    canonical = target / 'backgrounds' / 'dedicated_IFU'
    return canonical if canonical.is_dir() else root
