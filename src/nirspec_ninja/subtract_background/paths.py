"""Canonical locations for active background measurements."""
import json
from pathlib import Path


def fs_background_root(fs_root, *, existing=False):
    root = Path(fs_root)
    canonical = root.parent / 'backgrounds' / 'FS'
    return canonical


def fs_root_for_group(directory):
    directory = Path(directory)
    if directory.parent.name == 'FS' and directory.parent.parent.name == 'backgrounds':
        return directory.parents[2] / 'FS'
    raise ValueError(f'Not a canonical FS group directory: {directory}')


def dedicated_output(cube):
    cube = Path(cube)
    level3 = next((p for p in cube.parents if p.name == 'L3'), None)
    if level3 is not None:
        target = level3.parent
        return target / 'backgrounds' / 'dedicated_IFU' / target.name / cube.stem
    return cube.parent / 'backgrounds' / 'dedicated_IFU' / cube.stem


def dedicated_spectra_root(directory):
    root = Path(directory)
    target = root.parent if root.name == 'L3' else root
    if root.name == 'L3':
        return target / 'backgrounds' / 'dedicated_IFU'
    if root.name == 'dedicated_IFU' and root.parent.name == 'backgrounds':
        return root
    if any(root.glob('*_smoothed_bkg.csv')):
        return root  # An explicitly supplied measurement directory.
    return target / 'backgrounds' / 'dedicated_IFU'


def spectrum_files(directory, pattern='*_bkg.csv'):
    """Read known product levels, never recurse through archived subtrees."""
    root = Path(directory)
    if root.parent.name == 'backgrounds' and root.name == 'FS':
        manifest = root.parent.parent / 'FS/background_groups.json'
        if manifest.is_file():
            groups = json.loads(manifest.read_text())['groups']
            return sorted(p for group in groups for p in (root / group['id']).glob(pattern))
        return sorted(root.glob(pattern))
    if root.parent.name == 'backgrounds' and root.name == 'dedicated_IFU':
        return sorted((root / root.parent.parent.name).glob('*/' + pattern))
    if root.parent.name == 'backgrounds' and root.name == 'peripheral_IFU':
        return sorted(p for state in root.glob('*/measurement.json')
                      if json.loads(state.read_text()).get('status') == 'ok'
                      for p in state.parent.glob(pattern))
    return sorted(root.glob(pattern))  # Explicit measurement or pool directory.
