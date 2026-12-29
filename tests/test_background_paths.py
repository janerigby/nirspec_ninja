"""Background layout and legacy compatibility, independent of JWST reduction."""
from pathlib import Path
import pytest

from nirspec_ninja.subtract_background.paths import (
    fs_background_root, fs_root_for_group, dedicated_output, dedicated_spectra_root,
)


def test_shared_group_resolves_calibrated_fs_root(tmp_path):
    root = tmp_path / 'Target' / 'FS'
    group = fs_background_root(root) / 'group1'
    assert group == tmp_path / 'Target/backgrounds/FS/group1'
    assert fs_root_for_group(group) == root
    with pytest.raises(ValueError):
        fs_root_for_group(root / 'backgrounds/group1')
    legacy = root / 'backgrounds'
    legacy.mkdir(parents=True)
    assert fs_background_root(root, existing=True) == group.parent
    group.mkdir(parents=True)
    assert fs_background_root(root, existing=True) == group.parent


def test_dedicated_measurements_stay_with_shared_sky_target(tmp_path):
    target = tmp_path / 'TargetSKY'
    cube = target / 'L3/cube_s3d.fits'
    assert dedicated_output(cube) == target / 'backgrounds/dedicated_IFU/TargetSKY/cube_s3d'
    assert dedicated_spectra_root(cube.parent) == target / 'backgrounds/dedicated_IFU'
    dedicated_output(cube).mkdir(parents=True)
    assert dedicated_spectra_root(cube.parent) == target / 'backgrounds/dedicated_IFU'
