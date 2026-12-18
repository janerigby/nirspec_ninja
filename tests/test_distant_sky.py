"""Geometric candidate regions: rotation, area, exclusions and missing sources."""
import numpy as np
import pytest
from scipy.ndimage import label
from nirspec_ninja.subtract_background.distant_sky import propose_regions


def example():
    footprint = np.zeros((35, 75), bool)
    footprint[2:32, 2:32] = True
    footprint[2:32, 42:72] = True
    bright = np.zeros_like(footprint)
    bright[15:18, 4:30] = True
    bright[15:18, 44:70] = True
    y, x = np.indices(footprint.shape)
    coords = np.stack((x * .1, y * .1), axis=-1)
    eligible = footprint & ~bright
    return footprint, eligible, bright, coords


def test_distant_connected_patches_and_rotation_invariance():
    footprint, eligible, bright, coords = example()
    regions, distance, supported, notes = propose_regions(footprint, eligible, bright, coords)
    assert len(regions) == 4
    assert not notes
    seen = np.zeros_like(footprint)
    for region in regions:
        m = region['mask']
        assert m.sum() == 50
        assert not (m & ~eligible).any()
        assert not (m & seen).any()
        assert label(m, structure=np.ones((3,3)))[1] == 1
        assert region['min_distance_arcsec'] > 1.
        seen |= m
    # General rotation and translation in angular coordinates preserve distances.
    angle = .57
    matrix = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    _, rotated, _, _ = propose_regions(footprint, eligible, bright, coords @ matrix + [8, 20])
    np.testing.assert_allclose(distance[footprint], rotated[footprint], atol=1e-12)


def test_excluded_corners_and_no_reference_are_not_selected():
    footprint, eligible, bright, coords = example()
    eligible[:8] = False
    bright[:, 42:] = False
    regions, distance, supported, notes = propose_regions(footprint, eligible, bright, coords)
    assert len(regions) == 2
    assert notes and 'no supported bright' in notes[0]
    assert all(not r['mask'][:8].any() for r in regions)
    assert np.isnan(distance[:,42:]).all()


def test_isolated_bright_defect_not_a_distance_reference():
    footprint, eligible, bright, coords = example()
    bright[3,3] = True
    _, _, supported, _ = propose_regions(footprint, eligible, bright, coords)
    assert not supported[3,3]
    with pytest.raises(ValueError):
        propose_regions(footprint, eligible, bright, coords, pixels=0)


def test_minimum_distance_can_withhold_all_candidates():
    footprint, eligible, bright, coords = example()
    regions, _, _, notes = propose_regions(footprint, eligible, bright, coords,min_distance_arcsec=3.)
    assert not regions
    assert len(notes)==2
