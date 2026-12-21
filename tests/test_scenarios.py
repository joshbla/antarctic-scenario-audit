import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import scenarios as s


def test_grid_orientation_and_mask():
    with s.grids() as archive:
        for name in s.SCENARIOS:
            wet = s.water(archive, name, 0)
            assert wet[360, 800]  # equatorial Pacific, 200°E
            assert not wet[260, 540]  # central Australia
            assert not wet[40, 360]  # East Antarctica
            assert not wet[560, 1040]  # North America
            assert s.water(archive, name, 20)[:40].mean() == pytest.approx(
                .288 if name == 'novon' else .052, abs=.004)


def test_periodic_connectivity_and_polar_boundary():
    wet = np.ones((721, 1440), dtype=bool)
    wet[:8] = wet[-8:] = False
    wet[8:15, [0, 120, -1]] = False
    ids, sizes = s.components(wet)
    assert np.count_nonzero(sizes) == 2
    assert ids[8, 0] == ids[8, -1] != ids[8, 120]
    with pytest.raises(s.Unresolved):
        s.outline((ids, sizes), 12)
    with pytest.raises(s.Unresolved):
        s.outline((ids, np.array([0, 12, 12])), 12)


@pytest.mark.parametrize('area, marker, angles', [
    (12, s.ANT, [12, 7, -15]), (12, s.ANT, [-22, 19, 130]),
    (7.7, s.AUS, [7, 9, 0]), (7.7, s.AUS, [-10, 4, -130]),
])
def test_known_rotation(area, marker, angles):
    with s.grids() as archive:
        ids, sizes = s.components(s.water(archive, 'novon', 0))
    source = s.outline((ids, sizes), area)
    # Rotate a single piece of land and re-rasterize by inverse nearest neighbour.
    # Keep the dry central cap for Antarctica, so the control has no artificial lake.
    land = ids == np.argmin(abs(sizes - area))
    if area == 12:
        land[:s.CAP] = True
    rotation = Rotation.from_rotvec(angles, degrees=True).as_matrix()
    wet = np.empty_like(land)
    for rows in np.array_split(np.arange(721), 16):
        i, j = np.indices((len(rows), 1440))
        x, y, z = (s.xyz(rows[i.ravel()], j.ravel()) @ rotation).T
        r = np.rint(360 + 4*np.degrees(np.arcsin(z))).astype(int)
        c = np.rint(4*np.degrees(np.arctan2(y, x))).astype(int) % 1440
        wet[rows] = ~land[r, c].reshape(i.shape)
    recovered, _ = s.register(source, s.outline(s.components(wet), area))
    assert np.degrees(s.angle(rotation @ marker, recovered @ marker)) < 1


def test_bound_and_frame_invariance():
    eye = np.eye(3)
    past = s.repeat_stage()
    spin = Rotation.from_rotvec([.7, -.2, .3]).as_matrix()
    assert s.separation_change(eye, past) == pytest.approx(11.58, abs=.01)
    assert s.separation_change(spin, spin @ past) == pytest.approx(s.separation_change(eye, past))
    assert s.separation_change(eye, s.geodetic(20)) == pytest.approx(13.01, abs=.01)
    assert s.speed_bound(-20, 20) == pytest.approx(5.56, abs=.01)


def test_map_contrast_and_eastern_refit():
    with s.grids() as archive:
        for name, expected in [('pun', 8.61), ('novon', -2.36)]:
            p, q = [s.components(s.water(archive, name, t)) for t in (0, 20)]
            source, target = s.outline(p, 12), s.outline(q, 12)
            ma, _ = s.register(source, target)
            mb, _ = s.register(s.outline(p, 7.7), s.outline(q, 7.7))
            east = source.coast[source.coast[:, 1] > 0]
            alternative = s.refine(east, s.KDTree(target.coast), ma)
            assert s.separation_change(ma, mb) == pytest.approx(expected, abs=.1)
            assert s.separation_change(alternative, mb) == pytest.approx(expected, abs=.25)
