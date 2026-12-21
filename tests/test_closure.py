import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import closure as c
from antarctic_drift import scenarios as s


@pytest.fixture(scope='module')
def zero():
    with s.grids() as archive:
        parts = s.components(s.water(archive, 'novon', 0))
    return s.outline(parts, 12), s.outline(parts, 7.7)


def test_crossing_lies_on_marker_arc(zero):
    a, b = c.crossing(*zero)
    n = c.plane()
    assert abs(a @ n) < c.NEAR and abs(b @ n) < c.NEAR
    total = np.degrees(s.angle(s.ANT, s.AUS))
    parts = [np.degrees(s.angle(*p)) for p in ((s.ANT, a), (a, b), (b, s.AUS))]
    assert sum(parts) == pytest.approx(total, abs=.05)
    assert 30 < parts[1] < 40


def test_small_rotations_change_points_on_one_great_circle_equally(zero):
    a, b = c.crossing(*zero)
    rng = np.random.default_rng(1)
    for axis in rng.normal(size=(20, 3)):
        m = Rotation.from_rotvec(np.radians(.5) * axis / np.linalg.norm(axis)).as_matrix()
        assert c.width_change(np.eye(3), m, a, b) == pytest.approx(
            s.separation_change(np.eye(3), m), abs=.01)


def test_margin_pairs_face_the_ridge(zero):
    a, b, lon = c.margin_pairs(*zero)
    assert len(b) > 100 and lon.min() > 114 and lon.max() < 147
    gaps = np.degrees(np.arccos(np.clip(np.sum(a * b, axis=1), -1, 1)))
    assert 25 < gaps.min() and gaps.max() < 45


def test_rigid_plate_overlap(zero):
    ant, aus = zero
    with s.grids() as archive:
        target = s.components(s.water(archive, 'novon', 20))
        ma, _ = s.register(ant, s.outline(target, 12))
        mb, _ = s.register(aus, s.outline(target, 7.7))
    polygons = tuple(c.plates())
    assert c.overlap(*polygons, np.eye(3)) == (0., None)
    radius, centers = c.overlap(*polygons, ma.T @ mb)
    assert radius == pytest.approx(1.588, abs=.001)
    a, b = (s.unit_vector(*p) for p in centers)
    np.testing.assert_allclose(ma @ a, mb @ b, atol=1e-10)
    assert np.degrees(s.angle(a, b)) > 2 * radius
    # Verify the interiors separately via a ring of points around each center.
    for plate, center in zip(polygons, (a, b)):
        normal = np.cross(center, [0., 0., 1.])
        normal /= np.linalg.norm(normal)
        rim = Rotation.from_rotvec(np.radians(1.58)*normal).apply(center)
        ring = Rotation.from_rotvec(np.radians(np.arange(360))[:, None]*center).apply(rim)
        assert all(plate.is_point_in_polygon(c.pg.PointOnSphere(p)) for p in ring)
