import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import footprint as f


@pytest.fixture(scope='module')
def pairs():
    return list(f.disks(f.plate_maps(), f.LOCAL + f.DISTANT))


@pytest.fixture(scope='module')
def fits():
    _, _, ma, east, mb = f.closure.early_rotations('novon')
    return mb.T @ ma, mb.T @ east


def test_plate_interiors():
    ant, aus = f.plate_maps()
    assert f.depth(f.s.ANT, ant) > 20
    assert f.depth(f.s.AUS, aus) > 10
    assert f.depth(f.s.AUS, ant) == f.depth(f.s.ANT, aus) == 0


def test_controls(pairs):
    _, _, ma, _, mb = f.closure.early_rotations('pun')
    for r in (np.eye(3), mb.T @ ma):
        assert f.exclusion(r, pairs) == 0
        assert all(np.degrees(f.s.angle(r @ a, b)) >= ra + rb for a, b, ra, rb in pairs)


def test_free_spin_and_edge_loss(pairs, fits):
    full, east = fits
    assert f.exclusion(full, pairs) == pytest.approx(2.0453, abs=.0001)
    assert f.exclusion(east, pairs) == pytest.approx(2.1293, abs=.0001)
    for r in fits:
        assert f.exclusion(r, pairs[:len(f.LOCAL)], extent=30) > 2.04
        smaller = [(a, b, ra-1.02, rb-1.02) for a, b, ra, rb in pairs]
        assert f.exclusion(r, smaller) > 0
        # A different fitted spin reaching the same marker must give the
        # same bound up to sampling. Check a nonintegral number of steps.
        other = r @ Rotation.from_rotvec(83.127 * f.s.ANT, degrees=True).as_matrix()
        assert abs(f.exclusion(r, pairs) - f.exclusion(other, pairs)) < .005


def test_continuous_cover_by_cosine_rule(pairs, fits):
    # Verify without sampling rotations. Each pair overlaps on an interval
    # around equal azimuth at the destination. Cover a whole revolution.
    for r in fits:
        pole = r @ f.s.ANT
        arcs = []
        for a, b, ra, rb in pairs:
            x = r @ a
            u, v = f.s.angle(pole, x), f.s.angle(pole, b)
            mid = np.arctan2(pole @ np.cross(x, b), x @ b - np.cos(u)*np.cos(v))
            cos_half = ((np.cos(np.radians(ra + rb - 2.04)) - np.cos(u)*np.cos(v))
                        / (np.sin(u)*np.sin(v)))
            if cos_half < 1:
                half = np.arccos(max(-1., cos_half))
                for shift in (0, 2*np.pi):
                    arcs.append((mid + shift - half, mid + shift + half))
        end = 0.
        for left, right in sorted(arcs):
            if left < end:
                end = max(right, end)
        assert end > 2*np.pi
