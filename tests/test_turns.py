import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import turns as t


def test_changes_frames_and_time_order():
    rng = np.random.default_rng(6)
    a, b = Rotation.random(2, rng=rng)
    first, second = Rotation.from_rotvec([[.1, .02, 0], [0, .15, .12]])
    seq = Rotation.concatenate([second*first, *([first]*9), first, *([a]*9), Rotation.identity()])
    expected = t.separation(second, first)
    for hist in (seq, seq.inv(), a*seq*b):
        assert t.changes(hist, 10)[0] == pytest.approx(expected)
    steady = Rotation.from_rotvec(np.arange(50)[:, None]*[.003, .01, .002])*b
    np.testing.assert_allclose(t.changes(steady, 15), 0, atol=1e-12)


def test_historical_comparison():
    for path in t.verify_inputs().values():
        hist = t.continents(path)
        assert len(hist) == 21
        peak, pair, switch = t.maximum(hist, 10)
        assert peak == pytest.approx(9.2621, abs=.0001)
        assert (pair, switch) == ((501, 801), 44)
        assert t.maximum(hist, 10, oldest=200)[0] > peak
    start, local = t.capricorn()
    assert (start, len(local)) == (44, 40)
    assert max(t.changes(local, 10)) == pytest.approx(5.392, abs=.001)


def test_square_root_bound_with_noncommuting_stages():
    rng = np.random.default_rng(61)
    a, b, c = rng.normal(size=(3, 300, 3))
    first, change, err = [Rotation.from_rotvec(axis*deg, degrees=True)
                          for axes, deg in ((a, 12), (b, 10), (c, 2))
                          for axis in [axes / np.linalg.norm(axes, axis=1)[:, None]]]
    target = err * change * first * first
    radii = [t.root_radius(r, 12) for r in target]
    assert np.all(t.separation(first, target**.5) <= radii)
    with pytest.raises(ValueError):
        t.root_radius(Rotation.from_rotvec([0, 0, np.pi]), 1)


def test_novopangea_midpoint_and_relaxed_counterexample():
    _, _, ma, _, mb = t.early_rotations('novon')
    target = Rotation.from_matrix(ma.T @ mb)
    np.testing.assert_allclose(t.requirement(target, 10), [14.162, 18.281, 15.519], atol=.001)
    gap, radius, miss = t.midpoint(target, 10, 9.262108)
    assert miss == pytest.approx(225.78, abs=.02)
    assert gap > radius
    y = t.s.geodetic(10).T @ t.s.ANT
    half = target**.5
    w, _ = Rotation.align_vectors(half.inv().apply(t.s.ANT), y)
    first = half*w
    np.testing.assert_allclose(first.inv().apply(t.s.ANT), y, atol=1e-12)
    assert t.separation(first*first, target) <= 2*gap
