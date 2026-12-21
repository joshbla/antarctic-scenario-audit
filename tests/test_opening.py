import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import opening as o, stations as s


def test_noncommuting_forward_stage():
    old = Rotation.from_rotvec([.3, .1, -.2]).as_matrix()
    omega = np.array([.2, -.5, .3])
    origin = Rotation.from_rotvec(omega*13, degrees=True).as_matrix() @ old
    prediction = o.forecast(o.AU, old, origin, 13, 20)
    np.testing.assert_allclose(prediction.omega, omega)
    future = Rotation.from_rotvec(omega*33, degrees=True).as_matrix() @ old
    assert prediction.full == pytest.approx(o.separation(o.AU, future)-o.separation(o.AU, origin))
    with pytest.raises(ValueError):
        o.forecast(o.AU, old, origin, 0, 20)


def test_recent_knots_are_shared_and_not_interpolated():
    paths = o.verify_inputs()
    for pair in o.PAIRS:
        first, second = [o.knots(path, pair) for path in paths.values()]
        for age in (pair.start, pair.short_start, 20.1, 10.9, 0):
            np.testing.assert_array_equal(first[age], second[age])
        assert 20 not in first


def test_station_rate_matches_distance_derivative():
    pair = o.AU
    origin = Rotation.from_rotvec([.2, -.2, .3]).as_matrix()
    omega = o.geodesy(pair)
    h = 1e-4
    def change(t):
        return o.change(pair, origin, omega, t)
    derivative = (change(20+h)-change(20-h))/(2*h)
    assert s.predicted(pair.reference, pair.point, origin, omega, 20) == pytest.approx(derivative)


def test_common_spin_does_not_change_observations():
    a, b = o.AU.point, o.AU.reference
    spin = np.array([20., 12., -42.])
    assert s.observed(s.Site(a, np.cross(spin, a)), s.Site(b, np.cross(spin, b))) == pytest.approx(0.)


def test_opening_and_gps_bias():
    data = s.sites()
    r = o.knots(o.verify_inputs()['matthews'], o.AU)
    pred = o.forecast(o.AU, r[38.1], r[20.1], 18., 20.1)
    assert pred.full == pytest.approx(1279.9, abs=.1)
    target = np.array([[s.observed(data[a], data[b]) for b in s.AUSTRALIAN] for a in s.ANTARCTIC])
    assert np.median(target) == pytest.approx(70.41, abs=.01)
    residual = target-s.rates(data, r, 38.1, 20.1)
    assert np.all(residual > 0)
    assert np.median(residual) == pytest.approx(8.26, abs=.01)
