import math

import numpy as np
import pygplates
import pytest

from antarctic_drift import latitude_pilot as lp

X = lp.unit_vector(lp.MARKER_LAT, lp.MARKER_LON)


def constant_euler(axis, rate_deg):
    """Orientation history R(t) for a constant rotation about `axis`, sharing one stage per window."""
    return lambda t: lp.axis_rotation(np.asarray(axis, float), math.radians(rate_deg * t))


def forecast_and_truth(history, origin=200, steps=2):
    A, B = history(origin), history(origin + lp.WINDOW)
    truth = lp.latitude(history(origin - steps * lp.STEP) @ X)
    return lp.forecasts(A, B, X, steps), truth


def test_full_euler_recovers_constant_rotation():
    pred, truth = forecast_and_truth(constant_euler([0.3, -0.5, 0.8], -0.4))
    assert pred["full_euler"] == pytest.approx(truth, abs=1e-9)


def test_great_circle_recovers_equatorial_euler_pole():
    pred, truth = forecast_and_truth(constant_euler([1.0, 1.0, 0.0], -0.3))
    assert pred["great_circle"] == pytest.approx(truth, abs=1e-9)


def test_persistence_recovers_pure_longitude_motion():
    pred, truth = forecast_and_truth(constant_euler([0.0, 0.0, 1.0], 0.7))
    assert pred["persistence"] == pytest.approx(truth, abs=1e-12)
    assert pred["great_circle"] == pytest.approx(truth, abs=1e-12)


def test_antipodal_poles_rejected():
    with pytest.raises(ValueError):
        lp.minimum_rotation(np.array([0, 0, 1.0]), np.array([0, 0, -1.0]))


def test_twist_respects_bounds_and_invariants():
    rng = np.random.default_rng(1)
    for _ in range(50):
        A = lp.axis_rotation(rng.normal(size=3), rng.uniform(0, math.pi))
        B = lp.axis_rotation(rng.normal(size=3), rng.uniform(0, math.pi)) @ A
        x = rng.normal(size=3)
        x /= np.linalg.norm(x)
        da, db = rng.uniform(-30, 30, size=2)
        base = lp.forecasts(A, B, x, 3)
        twisted = lp.forecasts(lp.z_rotation(da) @ A, lp.z_rotation(db) @ B, x, 3)
        assert twisted["great_circle"] == pytest.approx(base["great_circle"], abs=1e-9)
        bound = lp.twist_bound(A, B, 3, math.radians(db - da))
        assert abs(twisted["full_euler"] - base["full_euler"]) <= bound + 1e-9
        one = lp.forecasts(lp.z_rotation(da) @ A, lp.z_rotation(db) @ B, x, 1)["full_euler"]
        lo, hi = lp.one_step_bounds(A, B, x)
        assert lo - 1e-9 <= one <= hi + 1e-9


def test_one_step_extrema_are_attained():
    rng = np.random.default_rng(2)
    A = lp.axis_rotation(rng.normal(size=3), 1.0)
    B = lp.axis_rotation(rng.normal(size=3), 0.4) @ A
    values = [lp.forecasts(A, lp.z_rotation(d) @ B, X, 1)["full_euler"] for d in np.linspace(0, 360, 7201)]
    lo, hi = lp.one_step_bounds(A, B, X)
    assert min(values) == pytest.approx(lo, abs=1e-3)
    assert max(values) == pytest.approx(hi, abs=1e-3)


def test_matrix_matches_pygplates_and_is_not_identity():
    paths = lp.verify_inputs()
    recon = lp.Reconstruction(paths["merdith"])
    rotation = recon.model.get_rotation(200.0, lp.PLATE, anchor_plate_id=0)
    expected = np.array((rotation * pygplates.PointOnSphere(X)).to_xyz())
    assert recon.matrix(200.0) @ X == pytest.approx(expected, abs=1e-12)
    assert not np.allclose(recon.matrix(200.0), np.eye(3))


def test_missing_plate_raises():
    recon = lp.Reconstruction(lp.verify_inputs()["merdith"], plate=987654)
    with pytest.raises(ValueError):
        recon.matrix(200.0)
