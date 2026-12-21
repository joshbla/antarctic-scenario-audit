import numpy as np
import pytest

from antarctic_drift import cohorts as c, retention as r
from antarctic_drift.latitude_pilot import unit_vector


@pytest.fixture(scope='module')
def plates():
    model, features, _ = c.inputs()
    return r.Plates(model, features)


@pytest.fixture(scope='module')
def boundaries40(plates):
    return r.boundaries(plates, 40)


@pytest.fixture(scope='module')
def track40(plates, boundaries40):
    return r.track(plates, boundaries40, 40, {701, 902}, r.grid(3000))


def test_grid_is_unit_and_even():
    xyz = r.grid(2000)
    np.testing.assert_allclose(np.linalg.norm(xyz, axis=1), 1)
    assert abs(xyz[:, 2].mean()) < 1e-3 and abs(xyz[:, 0].mean()) < 1e-2


def test_reach_charges_only_closing():
    edge = np.array([unit_vector(0, 10)])
    point = np.array([unit_vector(0, 0)])
    km = c.RADIUS * np.radians(10)
    toward = np.array([c.RADIUS * np.cross([0, 0, .001], edge[0])])  # eastward
    assert toward[0, 1] > 0
    assert r.reach(point, edge, np.zeros_like(edge), 20)[0] == pytest.approx(km)
    assert r.reach(point, edge, toward, 20)[0] == pytest.approx(km - 20 * np.linalg.norm(toward))
    assert r.reach(point, edge, -toward, 20)[0] == pytest.approx(km)
    # Motion along the boundary costs nothing.
    along = np.array([[0, 0, 50.]])
    assert r.reach(point, edge, along, 20)[0] == pytest.approx(km)


def test_closing_velocities_sign(boundaries40, track40):
    # Farallon converges on the Americas and spreads from the Pacific.
    e = boundaries40[902]
    farallon = np.flatnonzero(track40.plate == 902)
    p = track40.start[farallon[np.argmax(track40.insets['inset', 20][farallon])]]
    away = (e.xyz @ p)[:, None] * e.xyz - p
    speed = np.sum(away * e.closing, axis=1) / np.linalg.norm(away, axis=1)
    assert np.median(speed[e.kind == 'trench']) > 20
    assert np.median(speed[e.kind == 'ridge']) < -20


def test_retained_points_have_zero_offset(plates, track40):
    africa = track40.plate == 701
    stay = africa & (track40.insets['inset', 20] > 1500)
    assert stay.sum() > 20
    assert np.nanmax(track40.offset[stay]) < 1e-6
    k = np.flatnonzero(stay)[0]
    assert r.history(plates, 40, track40.start[k]) == [(40, 701)]


def test_farallon_breakup_loses_interior(plates, track40):
    farallon = track40.plate == 902
    deep = farallon & (track40.insets['reach', 20] > 1000)
    lost = deep & track40.lost(20)
    assert lost.any() and not (deep & track40.lost(15)).any()
    k = np.flatnonzero(lost)[0]
    assert r.history(plates, 40, track40.start[k])[-1][1] == 911


def test_rule_grid():
    t = r.Track(0, np.zeros(4, int), np.zeros((4, 3)),
                {('inset', h): np.array([10., 60., 120., 400.]) for h in (15, 20)},
                np.array(['ridge'] * 4),
                np.array([[0, 0, 0, 30.], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]),
                np.zeros((4, 4), bool))
    assert r.rule([t], 'inset', 20) == 25
    assert r.rule([t], 'inset', 20, tol=50) == 0
    assert r.rule([t], 'inset', 15) == 0
