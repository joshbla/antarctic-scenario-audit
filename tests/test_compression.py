import numpy as np
import pygplates as pg
import pytest

from antarctic_drift import compression as c


def test_signed_flux_and_bends():
    # Left plate north of equator moving south, relative to the south plate.
    omega = np.array([0, 1, 0]) / c.RADIUS
    straight = pg.PolylineOnSphere([(0, -1), (0, 1)])
    bent = pg.PolylineOnSphere([(0, -1), (1, 0), (0, 1)])
    assert c.rates(straight, omega) == pytest.approx(np.sinc(1 / 180))
    assert c.rates(bent, omega, smooth=True) == pytest.approx(c.rates(straight, omega))
    assert c.half_rates(bent, omega).mean() == pytest.approx(c.rates(bent, omega))
    assert c.rates(pg.PolylineOnSphere(list(bent)[::-1]), -omega) == c.rates(bent, omega)


def test_interval_against_constructed_extrema():
    line = pg.PolylineOnSphere([(0, -1), (0, 1)])
    w = np.array([[0, 1, 0]]) / c.RADIUS
    radius = np.deg2rad(1)
    lo, hi = c.bounds(line, w, radius * c.RADIUS / 2, 0)
    np.testing.assert_allclose([lo, hi], np.sin(radius * np.array([.5, 1.5])) / radius)
    np.testing.assert_allclose(c.tilted(line, w, 60, 0), np.sinc(1 / 180) * np.array([.5, 1]))
    np.testing.assert_allclose(c.bounds(line, -w, radius * c.RADIUS / 2, 0), [-hi, -lo])


def test_matching_across_dateline():
    a = pg.PolylineOnSphere([(0, 179), (0, -179)])
    b = pg.PolylineOnSphere([(0, 178), (0, 180), (0, -178)])
    _, clipped = c.match(a, b)
    assert clipped.get_arc_length() == pytest.approx(a.get_arc_length())
    assert c.match(b, a) is None
    assert c.match(pg.PolylineOnSphere(list(a)[::-1]), b) is None
    assert c.match(pg.PolylineOnSphere([(0, 179), (0, 178)]), b) is None


def test_perimeter_and_controls():
    runs, named = c.inventory()
    assert len(runs) == 144
    assert sum(len(r.line)-1 for r in runs) == 314
    model, _ = c.inputs()
    for name, expected in zip(c.SECTORS, [-2.77, 3.47, 20.53, 15.85]):
        r = named[name]
        omega = c.stages(model, r.pair)
        assert c.rates(r.line, omega[1]) == pytest.approx(expected, abs=.005)
        np.testing.assert_allclose(c.stages(model, r.pair[::-1]), -omega, atol=1e-13)
