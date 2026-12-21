import numpy as np
import pygplates as pg
import pytest

from antarctic_drift import trenches as tr


def test_crossing_dateline_and_exposure_bounds():
    line = pg.PolylineOnSphere([(0, 160), (0, -160)])
    meridian = pg.PolylineOnSphere([(-5, 180), (5, 180)])
    trench = tr.Edge(tr.TRENCH, meridian, (1, 2), 'Left')
    assert tr.nearest(line, [trench])[0] == pytest.approx(0)
    total, bounds = tr.exposure([line], [trench])
    assert total == pytest.approx(np.radians(40) * tr.RADIUS)
    for radius, (low, mid, high) in bounds.items():
        assert low <= 2 * radius <= high
        assert abs(mid - 2 * radius) < 5
        assert high - low < 20


def test_catalogue_definitions():
    events = dict(tr.catalogue())
    assert len(events) == 13
    assert all(d['Msub'][0] == 1 and d['dSub'][0] < 1500 for d in events.values())
    assert sum(d['dSub'][0] < 500 for d in events.values()) == 8
    assert events['Halmahera']['dSub'] == (1300, 500)
    assert events['SouthSandwich']['t'] == (34, 5)
    assert events['SouthSandwich']['tApp'][0] == 30
    assert set(tr.PARENTS) == {n for n, d in events.items() if d['IE'][0]} - {'Anatolia'}


@pytest.fixture(scope='module')
def archive():
    return tr.inputs()


def test_polarity_and_modern_exposure(archive):
    edges, _ = tr.resolve(*archive, 0)
    trenches = [e for e in edges if e.kind == tr.TRENCH]
    chile, = [e for e in trenches if 802 in e.plates]
    sandwich, = [e for e in trenches if set(e.plates) == {201, 815}]
    assert chile.lower_plate() == 802
    assert sandwich.lower_plate() == 201
    ridge, = [e for e in edges if set(e.plates) == {801, 802}]
    assert tr.nearest(ridge.line, trenches)[0] == pytest.approx(2167, abs=1)
    assert tr.exposure([ridge.line], trenches)[1][1500][2] == 0
    slip = tr.strike_slip(archive[0], edges, 0, 802)
    length, bounds = tr.exposure(slip, trenches)
    assert 0.27 < bounds[1500][0] / length < bounds[1500][2] / length < 0.29


def test_pacific_transport_and_boundary_projection(archive):
    model, features = archive
    edges, _ = tr.resolve(model, features, 62)
    p = pg.PointOnSphere(9, 141)
    report = tr.locate(model, edges, p, 52, 62, 901, 9.5)
    assert 'trench 1713.4, boundary 240.9 gpml:Transform' in report
    assert 'site to trench 1477.9' in report
    assert 'unmatched' in tr.locate(model, edges, p, 52, 62, 609, 9.5)
    assert 'unmatched' in tr.locate(model, edges, p, 52, 62, 901, 251)
    assert 'contaminated' in tr.locate(model, edges, p, 62, 62, 901, 9.5)
