import numpy as np
import pygplates as pg
import pytest

from antarctic_drift import slabs as sl, slab_rates as rates, trenches as tr
from antarctic_drift.opening import AU, geodesy, knots, stage


def test_exact_pull_reversing_line_and_flipping_polarity():
    # Along the equator to the east, the left side lies north.
    points = [(0, 0), (0, 20), (0, 90)]
    a = tr.Edge(tr.TRENCH, pg.PolylineOnSphere(points), (1, 2), 'Left')
    b = tr.Edge(tr.TRENCH, pg.PolylineOnSphere(points[::-1]), (2, 1), 'Right')
    for edge in (a, b):
        p = sl.pull(2, 3., [edge])
        assert p.length == pytest.approx(np.pi*sl.RADIUS/2)
        np.testing.assert_allclose(p.torque/sl.RADIUS, [1, -1, 0], atol=1e-12)
        assert sl.pull(1, 3., [edge]).length == 0
        assert sl.pull(2, 3., [edge], []).length == 0
        assert sl.pull(2, 3., [edge], [a]).length == pytest.approx(p.length)
    b.polarity = None
    assert sl.pull(2, 3., [b]).length == 0
    with pytest.raises(ValueError, match='area'):
        sl.pull(2, 0., [])


def test_projection_and_target_tie():
    x, y, _ = np.eye(3)
    np.testing.assert_allclose(sl.diagnostic(x, -y, .4*x+y), [.4, 1, -1])
    assert sl.margin(x, y, 2*x) == pytest.approx(np.sqrt(2))
    assert sl.margin(x, y, x+y) == pytest.approx(0)


@pytest.fixture(scope='module')
def archive():
    model, features = tr.inputs()
    pulls, edges = sl.snapshot(model, features, 21)
    return model, edges, pulls


def test_primary_predictions_and_frame(archive):
    model, _, pulls = archive
    assert pulls[802].length == 0
    assert pulls[801].length == pytest.approx(10520, abs=1)
    errors = []
    for pair in sl.PAIRS:
        s = sl.relative(model, pulls, pair, 21, sl.ORIGIN)
        r = knots(sl.RAW / 'muller.rot', pair)
        if pair is AU:
            # Map to present Australian coordinates, then use the direct knot.
            to_body = sl.rotation_matrix(sl.orientation(model, 21, 801)).T
            np.testing.assert_allclose(s, r[sl.ORIGIN] @ to_body @ pulls[801].velocity())
        w = stage(r[pair.start], r[sl.ORIGIN], pair.start-sl.ORIGIN)
        errors.append(np.linalg.norm(sl.forecasts(w, s)-geodesy(pair), axis=1))
    np.testing.assert_allclose(np.mean(errors, axis=0), [.11255, .14566, .10806, .12265], atol=5e-6)


def test_gps_lower_bound_and_reassignment(archive):
    model, edges, pulls = archive
    labels, x, y = rates.projections(rates.sites())
    r = knots(sl.RAW / 'muller.rot', AU)
    stages = [stage(r[t], r[sl.ORIGIN], t-sl.ORIGIN) for t in r if sl.ORIGIN < t <= 43.8]
    s = sl.relative(model, pulls, AU, 21, sl.ORIGIN)
    vectors = np.column_stack([*stages, s])
    columns = x @ vectors
    i, j = labels.index(('MAW1', 'TOW2')), labels.index(('DUM1', 'PERT'))
    assert (columns[j] > 0).all()
    ratio = max(columns[i]/columns[j])
    bound = (y[i] - ratio*y[j]) / (1+ratio)
    assert bound == pytest.approx(3.0503, abs=.0001)
    assert rates.minimax(columns, y)[1] == pytest.approx(bound)
    weights, error = rates.local_bound(vectors, geodesy(AU))
    assert error == pytest.approx(7.551, abs=.001)
    # The residual is orthogonal to the optimum and points away from all generators.
    local = np.cross(AU.reference, vectors.T)
    residual = np.cross(AU.reference, geodesy(AU)) - weights @ local
    assert np.max(local @ residual) < 1e-12
    assert abs(weights @ local @ residual) < 1e-12
    alternatives = list(rates.grouped(edges, 21, pulls))
    assert len(alternatives) == 2
    for keep, p in alternatives:
        alt = sl.relative(model, pulls | {801: p}, AU, 21, sl.ORIGIN)
        changed = np.column_stack([*stages, alt])
        assert rates.minimax(x @ changed, y)[1] < 1.05
        expected = 1.142 if 673 in keep else 0.
        assert rates.local_bound(changed, geodesy(AU))[1] == pytest.approx(expected, abs=.001)
