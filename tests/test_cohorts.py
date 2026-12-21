import numpy as np
import pygplates as pg
import pytest

from antarctic_drift import cohorts as c


@pytest.fixture(scope='module')
def archive():
    return c.inputs()


@pytest.fixture(scope='module')
def snapshot40(archive):
    model, features, _ = archive
    return c.snapshot(model, features, 40)


def test_left_normal_rate_and_obliquity():
    eastward = pg.PolylineOnSphere([(0, -5), (0, 5)])
    westward = pg.PolylineOnSphere([(0, 5), (0, -5)])
    north = np.array([0, -10, 0]) / c.RADIUS
    expected = c.RADIUS * np.deg2rad(10)
    assert c.opening_length(eastward, north) == pytest.approx(expected)
    assert c.opening_length(eastward, -north) == 0
    assert c.opening_length(westward, -north) == pytest.approx(expected)
    assert c.opening_length(eastward, .4 * north) == 0
    assert c.opening_length(eastward, north + [0, 0, 20 / c.RADIUS]) == 0


def test_require_all_markers_and_both_intervals():
    km = np.full((3, 4), 51.)
    assert c.outcome(km) == 'opening'
    km[2] *= -1
    assert c.outcome(km) == 'mixed'
    km[1] *= -1
    assert c.outcome(km) == 'reversal'
    km[1, 2] = -50
    assert c.outcome(km) == 'mixed'
    km[0, 0] = 50
    assert c.outcome(km) == 'excluded'


def test_static_labels_and_missing_rotations(archive):
    model, _, static = archive
    c.verify_markers(model, static)
    with pytest.raises(ValueError, match='Missing rotation'):
        c.orientation(model, 1, 925)


def test_lord_howe_survives_as_material_after_merger(archive, snapshot40):
    model, features, _ = archive
    pair = (801, 833)
    past = c.snapshot(model, features, 60)
    end = snapshot40
    assert pair in c.panel(past, 500)
    assert pair not in end.lengths
    assert end.hosts[833] == 801
    km = c.changes(model, pair, 60)
    assert km[1].min() > 90
    np.testing.assert_allclose(km[2], 0, atol=1e-8)


def test_same_merger_two_outcomes(archive, snapshot40):
    model, features, _ = archive
    past = snapshot40
    end = c.snapshot(model, features, 20)
    assert end.hosts[102] == 101
    for pair, expected in [((101, 102), 'mixed'), ((102, 301), 'opening')]:
        assert pair in c.panel(past, 500) and pair not in end.lengths
        assert c.outcome(c.changes(model, pair, 40)) == expected


def test_relative_separation_independent_of_common_anchor(archive):
    model, _, _ = archive
    other = pg.RotationModel(str(c.RAW / 'matthews.rot'), default_anchor_plate_id=101)
    for pair in [(501, 802), (801, 802), (102, 301)]:
        np.testing.assert_allclose(c.changes(model, pair, 50), c.changes(other, pair, 50),
                                   atol=1e-7)
