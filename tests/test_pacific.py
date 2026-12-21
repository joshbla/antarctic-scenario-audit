import numpy as np
import pygplates
import pytest

from antarctic_drift import pacific as p
from antarctic_drift.latitude_pilot import rotation_matrix


def test_relative_links_against_pygplates():
    circuit = p.Circuit()
    model = pygplates.RotationModel(str(p.RAW / 'matthews.rot'))
    for age in (0., 1.13, 20.1, 32.2, 40.13, 48.2, 71.1):
        rotation = model.get_rotation(age, 901, anchor_plate_id=802,
                                      use_identity_for_missing_plate_ids=False)
        np.testing.assert_allclose(circuit.transfer(np.eye(3), age).T,
                                   rotation_matrix(rotation), atol=1e-12)


def test_forward_sign_and_drift_cancellation():
    # Forward positive z rotation: fixed sources retreat west in body coordinates.
    training = {}
    for name, lat, lon in [('a', 20, 90), ('b', -45, -20)]:
        t = np.array([1., 5., 9.])
        training[name] = p.Track(t, np.array([p.unit_vector(lat, lon + dt) for dt in t]))
    model = p.fit(training)
    np.testing.assert_allclose(model.omega, [0, 0, np.pi / 180], atol=1e-10)
    stop, half, persist, _ = model.predictions('a', 8)
    for prediction, lon in zip((stop, half, persist), (90, 86, 82)):
        np.testing.assert_allclose(prediction, p.unit_vector(20, lon), atol=1e-10)
    cancelled = model.predictions('a', 8, drift=p.RADIUS * np.pi / 180)[2]
    np.testing.assert_allclose(cancelled, stop, atol=1e-10)
    with pytest.raises(ValueError, match='younger'):
        list(p.errors(model, training))


def test_equal_track_weight():
    distances = [('a', 1, np.array([3.]))] * 9 + [('b', 2, np.array([1.]))]
    np.testing.assert_allclose(p.rms(distances), [np.sqrt(5)])


def test_window_uses_whole_age_interval():
    rows = [p.Volcano(chain, str(age), np.eye(3)[0], age, .5, '40Ar/39Ar')
            for chain in p.CHAINS for age in (19, 19.75, 20.75, 21, 22)]
    circuit = p.Circuit()
    for group in p.tracks(rows, circuit, (20.25, 22), 20.25).values():
        np.testing.assert_allclose(group.times, [.75])


@pytest.mark.parametrize('past, future, sizes, scores', [
    (p.OLD, p.MIDDLE, [11, 11, 6, 7], [136.2, 234.6, 413.0, 411.8]),
    (p.MIDDLE, p.YOUNG, [6, 7, 10, 2], [111.8, 117.6, 181.7, 196.9]),
])
def test_pacific_hindcasts(past, future, sizes, scores):
    rows, circuit = p.volcanoes(), p.Circuit()
    train = p.tracks(rows, circuit, past, future[1])
    targets = p.tracks(rows, circuit, future, future[1])
    assert [len(g.times) for g in (*train.values(), *targets.values())] == sizes
    np.testing.assert_allclose(p.rms(p.errors(p.fit(train), targets)), scores, atol=.055)
