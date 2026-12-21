import numpy as np
import pytest

from antarctic_drift.magnetic import Record, hindcast, unit_vector
from antarctic_drift.pole_noise import (
    Generator, Sample, displacement_covariance, screens, shrink, trials,
)


class Identity:
    def matrix(self, plate, age):
        return np.eye(3)


def sample():
    return [Record(i, label, 101, age, age, age, unit_vector(lat, 90))
            for i, (age, lat, label) in enumerate([
                (232, -70, 'a'), (234, -66, 'b'), (210, -60, 'b'), (209, -54, 'c'),
                (208, -50, 'c'), (161, -43, 'd'), (159, -30, 'e'), (162, -10, 'a')])]


def test_batch_matches_scalar_forecast_and_excludes_shared_targets():
    rows = sample()
    t, = trials(rows, Identity())
    assert set(t.target.groups) == {'d', 'e'}
    score, = hindcast(rows, Identity(), Identity())
    poles = np.array([r.pole for r in rows])
    np.testing.assert_allclose(t.errors(poles)[:3], score.errors)
    batch = np.tile(poles, (2, 3, 1, 1))
    batch[1, 2, 5] = unit_vector(-70, 10)
    np.testing.assert_allclose(t.forecast(batch)[1, 2, :3], score.prediction)
    assert not np.allclose(t.errors(batch)[1, 2], t.errors(poles))
    pred = t.forecast(poles)
    np.testing.assert_allclose(t.errors(poles, True), (abs(pred + 53) + abs(pred + 40))/2)
    assert pred[3] == pytest.approx(pred[0] + t.factors()[3]*(pred[1]-pred[0]))


def test_shrinkage_uses_difference_of_study_weights():
    older = Sample(220, {'A': [1, 2], 'B': [3]})
    same = Sample(200, {'A': [4], 'B': [5]})
    partial = Sample(200, {'B': [5], 'C': [6]})
    assert shrink(older, same, 5) == 1
    assert shrink(older, partial, 5) == pytest.approx(49 / (49 + 12.5))


def test_one_history_same_study_and_angular_speed():
    gen = Generator(sample())
    rng = np.random.default_rng(42)
    stationary = gen.draw(rng, 10, 0, 5, 0)
    np.testing.assert_allclose(stationary[:, 0], stationary[:, 7])
    moving = gen.draw(rng, 10, 0.5, 0, 0)
    np.testing.assert_allclose((moving[:, 0]*moving[:, 7]).sum(axis=1), np.cos(np.radians(35)))
    np.testing.assert_allclose(np.linalg.norm(gen.draw(rng, 10, None, 5, 5), axis=-1), 1.)


def test_integrated_velocity_variance_and_negative_covariance_across_anchor():
    c = displacement_covariance(np.array([-20., 0., 20.]))
    np.testing.assert_allclose(c[1], 0.)
    assert c[0, 0] == pytest.approx(200/np.e)
    assert c[0, 2] == pytest.approx(-100*(1-np.exp(-1))**2)


def test_screen_requires_each_circuit_deletion_and_both_margins():
    e = np.tile([8., 7., 5., 6.], (4, 3, 3, 1))
    e[1, 2, :, 1] = [12, 4, 6]  # tied with decay after dropping first origin
    e[2, 1, :, 0] = 5.9
    e[3, 0, :, 1] = 6.9
    passes, matches = screens(e, np.array([8., 7., 5.]))
    assert passes.tolist() == [True, False, False, True]
    assert matches.tolist() == [True, False, False, False]
