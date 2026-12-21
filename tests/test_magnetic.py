import math

import numpy as np
import pytest

from antarctic_drift.magnetic import (
    Estimate, Record, estimate, hindcast, marker_latitude, predict, unit_vector, window,
)


class Identity:
    def __init__(self):
        self.calls = []

    def matrix(self, plate, age):
        self.calls.append((plate, age))
        return np.eye(3)


def row(study, age, lat=-70, plate=101, width=0):
    return Record(1, study, plate, age-width, age+width, age, unit_vector(lat, 90))


def test_studies_and_ages_are_equally_weighted():
    rows = [row('A', 200, -80), row('A', 208, -70), row('B', 210, -65)]
    mean = estimate(rows, Identity())
    assert mean.age == 207
    assert mean.studies == 2
    np.testing.assert_allclose(mean.pole, unit_vector(-70, 90), atol=1e-14)


def test_polarity_and_elapsed_time():
    assert marker_latitude(unit_vector(-90, 0)) == pytest.approx(-80)
    older = Estimate(unit_vector(-70, 90), 230, 3)
    latest = Estimate(unit_vector(-60, 90), 210, 4)
    np.testing.assert_allclose(predict(older, latest, 180), [-70, -55, -70+10*(1-math.exp(-1.5))])
    with pytest.raises(ValueError):
        predict(latest, older, 180)


def test_entire_age_interval_must_fit():
    rows = [row('A', 200), row('B', 200, width=1), row('C', 219, width=1), row('D', 220)]
    assert window(rows, 200) == [rows[0]]


def test_split_before_rotation_no_shared_study_or_target_information():
    rows = [row('A', 224), row('B', 225), row('C', 205), row('D', 206),
            row('A', 181), row('E', 182), row('F', 183), row('G', 199, width=3),
            row('H', 183, plate=802), row('I', 182, plate=802)]
    train, score = Identity(), Identity()
    proxy, direct = hindcast(rows, train, score, origins=[200])
    assert proxy.origin == 200 and proxy.horizon == 20 and not proxy.direct and direct.direct
    assert sorted(train.calls) == [(101, t) for t in (205, 206, 224, 225)]
    assert score.calls == [(101, 182), (101, 183)]
    updated, _ = hindcast(rows + [row('J', 184, -10)], train, score, origins=[200])
    np.testing.assert_array_equal(proxy.prediction, updated.prediction)
    assert not np.allclose(proxy.errors, updated.errors)


def test_young_target_window_blocked_even_with_synthetic_data():
    rows = [row(str(t), t) for t in (99, 101, 181, 182, 201, 202)]
    assert hindcast(rows, Identity(), Identity()) == []
