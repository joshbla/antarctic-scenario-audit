import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import greenland as g


def test_signed_width_survives_arbitrary_later_motion():
    young = np.array([g.unit_vector(0, lon) for lon in [-1, 0, 1]])
    old = np.array([g.unit_vector(0.25, lon) for lon in [-1, 0, 1]])
    outward = np.array([0, 0, 1])
    r = Rotation.from_rotvec([1., -0.5, 2.])
    expected = g.RADIUS * np.sin(np.radians(.25))
    assert g.width(young, old, outward) == pytest.approx(expected)
    assert g.width(r.apply(young), r.apply(old), r.apply(-outward)) == pytest.approx(-expected)


def test_archive_and_shared_track():
    picks = g.load()
    assert sum(map(len, picks.values())) == 195
    assert len(picks['Canada', 'C21o']) == 8
    assert sum(tag == '8585001' for _, tag in picks['west', 'C20o'].values()) == 7
    with pytest.raises(ValueError, match='Insufficient picks: west C20o'):
        g.rates(picks, omit='8585001')


def test_predictions_tie_before_scoring():
    picks = g.load()
    full, sd = g.rates(picks)
    np.testing.assert_allclose(full, [14.06, 23.31], atol=.005)
    np.testing.assert_allclose(sd, [1.58, .51], atol=.005)
    for v in (full, g.rates(picks, 'C22o')[0], g.rates(picks, ages=g.CK95)[0]):
        forecasts = g.forecasts(v)
        np.testing.assert_array_equal(forecasts['competition'], forecasts['single'])


def test_rules_can_disagree():
    f = g.forecasts(np.array([20., 16.]))
    np.testing.assert_array_equal(f['competition'], [20, 8])
    np.testing.assert_array_equal(f['single'], [20, 16])
    np.testing.assert_array_equal(g.forecasts(np.array([10., 10.]))['competition'], [10, 10])
