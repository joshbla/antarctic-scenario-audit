import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import rewind as rw
from antarctic_drift.transfer import unit_vector


def test_conjugate_lines_and_overrun():
    # At 120E, the PMM opening is northward. Build a conjugate equator segment.
    fixed = np.array([unit_vector(0, lon) for lon in (119.8, 120.2, 120.5)])
    west = unit_vector(0, 30)
    fit = Rotation.from_rotvec(-.1*west).as_matrix()
    xyz = np.vstack((fixed, fixed @ fit))
    median, closest, count = rw.unsigned(xyz, [fit, fit.T])
    np.testing.assert_allclose([median, closest], 0., atol=1e-9)
    assert list(count) == [6, 6]
    for reverse in (True, False):
        s = rw.sample(xyz, fit, reverse, 100)
        assert len(s.moving) == 3
        np.testing.assert_allclose(s.scores(fit.T if reverse else fit), 0., atol=1e-9)
        overrun = Rotation.from_rotvec((.11 if reverse else -.11)*west).as_matrix()
        np.testing.assert_allclose(s.scores(overrun), -63.71, atol=.01)


def test_flag_requires_concordance_across_predictions_and_regions():
    good = np.array([[-30, -25, 1], [-21, -22, -23]])
    assert rw.flag(good, [9, 10, 11]) == -1
    assert rw.flag(-good, [0, 0, 0]) == 1
    assert rw.flag(good, [11, 13, 0]) == 0
    assert rw.flag(good[:, :2], [0, 0]) == 0
    assert rw.flag(np.vstack([good, -good]), [0, 0, 0]) == 0
    assert rw.flag(np.array([[-21, -20, 0]]), [0, 0, 0]) == 0
    assert rw.flag(np.array([[-40, -40, -40, 0, 0]]), np.zeros(5)) == 0


@pytest.fixture(scope='module')
def inputs():
    return rw.ps.picks(), rw.knots(rw.verify_inputs()['matthews'], rw.AU), rw.spins()


@pytest.mark.parametrize('chron,expected', list(zip(rw.AGES, [0, 0, -1, -1], strict=True)))
def test_rewind_screen(chron, expected, inputs):
    picks, fits, rates = inputs
    xyz = picks[chron]
    ages = rw.AGES[chron]
    fit = fits[ages[-1]]
    assert rates.shape == (12, 3)
    rotations = Rotation.from_rotvec(np.vstack([-t*rates for t in ages])).as_matrix()
    for reverse in (False, True):
        for cutoff in (50, 100):
            s = rw.sample(xyz, fit, reverse, cutoff)
            scores = np.array([s.scores(m.T if reverse else m) for m in rotations])
            assert rw.flag(scores, s.scores(fit.T if reverse else fit)) == expected
    if expected:
        assert rw.unsigned(xyz, rotations)[2].max() <= 2
