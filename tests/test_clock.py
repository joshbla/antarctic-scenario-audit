import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import clock as c


def test_geological_inputs_and_opening():
    # Independent columns: Pacific-fixed Cartesian rates, 1994 Table 1, rad/Myr.
    omega = np.degrees(np.subtract([.009349, .000284, .016252], [.000689, -.006541, .013676]))
    np.testing.assert_allclose(c.NUVEL1A, omega, atol=.0012)
    assert np.linalg.norm(c.NUVEL1*.9562 - c.NUVEL1A) < .001
    observed, scores = c.rate_check()
    assert observed == pytest.approx(70.408, abs=.001)
    assert scores['old rate at modern sites'][1] == pytest.approx(8.119, abs=.001)
    np.testing.assert_allclose(scores['NUVEL-1A'], [69.128, 1.326, 1.201, 1.754, 1.781], atol=.001)
    for key in ('NUVEL-1', 'NUVEL-1A'):
        assert scores[key][3] < scores['38.1–20.1 Ma'][2]
        assert scores[key][4] < scores['38.1–20.1 Ma'][4]


def test_noncommuting_rotations_near_stress_limits():
    rng = np.random.default_rng(67)
    times = np.linspace(0, 25, 500)
    spin = Rotation.random(len(times), random_state=rng).apply([0, 0, 1])
    tangent = np.cross(c.POLE, spin)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    tilt = np.radians(3)
    for rate in (.62, .68):
        velocity = rate*(np.cos(tilt)*c.POLE + np.sin(tilt)*tangent)
        a, b, nominal = [Rotation.from_rotvec(times[:, None]*w, degrees=True)
                         for w in (spin, spin+velocity, c.NUVEL1A)]
        actual = a.inv()*b
        miss = np.degrees((actual*nominal.inv()).magnitude())
        moved = np.degrees([c.angle(p, c.ANT) for p in actual.inv().apply(c.ANT)])
        assert np.all(miss <= c.spread(c.NUVEL1A, times, 1))
        assert np.all(moved >= c.travel(c.NUVEL1A, times, 1))
    with pytest.raises(ValueError):
        c.travel(c.NUVEL1A, times, 4)


@pytest.mark.parametrize('scenario', ['novon', 'pun'])
def test_grid_clocks(scenario):
    _, _, whole, east, aus = c.early_rotations(scenario)
    times = np.linspace(0, 25, 2501)
    for ant in whole, east:
        target = Rotation.from_matrix(ant.T @ aus)
        for omega in c.NUVEL1A, c.geodesy(c.AU):
            margin = c.bounds(target, omega, times)[0]
            assert margin[2000] > .63
            if scenario == 'novon':
                assert min(margin)-.005 > 2.26
            else:
                assert min(margin[1900:])-.005 > .12
                assert max(c.errors(target, omega, [13.5])[:, 0]) < 2
