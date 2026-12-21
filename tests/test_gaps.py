import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import gaps as g


def test_spin_longitude_is_along_flow():
    spin = np.array([.01, .002, .003])
    xyz = np.array([[0., 1., 0.], [0., 0., -1.]])
    x, y = g.coordinates(xyz, spin)
    x1, y1 = g.coordinates(Rotation.from_rotvec(-11*spin).apply(xyz), spin)
    np.testing.assert_allclose(x1, x, atol=1e-9)
    np.testing.assert_allclose(y1-y, -11*g.RADIUS*np.linalg.norm(spin))


def test_both_brackets_required():
    x = np.array([0., 50., 140., 210., 15., 55., 110., 180.])
    au = np.arange(8) < 4
    y = x*.4 - 25*au
    score = g.overlap(x, y, au, 50)
    assert score.coverage == 35
    assert score.median == pytest.approx(-25*np.cos(32.5/g.RADIUS))
    assert not score.overshoot()
    assert g.overlap(x, y, au, 100).coverage == 165
    assert np.isnan(g.overlap(x, y, au, 40).median)


def test_variation_respects_folds_and_position_error():
    x = np.array([0, 30, 19, 40])
    y = np.array([0, 0, 100, 100])
    assert g.variation(x, y, 0) == 300
    assert g.variation(x, y, 4) == 276
    assert g.variation(x, y, 4, backtrack=3) == 92
    np.testing.assert_allclose(g.crossings(np.array([25, 40]), x, y), [0, 100])
    with pytest.raises(ValueError):
        g.crossings(np.array([50]), x, y)


def test_steady_synthetic_opening():
    w = np.array([[.01, 0., 0.]])
    # In this basis x = latitude about the Cartesian x axis; y vanishes on +Y.
    def points(km):
        phi = np.array(km)/g.RADIUS
        return np.column_stack([np.sin(phi), np.cos(phi), np.zeros(len(phi))])
    axis = points([-500, 500])
    xyz = points([0, 100, 5, 105])
    trial = next(g.synthetic(xyz, np.arange(4) < 2, axis, w, (10.,), stress=False))
    assert trial.median == pytest.approx(0, abs=1e-9)

    # At the first shift (-300), only the Antarctic picks sample this 20 km plateau.
    # Use distinct x spans under 100 km, leaving 40 half-integer cell centres.
    phi = np.array([-310, -300, -280, -240, -220, -200])/g.RADIUS
    theta = np.array([0, 0, 20, 20, 0, 0])/g.RADIUS
    axis = np.column_stack([np.sin(phi), np.cos(phi)*np.cos(theta), np.cos(phi)*np.sin(theta)])
    xyz = points([0, 80, 20, 60])
    trial = next(g.synthetic(xyz, np.arange(4) < 2, axis, w, (10.,), stress=False))
    assert trial.coverage == 40
    assert trial.median == pytest.approx(-20*np.cos(40/g.RADIUS))


def test_overlap_screen():
    rates, axis = g.rewind.spins(), g.boundary()
    expected = {'C2An.1n': (843, 496), 'C3An.1n': (1209, 669),
                'C5n.2n': (1254, 586), 'C6n': (789, 69)}
    for c, xyz, au in g.observations():
        cases, bounds = zip(*g.measured(xyz, au, rates, g.AGES[c]))
        assert tuple(s.coverage for s in cases[0]) == expected.pop(c)
        assert all(s.overshoot() for pair in cases for s in pair) == (c == 'C5n.2n')
        if c == 'C5n.2n':
            assert cases[0][0].median == pytest.approx(-42.8, abs=.05)
            assert min(v[-1] for v in bounds) > max(g.mapped_variation(xyz, axis, w) for w in rates)
    assert not expected
