import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import pick_shifts as p
from antarctic_drift.direction import T, stages


def test_sides_follow_the_rotation():
    rotation = Rotation.from_euler('z', 10, degrees=True).as_matrix()
    north = Rotation.from_euler('z', np.linspace(0, 5, 20)[:, None], degrees=True).apply([.6, 0, -.8])
    south = north @ rotation.T
    au, gap = p.sides(np.vstack([north, south]), rotation)
    assert au[:20].all() and not au[20:].any()
    assert gap.max() < 1e-6


def test_nearest_perturbation_matches_projection():
    start, end, old, recent = next(stages())
    stage = recent @ old.T
    points = Rotation.random(30, random_state=0).apply([0, 0, 1])
    n = np.cross(points, T)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    q = Rotation.from_matrix(stage).as_quat(canonical=True)
    for end_name in ('old', 'recent'):
        deg, *_ = p.solve(stage, points, n, points, end_name, 'nearest')
        assert deg == pytest.approx(np.degrees(2*np.arcsin(abs(q[:3] @ T))))
        for objective in ('max', 'residual'):
            assert p.solve(stage, points, n, points, end_name, objective)[0] >= deg - 1e-9


def test_each_chron_matches_its_own_conjugate():
    data = p.picks()
    finite = {}
    for start, end, old, recent in stages():
        finite[start], finite[end] = old, recent
    for chron, age in p.AGES.items():
        if age in finite:
            au, _ = p.sides(data[chron], finite[age])
            moved = data[chron][au] @ finite[age].T
            assert min(p.AGES, key=lambda c: np.median(p.nearest(moved, data[c]))) == chron
