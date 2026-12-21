from itertools import combinations

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import ridge as r


def estimate(rotation, variance=0):
    return r.Estimate(np.empty((0, 5)), rotation, np.eye(3) * variance)


def test_forecast_noncommuting_stage():
    old = Rotation.from_euler('x', 20, degrees=True)
    stage = Rotation.from_euler('y', -2, degrees=True)
    issue = stage * old
    pred = r.forecast(estimate(old), estimate(issue), 4, 8)
    for k in ('velocity', 'shrink'):
        assert (pred[k] * (stage * stage * issue).inv()).magnitude() < 1e-14
    assert (pred['decay'] * issue.inv()).magnitude() == pytest.approx(
        np.deg2rad(10 * (1 - np.exp(-0.4))))
    with pytest.raises(ValueError):
        r.forecast(estimate(old), estimate(issue), -1, 3)


def test_uncertain_issue_corrected_towards_older():
    old, issue = Rotation.identity(), Rotation.from_rotvec([0.01, 0, 0])
    variance = np.deg2rad(1) ** 2  # same as prior over five Myr
    pred = r.forecast(estimate(old), estimate(issue, variance), 5, 5)
    assert pred['shrink'].magnitude() == pytest.approx(0.01)
    pred = r.forecast(estimate(old, variance), estimate(issue), 5, 5)
    assert pred['shrink'].magnitude() == pytest.approx(0.015)


def test_overlap_both_flanks_and_nearby_sections():
    data = r.hellinger.load()
    a, b = data['C23o'], data['C24o']
    overlap = set(map(tuple, a[:, [0, 2, 3]])) & set(map(tuple, b[:, [0, 2, 3]]))
    assert sorted(p[0] for p in overlap) == [1] * 12 + [2] * 15
    trimmed = r.target_rows(a, 'C23o', b, 'with FZ')
    assert len(trimmed) == len(a) - 27
    assert set(trimmed[:, 1]).isdisjoint(r.REPEATED['C23o'])
    mag = r.target_rows(a, 'C23o', b, 'primary')
    inputs = mag[:1].copy()
    inputs[0, 2] += 0.01
    assert len(r.target_rows(a, 'C23o', inputs, 'primary')) == len(mag)
    assert inputs[0, 1] not in r.target_rows(a, 'C23o', inputs, '10 km')[:, 1]


def test_archive_proximity_is_confined_to_inferred_fracture_zones():
    data = r.hellinger.load()
    pairs = 0
    for i, j in combinations(r.CHRON, 2):
        a, b = data[i], data[j]
        chords = np.linalg.norm(r.cartesian(a)[:, None] - r.cartesian(b), axis=2)
        same = a[:, None, 0] == b[None, :, 0]
        u, v = np.where(same & (2 * r.RADIUS * np.arcsin(chords / 2) < 10))
        if len(u):
            pairs += 1
            assert set(a[u, 1]).issubset(r.CHRON[i][3])
            assert set(b[v, 1]).issubset(r.CHRON[j][3])
    assert pairs == 12


def test_primary_design_and_direction():
    data = r.hellinger.load()
    fits = r.estimates(data)
    assert 'C26y' not in fits
    for name, sections in r.REPEATED.items():
        assert set(fits[name].rows[:, 1]).isdisjoint(sections)
    # African points are systematically farther north. Reconstruct southward.
    points = r.cartesian(data['C34y'][data['C34y'][:, 0] == 2])
    assert np.all(fits['C34y'].rotation.apply(points)[:, 2] < points[:, 2])
    primary = r.hindcast(data, fits)
    assert len(primary) == 29 and len(r.by_issue(primary)) == 9
    assert any(t.target == 'C26y' for t in primary)
    assert all(3 <= t.lead <= 20 and np.isfinite(t.scores).all() for t in primary)
    assert all(r.GTS12[t.old] > r.GTS12[t.issue] for t in primary)
    changed = r.hindcast(data, fits, r.CK95)
    assert [(t.old, t.issue, t.target) for t in primary] == [
        (t.old, t.issue, t.target) for t in changed]
