import numpy as np
import pytest

from antarctic_drift import spreading as s
from antarctic_drift import surveys as m


def test_local_fit_conjugate_sections():
    frame = m.basis('Lw')
    rows = []
    for j, slope in enumerate([.4, -.2], 1):
        for flank in [1, 2]:
            for x in [-30, -7, 10, 20]:
                u = (x + 12 * flank) / m.R
                v = (j * 50 + 140 * (flank - 1)) / m.R + slope * u
                a, b, c = [np.cos(u)*np.cos(v), np.cos(u)*np.sin(v), np.sin(u)] @ frame
                rows.append([flank, j, np.rad2deg(np.arcsin(c)), np.rad2deg(np.arctan2(b, a)), j])
    rows = np.array(rows)
    est = m.local(rows, frame)
    assert est.km == pytest.approx(140)
    assert est.df == 12
    assert m.local(rows[rows[:, 0] == 1], frame) is None
    # Moving the southern flank north by D should close the gap.
    moved = rows.copy()
    idx = rows[:, 0] == 1
    a, b, c = m.rotation(frame, est.km).apply(m.xyz(rows[idx, 2:4])).T
    moved[idx, 2:4] = np.rad2deg(np.column_stack((np.arcsin(c), np.arctan2(b, a))))
    assert m.local(moved, frame).km == pytest.approx(0, abs=1e-9)


@pytest.mark.parametrize('pair', ['Sm', 'Lw'])
def test_design(pair):
    a, b, pool = m.surveys(pair)
    assert len(a) == len(b) == len(pool) == 21
    for k in pool:
        assert len(a[k]) + len(b[k]) == len(pool[k])
        assert not set(map(tuple, a[k])) & set(map(tuple, b[k]))
    groups = s.estimates(pair)
    cases = list(s.schedule(groups))
    assert {c.side for c in cases} == {0, 1}
    for c in cases:
        assert c.target in groups[1 - c.side] and 3 <= c.lead <= 20
        known = sorted((k for k in groups[c.side] if s.GTS20[k] > s.GTS20[c.issue]), key=s.GTS20.get)
        assert c.older == (known[0], known[1], known[3])
        for ages in (s.GTS20, s.GTS12):
            pos = {k: 3 + 14 * ages[k] for k in (*known, c.issue)}
            pred = s.forecast(c, pos, ages)
            assert pred[0] == pos[c.issue]
            np.testing.assert_allclose(pred[1:], 3 + 14 * ages[c.target])


def test_weighting():
    cases = {s.Case(j, i, (), t): val for j, i, t, val in
             [(0, 'a', 'x', 1), (0, 'a', 'y', 3), (1, 'a', 'x', 4), (0, 'b', 'x', 7)]}
    np.testing.assert_allclose(s.by_issue(cases), [3, 7])


def test_agreement_shared_dates_only():
    keys = list(s.GTS20)[:5]
    a = {k: np.array([t, 3*t]) for k, t in s.GTS20.items() if k in keys}
    b = {k: v + 2 for k, v in a.items() if k != keys[0]}
    a[keys[0]] *= -10
    sd, product = s.agreement([a, b])
    np.testing.assert_allclose(sd, np.sqrt(2))
    np.testing.assert_allclose(product, 0, atol=1e-15)
