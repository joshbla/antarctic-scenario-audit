import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import turn_scale as c, turns as t


def test_table_paths_against_published_grid():
    edges = c.links()
    annual = c.whole_myr(t.PLATES+(102, 503, 709))
    cap, pair, switch = t.maximum(c.pairs(annual), 10)
    assert (pair, switch) == ((501, 801), 43)
    assert cap == pytest.approx(10.28763, abs=.00001)
    for p, r in c.history(edges, np.arange(32, 80)).items():
        assert max(t.separation(r, annual[p][32:80])) < .0031
    for age in (51.724, 59.237):
        for r in c.history(edges, [age, age+1e-8]).values():
            assert t.separation(r[0], r[1]) < .019


@pytest.mark.parametrize('clock,age,peak', [(c.TABLE_AGES, 42.93, 10.50461),
                                             (c.GTS12, 43.01, 10.44032), (c.CK95, 42.64, 10.94987)])
def test_effect_of_clock(clock, age, peak):
    values = c.scan(c.links(), clock)
    cap, pair, switch = max((max(d), p, 42+d.argmax()/100) for p, d in values.items())
    assert (pair, switch) == ((501, 801), age)
    assert cap == pytest.approx(peak, abs=.00001)


def test_speed_example_preserves_each_link():
    edges = c.links()
    extra = c.with_c30(edges)
    assert t.separation(extra[511, 802](66.38), edges[511, 802](66.38)) == pytest.approx(.3664, abs=.0001)
    for base in (edges, extra):
        alt = c.varied_speed(base)
        for key, original in base.items():
            times = original.times
            changed = alt[key]
            np.testing.assert_allclose(t.separation(changed(times), original(times)), 0, atol=1e-10)
            for x in np.setdiff1d(changed.times, times):
                i = times.searchsorted(x)
                a, b = times[i-1:i+1]
                r, m, s = changed([a, x, b])
                span = t.separation(r, s)
                assert t.separation(r, m)+t.separation(m, s) == pytest.approx(span)
                speeds = [t.separation(r, m)/(x-a), t.separation(m, s)/(b-x)]
                assert min(speeds) >= .199999*span/(b-a)
                assert max(speeds) <= 1.800001*span/(b-a)
        for paths, above in [(base, False), (alt, True)]:
            r = c.pairs(c.history(paths, [57.4, 67.4, 77.4]))[301, 501]
            assert bool(t.changes(r, 1, 1)[0] > 13.39) == above


def test_feasible_midpoint_with_map_error():
    _, _, ma, _, mb = t.early_rotations('novon')
    target = Rotation.from_matrix(ma.T @ mb)
    root = target**.5
    baseline = t.s.geodetic(10).T @ t.s.ANT
    w, _ = Rotation.align_vectors(root.inv().apply(t.s.ANT), baseline)
    for cap in [10.50461, 13.39]:
        lower, upper = c.midpoint_range(target, cap)
        first = root * w**min(1, np.deg2rad((cap+2)/2)/w.magnitude())
        residual = first*first*target.inv()
        end = residual**min(1, np.deg2rad(2)/residual.magnitude()) * target
        assert t.separation(end, target) <= 2.000001
        assert t.separation(end*first.inv(), first) <= cap+1e-6
        departure = t.angle(first.inv().apply(t.s.ANT), baseline)*6371
        assert lower <= departure < 161
        assert departure == pytest.approx(upper, abs=1e-4)
