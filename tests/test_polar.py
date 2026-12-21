import numpy as np
import pytest

from antarctic_drift import polar as p
from antarctic_drift.latitude_pilot import unit_vector


def test_ties():
    a = unit_vector(-80, 0)
    assert p.tie_shifts(a, a) == (0, 0)
    assert p.tie_shifts(a, unit_vector(-60, 0)) == pytest.approx((10, 20))
    assert p.tie_shifts(a, unit_vector(-60, 180)) == pytest.approx((10, 10))
    assert p.tie_shifts(a, unit_vector(-80, 70)) == pytest.approx((0, 0))


def test_area_and_cap_direction():
    land = np.ones((len(p.LAT), len(p.LON)), dtype=bool)
    assert p.AREA.sum()*len(p.LON) == pytest.approx(4*np.pi*6371**2/1e6)
    full = 2*np.pi*6371**2*(1 - np.cos(np.radians(p.RADIUS)))/1e6
    assert p.cap_area(land, 17, 171) == pytest.approx(full, abs=.01)
    # Near the seam at 50°S. Only the cap tilted toward this longitude hits it.
    land[:] = False
    land[160, -1] = True
    assert p.cap_area(land, 20, 0) == p.AREA[160]
    assert p.cap_area(land, 20, 180) == 0


def test_bounds_include_unsampled_poles_and_interior_extreme():
    # A polar ring fits completely at shift zero. Tilting any way loses land.
    land = np.zeros((len(p.LAT), len(p.LON)), dtype=bool)
    land[89:92] = True
    upper = p.disk_extremes(land, False, 3)
    lower = p.disk_extremes(land, True, 3)
    assert np.allclose(upper, p.cap_area(land, 0, 0))
    assert np.all(np.diff(lower) <= 0)
    assert lower[-1] < p.cap_area(land, 2.91, 123.39) < upper[-1]


def test_scenario_marker_and_area_comparisons():
    with p.grids() as archive:
        a, b = (p.marker(archive, s, 20)[0] for s in ('novon', 'pun'))
        assert p.tie_shifts(a, b) == pytest.approx((3.73, 9.28), abs=.02)
        assert p.latitude(p.marker(archive, 'amn', 200)[0]) == pytest.approx(-79.33, abs=.02)
        _, mainland, most = p.report(archive, 'amn')
        assert mainland[-1] > 3.55
        for name in ('novon', 'pun', 'aurn'):
            _, total, least = p.report(archive, name)
            assert total[-1] < 3.30
            if name == 'aurn':
                assert least > 3.52 > 3.41 > most
