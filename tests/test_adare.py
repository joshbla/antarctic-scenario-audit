import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import adare as a, balleny as b, hellinger as h
from antarctic_drift.stations import Site


def test_historical_rotation_direction_and_later_motion_cancel():
    # On the equator a positive z spin moves east.
    later = Rotation.from_rotvec([.3, .1, .2])
    r = {c: Rotation.from_rotvec([0, 0, -10*t/a.RADIUS]) * later for c, t in a.AGES.items()}
    np.testing.assert_allclose(a.stages(r) @ a.projection(0, 0, True), 10)
    np.testing.assert_allclose(a.stages(r) @ a.projection(0, 0, False), 0, atol=1e-10)


def test_spin_and_north_projection():
    omega = np.array([2., -3., 4.])
    points = np.eye(3)
    fitted = a.spin([Site(x, np.cross(omega, x)) for x in points])
    np.testing.assert_allclose(fitted, omega)
    assert fitted @ a.projection(0, 0, False) == pytest.approx(3)


def test_warning_threshold():
    assert a.forecasts(8, 6, 7).tolist() == [6, 6, 3, 0, 7]
    assert a.forecasts(8, 5, 7).tolist() == [2.5, 5, 2.5, 0, 7]
    assert a.forecasts(8, -1, 7)[0] == -1


def test_local_limit_and_disjoint_sections():
    r = a.picks('C12o', 3)
    control = a.picks('C12o', 1)
    assert (len(r), len(control)) == (93, 126)
    assert set(r[:, 1]).isdisjoint(control[:, 1])
    assert control[:, 3].min() > 80
    with pytest.raises(h.OptimizationError, match='local limit'):
        h.fit_details(r, local_limit_deg=.01)
    with pytest.raises(ValueError, match='local_limit_deg'):
        h.fit_details(r, local_limit_deg=-1)


def test_adare_warning_and_site_influence():
    fits = {c: a.solve(3, c) for c in a.AGES}
    axis = a.projection(-71, 173, True)
    rates = a.stages({c: f.rotation for c, f in fits.items()}) @ axis
    np.testing.assert_allclose(rates, [10.28, 14.30, 11.52], atol=.01)
    gps = a.gps_spins(a.sites() | a.sites(a.WEST, 10), a.WEST) @ axis
    assert gps[0] < -5000
    assert gps[1+a.WEST.index('KHLR')] == pytest.approx(2.49, abs=.01)


def test_circuit_archive_and_published_pole():
    west, corridor, young = b.inputs()
    assert (len(west), len(corridor), len(young)) == (115, 12, 32)
    counts, _ = b.catalogue('granot18.gmt')
    assert counts == {'C8n.2no': 97, 'C3An.1ny': 18}
    distances = b.overlap(west, b.catalogue('cande04.gmt')[1])
    assert len(distances) == 85 and distances.max() < .001
    fit = h.fit_details(young)
    np.testing.assert_allclose(h.rotation_to_euler(fit.rotation), [-43.18, -169.14, 7.55], atol=.005)
    assert fit.kappahat == pytest.approx(2.28, abs=.005)
    lock = h.fit_details(west).rotation
    assert b.offsets(corridor, lock).min() > 29
    assert b.offsets(corridor, h.euler_to_rotation(-11.88, -145.66, 15.98)).max() < 6
