import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import davies as d
from antarctic_drift.latitude_pilot import angle, unit_vector


@pytest.fixture(scope='module')
def station_sample():
    data = d.stations.sites()
    pairs = [(data[i], data[j]) for i in d.stations.ANTARCTIC for j in d.stations.AUSTRALIAN]
    actual = np.array([d.stations.observed(x, y) for x, y in pairs])
    return data, pairs, actual


def test_geological_comparator(station_sample):
    data, _, actual = station_sample
    assert max(abs(actual-d.opening(data, d.clock.NUVEL1A))) < 2.62


@pytest.mark.parametrize('name', d.FILES)
def test_original_stages_and_gps(name, station_sample):
    m = d.model(name)
    novo = name.startswith('2_')
    ant25 = (2.22, 86.77, 17.97) if novo else (5.09, 89.7, 3.59)
    aus25 = (50.43, 66.09, 18.3) if novo else (20.27, 52.53, 14.41)

    def pole(lat, lon, degrees):
        return Rotation.from_rotvec(unit_vector(lat, lon)*degrees, degrees=True)

    a, b = d.stages(m, 20)
    aus = pole(*aus25) * pole(26.5366, 59.5075, .5459).inv()
    for r, stage in [(a, pole(*ant25)), (b, aus)]:
        np.testing.assert_allclose(r.as_rotvec(), stage.as_rotvec()*.8, atol=1e-10)
    delta = d.scenarios.separation_change(a.as_matrix(), b.as_matrix())
    assert delta == pytest.approx(-2.4406 if novo else 8.5862, abs=.0001)
    target = a.inv()*b
    error = d.clock.errors(target, d.geodesy(d.AU), [20])[0, 0]*d.scenarios.KM_PER_DEG
    assert error == pytest.approx(1734.16 if novo else 498.02, abs=.01)

    # Differentiate actual station distances under separate GPlates rotations.
    data, pairs, actual = station_sample
    dt = .0001
    a, b = d.stages(m, dt)
    finite = [6371*(angle(a.apply(x.point), b.apply(y.point))-angle(x.point, y.point))/dt
              for x, y in pairs]
    rates = d.opening(data, d.initial(m))
    np.testing.assert_allclose(rates, finite, atol=.0001)
    assert min(actual-rates) > (58 if novo else 20)
