"""Compare relative motion with both resolved tidal maps. See docs/models/clock.md."""

import numpy as np
from scipy.spatial.transform import Rotation

from . import stations
from .closure import early_rotations
from .latitude_pilot import angle, unit_vector, verify_inputs
from .opening import AU, geodesy, knots, stage
from .scenarios import ANT

# DeMets et al. Table 2(a) (1990) and Table 2 (1994), Australia wrt Antarctica.
POLE = unit_vector(13.2, 38.2)
NUVEL1 = .68 * POLE
NUVEL1A = .65 * POLE
RATE_ERROR = .03  # degrees/Myr
POLE_ERROR = 3.  # degrees
MAP_ERROR = 2.  # degrees, both continents combined


def errors(target, omega, times):
    """Marker and full rotation errors in degrees for a fixed relative vector."""
    predicted = Rotation.from_rotvec(np.outer(times, omega), degrees=True)
    p = predicted.inv().apply(ANT)
    q = target.inv().apply(ANT)
    marker = np.arctan2(np.linalg.norm(np.cross(p, q), axis=1), p @ q)
    return np.degrees([marker, (predicted * target.inv()).magnitude()])


def spread(omega, times, spin):
    """Upper bound in degrees on deviation from nominal relative rotation."""
    rate = np.linalg.norm(omega)
    dv = np.hypot(RATE_ERROR, 2*np.sqrt(rate*(rate+RATE_ERROR))*np.sin(np.radians(POLE_ERROR/2)))
    return dv*times + .5*np.radians(spin)*rate*times**2


def travel(omega, times, spin):
    """Lower bound on marker displacement for the entire input range, in degrees."""
    rate = np.linalg.norm(omega)
    start = abs(np.pi/2 - angle(omega/rate, ANT)) + np.radians(POLE_ERROR)
    swing = np.radians((spin + (rate+RATE_ERROR)/2)*times)
    if rate <= RATE_ERROR or spin < 0 or np.any(times < 0) or np.any(start+swing > np.pi/2):
        raise ValueError('Requires forward motion and positive projection')
    mean_cos = np.cos(start+swing/2) * np.sinc(swing/(2*np.pi))
    return np.degrees(2*np.arcsin(.5*np.radians(rate-RATE_ERROR)*times*mean_cos))


def bounds(target, omega, times, spin=1.):
    """Signed margins. Only positive values certify a miss."""
    margin = errors(target, omega, times) - spread(omega, times, spin) - MAP_ERROR
    distance = np.degrees(angle(ANT, target.inv().apply(ANT)))
    shortfall = travel(omega, times, spin) - distance - MAP_ERROR
    return np.maximum(margin, shortfall)


def map_check():
    times = np.linspace(0, 25, 2501)
    for scenario in ('novon', 'pun'):
        _, _, ant, east, aus = early_rotations(scenario)
        for fit, matrix in [('whole', ant), ('east', east)]:
            target = Rotation.from_matrix(matrix.T @ aus)
            print(scenario, fit, 'Antarctic rotation, relative marker travel (deg)',
                  np.degrees([Rotation.from_matrix(matrix).magnitude(), angle(ANT, target.inv().apply(ANT))]))
            for name, omega in [('NUVEL-1A', NUVEL1A), ('PMM', geodesy(AU))]:
                gap = errors(target, omega, times)
                margins = bounds(target, omega, times)
                # Every true trajectory has speed <= rate + RATE_ERROR between samples.
                pad = (np.linalg.norm(omega)+RATE_ERROR)*.005
                print(name, 'marker / rotation: gap at 20, best Myr, best gap, '
                      'margin at 20, continuous lower bound')
                print(np.column_stack((gap[:, 2000], times[gap.argmin(axis=1)], gap.min(axis=1),
                                       margins[:, 2000], margins.min(axis=1)-pad)).round(4))
                print('19–25 Myr marker lower bound', round(float(margins[0, 1900:].min()-pad), 4))
                print('20 Myr marker margins at spin 0, 1, 2 deg/Myr',
                      [round(float(bounds(target, omega, np.array([20]), s)[0, 0]), 4) for s in (0, 1, 2)])


def rate_check():
    data = stations.sites()
    a, b = stations.ANTARCTIC, stations.AUSTRALIAN
    actual = np.array([[stations.observed(data[i], data[j]) for j in b] for i in a])
    rotations = knots(verify_inputs()['matthews'], AU)
    forecasts = {'38.1–20.1 Ma': stations.rates(data, rotations, 38.1, 20.1)}
    old = stage(rotations[38.1], rotations[20.1], 18.)
    for name, omega in [('old rate at modern sites', old), ('NUVEL-1', NUVEL1), ('NUVEL-1A', NUVEL1A)]:
        forecasts[name] = np.array([[stations.predicted(data[i].point, data[j].point,
                                                       np.eye(3), omega, 0) for j in b] for i in a])
    # The only series in this sample starting in 1995 or later (MIDAS field 3).
    late = np.ix_([a.index('DUM1'), a.index('SYOG')], [b.index('TOW2')])
    scores = {}
    for name, rates in forecasts.items():
        err = abs(rates-actual)
        drops = [np.median(np.delete(err, i, axis=axis))
                 for axis in (0, 1) for i in range(err.shape[axis])]
        scores[name] = [np.median(rates), np.median(err), min(drops), max(drops), np.median(err[late])]
    return np.median(actual), scores


if __name__ == '__main__':
    observed, results = rate_check()
    print('Opening mm/yr: median observed', observed)
    for model, scores in results.items():
        print(model, 'median rate, median abs error, site deletion range, late median abs error',
              np.round(scores, 3))
    map_check()
