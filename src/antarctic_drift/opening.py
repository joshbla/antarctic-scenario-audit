"""Hindcast relative motion at four spreading systems. See docs/models/opening.md."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.spatial.transform import Rotation

from .latitude_pilot import angle, verify_inputs
from .transfer import euler_matrix, unit_vector


@dataclass(frozen=True)
class Pair:
    name: str
    moving: int
    fixed: int
    point: np.ndarray
    reference: np.ndarray
    start: float
    short_start: float


AU = Pair('AU-AN', 801, 802, unit_vector(-25, 135), unit_vector(-80, 90), 38.1, 33.5)
PAIRS = (
    AU,
    Pair('SA-NU', 201, 701, unit_vector(-15, -50), unit_vector(-15, 20), 40.1, 33.1),
    Pair('EU-NA', 301, 101, unit_vector(55, 30), unit_vector(55, -85), 47.9, 33.1),
    Pair('AN-NU', 802, 701, unit_vector(-80, 90), unit_vector(-25, 25), 47.9, 33.1),
)

# Cartesian mas/year, ITRF2014-PMM via MintPy. See data/SOURCES.md.
PMM = {
    801: (1.510, 1.182, 1.215), 802: (-.248, -.324, .675),
    201: (-.270, -.301, -.140), 701: (.099, -.614, .733),
    301: (-.085, -.531, .770), 101: (.024, -.694, -.063),
}


def geodesy(pair):
    return np.subtract(PMM[pair.moving], PMM[pair.fixed]) / 3.6  # degrees/Myr


def knots(path, pair):
    """Only direct rotations; no interpolation, circuit composition or smoothing."""
    result = {}
    for line in path.read_text(encoding='latin1').splitlines():
        fields = line.partition('!')[0].split()
        if len(fields) != 6 or fields[0] != str(pair.moving) or fields[5] != str(pair.fixed):
            continue
        age, lat, lon, theta = map(float, fields[1:5])
        if 0 <= age <= 67.7:
            if age in result:
                raise ValueError(f'duplicate {age} for {pair.name}')
            result[age] = euler_matrix(lat, lon, theta)
    if not np.allclose(result[0], np.eye(3)):
        raise ValueError('Expected identity today')
    return result


def separation(pair, orientation):
    return 6371 * angle(pair.reference, orientation @ pair.point)


def stage(old, recent, duration):
    if duration <= 0:
        raise ValueError('Require a positive training interval')
    return Rotation.from_matrix(recent @ old.T).as_rotvec(degrees=True) / duration


def change(pair, origin, omega, horizon):
    future = Rotation.from_rotvec(omega * horizon, degrees=True).as_matrix() @ origin
    return separation(pair, future) - separation(pair, origin)


@dataclass
class Forecast:
    omega: np.ndarray
    full: float
    half: float
    linear: float


def forecast(pair, old, origin, duration, horizon):
    if horizon <= 0:
        raise ValueError('Require a positive horizon')
    omega = stage(old, origin, duration)
    return Forecast(omega, change(pair, origin, omega, horizon),
                    change(pair, origin, .5*omega, horizon),
                    (separation(pair, origin) - separation(pair, old))*horizon/duration)


def report(pair, rotations, start, origin, target=0):
    pred = forecast(pair, rotations[start], rotations[origin], start-origin, origin-target)
    actual = separation(pair, rotations[target]) - separation(pair, rotations[origin])
    errors = [abs(x-actual) for x in (pred.full, pred.half, 0., pred.linear)]
    print(f'{pair.name} {start:g}→{origin:g}→{target:g} Δ {actual:.1f} predicted {pred.full:.1f}',
          'km errors', *(f'{x:.1f}' for x in errors), end='')
    if target == 0:
        print(' | °/Myr', *(f'{np.linalg.norm(k*pred.omega-geodesy(pair)):.4f}'
                             for k in (1, .5, 0)), end='')
    print()


def main():
    paths = verify_inputs()
    print('Errors: full, half, zero, linear (distance only)')
    for pair in PAIRS:
        r = knots(paths['matthews'], pair)
        other = knots(paths['merdith'], pair)
        for age in (pair.start, pair.short_start, 20.1, 10.9, 0):
            np.testing.assert_array_equal(other[age], r[age])
        report(pair, r, pair.start, 20.1)
        report(pair, r, pair.short_start, 20.1)
        report(pair, r, 20.1, 10.9)

    r = knots(paths['matthews'], AU)
    report(AU, r, 67.7, 43.8, 20.1)
    report(AU, r, 43.8, 20.1)
    for lon in (45, 110, 135):
        report(replace(AU, name=f'75S {lon}E', reference=unit_vector(-75, lon)), r, AU.start, 20.1)
    for h in (10, 20):
        print(f'+{h} Myr separation change in km (20.1 Ma stage, 10.9 Ma stage, geodesy)')
        velocities = [stage(r[t], r[0], t) for t in (20.1, 10.9)]
        print(*(f'{change(AU, r[0], w, h):.1f}' for w in [*velocities, geodesy(AU)]))


if __name__ == '__main__':
    main()
