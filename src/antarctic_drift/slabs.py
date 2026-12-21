"""Test a trench-normal pull correction. See docs/models/slabs.md."""

from dataclasses import dataclass

import numpy as np
from numpy.linalg import norm

from .cohorts import RADIUS, orientation
from .latitude_pilot import RAW, rotation_matrix, verify_inputs
from .opening import AU, PAIRS, PMM, change, geodesy, knots, stage
from .trenches import inputs, nearest, resolve


ORIGIN = 20.1
SCALE = .5 * 50e6 / 5000  # degrees/Myr per inverse km


@dataclass
class Pull:
    area: float
    length: float
    torque: np.ndarray

    def velocity(self):
        return SCALE * self.torque / self.area


def pull(plate, area, edges, older=None):
    if area <= 0:
        raise ValueError(f'No resolved area for plate {plate}')
    if older is not None:
        prior = [e for e in older if e.lower_plate() == plate]
    result = Pull(area, 0., np.zeros(3))
    for edge in edges:
        if edge.lower_plate() != plate:
            continue
        sign = 1 if edge.polarity == 'Left' else -1
        for arc in edge.line.get_segments():
            if arc.is_zero_length():
                continue
            if older is not None and (not prior or nearest(arc.get_arc_point(.5), prior)[0] > 1000):
                continue
            # Left normal = r × tangent, so r × normal = -tangent.
            result.torque += sign * RADIUS * np.subtract(arc.get_start_point().to_xyz(),
                                                        arc.get_end_point().to_xyz())
            result.length += RADIUS * arc.get_arc_length()
    return result


def snapshot(model, features, age):
    polygons = []
    edges, omitted = resolve(model, features, age, polygons=polygons)
    print(f'{age:g} Ma: omitted {omitted:.1f} km; ID, area (million km²), length, net (km)')
    result = {}
    for plate in sorted(PMM):
        area = RADIUS**2 * sum(t.get_resolved_geometry().get_area() for t in polygons
                              if t.get_feature().get_reconstruction_plate_id() == plate)
        p = pull(plate, area, edges)
        result[plate] = p
        print(plate, f'{area/1e6:.2f} {p.length:.1f} {norm(p.torque):.1f}')
    return result, edges


def relative(model, pulls, pair, age, origin):
    def matrix(t, i):
        return rotation_matrix(orientation(model, t, i))

    def carried(i):
        return matrix(origin, i) @ matrix(age, i).T @ pulls[i].velocity()

    return matrix(origin, pair.fixed).T @ (carried(pair.moving) - carried(pair.fixed))


def forecasts(w, s):
    return np.array([w, .5*w, .75*w, .75*w + .25*s])


def diagnostic(w, s, target):
    """Best scalar shrinkage, its error, residual along pull, all in hindsight."""
    fraction = np.clip(w @ target / (w @ w), 0., 1.) if norm(w) else 0.
    residual = target - fraction*w
    projection = residual @ s / norm(s) if norm(s) else 0.
    return np.array([fraction, norm(residual), projection])


def margin(a, b, target):
    """Signed distance to the error tie plane, positive if a wins."""
    direction = a - b
    if not norm(direction):
        return 0.
    return (target - (a+b)/2) @ direction / norm(direction)


def main():
    model, features = inputs()
    reference = verify_inputs()['matthews']
    _, omitted = resolve(model, features, ORIGIN)
    print(f'{ORIGIN:g} Ma: omitted {omitted:.1f} km')
    older, omitted = resolve(model, features, 31)
    print(f'31 Ma: omitted {omitted:.1f} km')
    primary, edges = snapshot(model, features, 21)
    screened = {i: pull(i, p.area, edges, older) for i, p in primary.items()}
    print('Screened lengths (km)', {i: round(p.length, 1) for i, p in screened.items()})
    younger, _ = snapshot(model, features, 20)
    modern, _ = snapshot(model, features, 0)
    print('Errors full/half/75%/blend, °/Myr; best fraction/error/projection; margins vs full/75%')
    scores = []
    for pair in PAIRS:
        r = knots(RAW / 'muller.rot', pair)
        check = knots(reference, pair)
        for t in (ORIGIN, pair.start, pair.short_start):
            np.testing.assert_array_equal(r[t], check[t])
        target = geodesy(pair)
        s = relative(model, primary, pair, 21, ORIGIN)
        print(pair.name, 'pull', s.round(5), 'magnitude', round(norm(s), 5))
        for label, start, vector in (
            ('primary', pair.start, s), ('short', pair.short_start, s),
            ('weak', pair.start, .5*s), ('strong', pair.start, 2*s),
            ('screen', pair.start, relative(model, screened, pair, 21, ORIGIN)),
            ('look-ahead', pair.start, relative(model, younger, pair, 20, ORIGIN)),
        ):
            w = stage(r[start], r[ORIGIN], start-ORIGIN)
            pred = forecasts(w, vector)
            errors = norm(pred-target, axis=1)
            if label == 'primary':
                scores.append(errors)
            print(label, errors.round(5), diagnostic(w, vector, target).round(5),
                  np.round([margin(pred[-1], pred[i], target) for i in (0, 2)], 5))
    for drop in (None, *sorted(PMM)):
        kept = [row for row, pair in zip(scores, PAIRS) if drop not in (pair.moving, pair.fixed)]
        print('drop', drop, 'mean', np.mean(kept, axis=0).round(5))
    s = relative(model, modern, AU, 0, 0)
    print('Modern pull', s.round(5), 'separation changes in km, full/half/75%/blend')
    for horizon in (10, 20):
        print(horizon, np.round([change(AU, np.eye(3), v, horizon)
                                 for v in forecasts(geodesy(AU), s)], 2))


if __name__ == '__main__':
    main()
