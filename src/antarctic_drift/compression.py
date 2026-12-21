"""Signed flux across mapped faults. See docs/models/compression.md."""

import csv
from collections import Counter
from dataclasses import dataclass
from itertools import groupby

import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation

from .cohorts import RADIUS, orientation
from .latitude_pilot import RAW, file_sha256, rotation_matrix
from .trenches import inputs, resolve


STEPS = RAW / 'PB2002_steps.csv'
SHA = '840dd47195723826ad5c918925edf66734e5227d776a6f027bcb02d28cb5865a'
IDS = {'AN': 802, 'AF': 701, 'SO': 709, 'AU': 801, 'PA': 901, 'NZ': 911,
       'SA': 201, 'SC': 818, 'JZ': 923, 'SW': 815}
SECTORS = {'Andrew Bain': (44, 57), 'Shackleton': (3364, 3370),
           'Hjort': (4366, 4378), 'Puysegur': (4305, 4325)}


@dataclass
class Trace:
    first: int
    pair: tuple[int, int]  # left, right in direction of traversal
    line: pg.PolylineOnSphere


def trace(rows):
    first, label = rows[0][:2]
    if any(a[5:7] != b[3:5] or b[1] != label for a, b in zip(rows, rows[1:])):
        raise ValueError('Discontinuous steps')
    points = [(float(r[4]), float(r[3])) for r in rows]
    points.append((float(rows[-1][6]), float(rows[-1][5])))
    return Trace(int(first), (IDS[label[:2]], IDS[label[-2:]]), pg.PolylineOnSphere(points))


def inventory():
    if file_sha256(STEPS) != SHA:
        raise ValueError('Unexpected Bird steps file')
    with STEPS.open() as f:
        reader = csv.reader(f)
        next(reader)
        rows = list(reader)
    named = {name: trace(rows[i-1:j]) for name, (i, j) in SECTORS.items()}
    runs = [trace(list(group)) for (label, kind), group in groupby(rows, lambda r: (r[1], r[15]))
            if 'AN' in label and kind == 'OTF']
    return runs, named


def stages(model, pair):
    """Left relative to right at present, radians/Myr. Present orientations are identity."""
    def omega(age):
        left, right = (orientation(model, age, p) for p in pair)
        stage = rotation_matrix(left.get_inverse() * right)
        return Rotation.from_matrix(stage).as_rotvec() / age
    return np.array([omega(age) for age in (1, 5, 10)])


def rates(line, omega, *, smooth=False):
    """Net shortening in mm/yr, normalized by mapped or smoothed length."""
    a, b = line[0], line[-1]
    angle = pg.GeometryOnSphere.distance(a, b) if smooth else line.get_arc_length()
    return RADIUS * (omega @ (np.array(b.to_xyz()) - a.to_xyz())) / angle


def bounds(line, omega, km=10, error=1):
    """Exact extrema for independent endpoint caps with fixed reference length."""
    speed = np.linalg.norm(omega, axis=1)
    axis = omega / speed[:, None]

    def maximum(point, sign):
        theta = np.arccos(np.clip(sign * (axis @ point.to_xyz()), -1, 1))
        return np.cos(np.maximum(theta - km / RADIUS, 0))

    def upper(sign):
        delta = maximum(line[-1], sign) + maximum(line[0], -sign)
        return np.max(RADIUS * speed * delta / line.get_arc_length()) + error

    return -upper(-1), upper(1)


def tilted(line, omega, degrees, error=1):
    """Rotate the whole trace about the midpoint of the endpoint great circle."""
    a, b = np.array([p.to_xyz() for p in (line[0], line[-1])])
    axis = (a + b) / np.linalg.norm(a + b)
    along = rates(line, omega)
    across = RADIUS * (omega @ np.cross(axis, b - a)) / line.get_arc_length()
    amplitude = np.hypot(along, across)

    def upper(sign):
        peak = np.arctan2(abs(across), sign * along)
        return max(amplitude * np.cos(np.maximum(peak - np.deg2rad(degrees), 0))) + error

    return -upper(-1), upper(1)


def half_rates(line, omega):
    remaining = line.get_arc_length() / 2
    for arc in line.get_segments():
        length = arc.get_arc_length()
        if remaining <= length:
            mid = arc.get_arc_point(remaining / length)
            points = np.array([p.to_xyz() for p in (line[0], mid, line[-1])])
            return 2 * RADIUS * np.diff(points @ omega) / line.get_arc_length()
        remaining -= length
    raise ValueError('Empty trace')


def match(reference, candidate, tolerance=50):
    """Clip oriented candidate between nearest endpoints; reject reversals or collapse."""
    hits = []
    for point in (reference[0], reference[-1]):
        d, _, foot, _, i = pg.GeometryOnSphere.distance(
            point, candidate, return_closest_positions=True, return_closest_indices=True)
        if d * RADIUS > tolerance:
            return None
        hits.append((i, foot, d))
    (i, a, da), (j, b, db) = hits
    if i > j or (i == j and pg.GeometryOnSphere.distance(candidate[i], a) >=
                 pg.GeometryOnSphere.distance(candidate[j], b)):
        return None
    if pg.GeometryOnSphere.distance(a, b) * RADIUS < .001:
        return None
    return max(da, db), pg.PolylineOnSphere([a, *list(candidate)[i+1:j+1], b])


def inherited(model, edges, run, plate):
    carry = orientation(model, 5, plate).get_inverse()
    candidates = []
    for edge in edges:
        if set(edge.plates) != set(run.pair):
            continue
        line = carry * edge.line
        if edge.plates != run.pair:
            line = pg.PolylineOnSphere(list(line)[::-1])
        hit = match(run.line, line, 100)
        if hit:
            candidates.append(hit)
    if candidates:
        distance, line = min(candidates, key=lambda h: h[0])
        return (line if distance * RADIUS <= 50 else None), line
    return None, None


def verdict(interval):
    lo, hi = interval
    return 'above' if lo >= 5 else 'below' if hi < 5 else 'ambiguous'


def main():
    runs, named = inventory()
    model, features = inputs()
    edges, _ = resolve(model, features, 5)
    counts = Counter()
    motions = {pair: stages(model, pair) for pair in {r.pair for r in runs + list(named.values())}
               if IDS['JZ'] not in pair}
    for name, run in [(None, r) for r in runs] + list(named.items()):
        if IDS['JZ'] in run.pair:  # No Juan Fernandez rotation at 10 Ma.
            counts['missing stage'] += 1
            continue
        line = run.line
        omega = motions[run.pair]
        values = rates(line, omega)
        smooth = rates(line, omega[1], smooth=True)
        halves = half_rates(line, omega[1])
        interval = bounds(line, omega)
        old, loose = zip(*(inherited(model, edges, run, p) for p in run.pair))
        if name:
            print(name, 'km', round(line.get_arc_length() * RADIUS), 'stages', values.round(2),
                  'smoothed', round(smooth, 2), 'halves', halves.round(2),
                  'bounds', np.round(interval, 2), '10 degrees', np.round(tilted(line, omega, 10), 2),
                  'inherited 50 then 100 km', [None if x is None else round(float(rates(x, omega[1])), 2)
                                              for x in old + loose])
            continue
        counts['runs'] += 1
        counts['nominal'] += int(values[1] >= 5)
        counts['smoothed'] += int(smooth >= 5)
        counts['either half'] += int(max(halves) >= 5)
        counts['both halves'] += int(min(halves) >= 5)
        for km, err in ((0, 0), (5, .5), (10, 1), (20, 2)):
            counts[km, verdict(bounds(line, omega, km, err))] += 1
        for degrees in (2, 5, 10):
            counts[f'{degrees}°', verdict(tilted(line, omega, degrees))] += 1
        counts['100 km', sum(x is not None for x in loose)] += 1
        n = sum(x is not None for x in old)
        counts['matches', n] += 1
        if n == 2:
            counts['both', tuple(sorted(run.pair))] += 1
            limits = [interval] + [bounds(x, omega) for x in old]
            counts['combined', verdict((min(a for a, b in limits), max(b for a, b in limits)))] += 1
        if values[1] >= 5:
            print('crossing', run.first, run.pair, round(values[1], 2), verdict(interval), n,
                  '5 degrees', np.round(tilted(line, omega, 5), 2))
    print(counts)


if __name__ == '__main__':
    main()
