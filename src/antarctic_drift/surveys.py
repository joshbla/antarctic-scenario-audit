"""Geometry of DeMets magnetic sections split by cruise prefix."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.spatial import KDTree
from scipy.spatial.transform import Rotation

from . import hellinger as h
from .marine_overlap import CANDE, records, xyz

R = 6371.0
PREFIX = {'Sm': ('MD', '02', 'RC'), 'Lw': ('R', 'GA')}
# Reference latitude, longitude, spreading azimuth (degrees east of north).
CENTRES = {'Sm': (-30, 60, 0), 'Lw': (-40, 40, 15)}


def surveys(pair):
    """Two disjoint sets of labels and their union, indexed by chron."""
    groups = [{}, {}, {}]
    for p in records(pair):
        if p[1] != 'MagRev' or int(p[0]) > 21:
            continue
        if p[7] in CANDE or p[2] not in ('AN', pair.upper()):
            raise ValueError(p)
        row = [1 if p[2] == 'AN' else 2, int(p[3]), *map(float, p[4:7])]
        for group in (groups[int(not p[7].startswith(PREFIX[pair]))], groups[2]):
            group.setdefault(p[9], []).append(row)
    return [{k: np.array(rows) for k, rows in group.items()} for group in groups]


def sections(rows):
    for code in np.unique(rows[:, 1]):
        s = rows[rows[:, 1] == code]
        if len(s) >= 3 and np.ptp(s[:, 0]) > 0:
            yield s


def basis(pair, offset=0):
    lat, lon, az = CENTRES[pair]
    centre, east = xyz([[lat, lon], [0, lon + 90]])
    angle = np.deg2rad(az + offset)
    tangent = np.cos(angle) * np.cross(centre, east) + np.sin(angle) * east
    return np.array([centre, tangent, np.cross(centre, tangent)])


def rotation(frame, distance):
    return Rotation.from_rotvec(frame[2] * (distance / R))


@dataclass(frozen=True)
class Estimate:
    km: float
    se: float
    rows: np.ndarray
    df: int  # available for scoring an external forecast


def local(rows, frame):
    """One displacement shared across sections; independent slope and intercept per section."""
    numerator = information = 0.
    used = []
    for s in sections(rows):
        a, b, c = frame @ xyz(s[:, 2:4]).T
        x, y = R * np.arcsin(c), R * np.arctan2(b, a)
        # Remove a line in x from both y and the northern-flank indicator.
        design = np.column_stack((np.ones(len(s)), x - x.mean())) / s[:, 4:5]
        data = np.column_stack((y, s[:, 0] == 2)) / s[:, 4:5]
        coeff, _, rank, _ = np.linalg.lstsq(design, data, rcond=None)
        if rank < 2:
            continue
        residual, contrast = (data - design @ coeff).T
        info = contrast @ contrast
        if info < 1e-8:
            continue
        information += info
        numerator += contrast @ residual
        used.append(s)
    if not used:
        return None
    active = np.vstack(used)
    return Estimate(numerator / information, information**-.5, active, len(active) - 2 * len(used))


def distance(a, b, points):
    chord = np.linalg.norm(a.apply(points) - b.apply(points), axis=1)
    return np.mean(2 * R * np.arcsin(np.minimum(1, chord / 2)))


def unrestricted(rows):
    active = list(sections(rows))
    if sum(len(s) - 2 for s in active) <= 3:
        return 'insufficient df'
    try:
        fit = h.fit_details(np.vstack(active))
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as err:
        return str(err)
    return fit.rotation


def compare(groups):
    from .demets_ages import TABLE8

    pool = groups[2]
    with ProcessPoolExecutor(max_workers=3) as executor:
        fits = iter(executor.map(unrestricted, (group[k] for k in pool for group in groups)))
        for k in pool:
            a, b, full = next(fits), next(fits), next(fits)
            rows = pool[k]
            points = xyz(rows[rows[:, 0] == 1, 2:4])
            reference = h.euler_to_rotation(*TABLE8[k]).inv()
            print(k, 'A–B km', distance(a, b, points) if isinstance(a, Rotation) and
                  isinstance(b, Rotation) else [r for r in (a, b) if isinstance(r, str)],
                  'pooled–Table 8 km', distance(full, reference, points)
                  if isinstance(full, Rotation) else full)


def geometry():
    reference = KDTree(xyz(np.vstack(list(h.load().values()))[:, 2:4]))
    for pair in PREFIX:
        left, right, pool = surveys(pair)
        points = xyz(np.vstack(list(pool.values()))[:, 2:4])
        print(pair, 'minimum C&P km', np.min(reference.query(points)[0]) * R, '(chord)')
        frame = basis(pair)
        near = 0
        for k in pool:
            chord = KDTree(xyz(left[k][:, 2:4])).query(xyz(right[k][:, 2:4]))[0]
            near += np.sum(chord < 2 * np.sin(.5 / R))
            estimates = [local(group[k], frame) for group in (left, right, pool)]
            print(k, *(f'{e.df}:{e.se:.2f}' if e else '-' for e in estimates))
        print(pair, 'A, B, B within 1 km of A', sum(map(len, left.values())),
              sum(map(len, right.values())), near)
        if pair == 'Sm':
            compare((left, right, pool))


if __name__ == '__main__':
    geometry()
