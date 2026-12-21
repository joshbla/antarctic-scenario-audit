"""Shifts at Cande & Stock picks implied by direction-admissible stages."""

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

from . import hellinger as h
from .balleny import GMT
from .cohorts import RADIUS
from .direction import T, adjusted, stages, velocity

AGES = {'C3An.1n': 6.0, 'C5n.2n': 10.9, 'C6n': 20.1, 'C8n.2n': 26.6,
        'C10n.2n': 28.7, 'C12n': 30.9, 'C13n': 33.5, 'C17n.3n': 38.1}
NEIGHBOUR_KM = 100


def picks():
    lines = h.verify_archive(h.RAW / 'cande04.gmt', GMT['cande04.gmt']).read_text().splitlines()
    result = {}
    for i, line in enumerate(lines):
        if line.startswith('# @D'):
            lon, lat = map(float, lines[i+1].split())
            result.setdefault(line[4:].split('|')[0], []).append((lat, lon))
    return {c: h._latlon_to_xyz(*np.array(p).T) for c, p in result.items()}


def km(a, b):
    return RADIUS * 2 * np.arcsin(np.clip(np.linalg.norm(a - b, axis=-1) / 2, 0, 1))


def nearest(a, b):
    return RADIUS * 2 * np.arcsin(np.clip(cdist(a, b).min(axis=1) / 2, 0, 1))


def sides(xyz, rotation):
    """Australian picks land on others when carried to Antarctica; Antarctic ones when carried back."""
    forward = nearest(xyz @ rotation.T, xyz)
    backward = nearest(xyz @ rotation, xyz)
    return forward < backward, np.minimum(forward, backward)


def normals(moved, fixed, cutoff=NEIGHBOUR_KM):
    """Great circle through the two nearest conjugate picks; NaN when either is too far."""
    d = cdist(moved, fixed)
    order = np.argsort(d, axis=1)[:, :2]
    n = np.cross(fixed[order[:, 0]], fixed[order[:, 1]])
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    far = RADIUS * np.take_along_axis(d, order, 1).max(axis=1) > cutoff
    n[far] = np.nan
    return n


def residuals(moved, n):
    return RADIUS * np.arcsin(np.einsum('ij,ij->i', moved, n))


def constraint(stage):
    return Rotation.from_matrix(stage).as_quat(canonical=True)[:3] @ T


def positive(stage):
    return velocity(Rotation.from_matrix(stage).as_rotvec()) @ T > 0


def perturbed(stage, delta, end):
    """end 'old' replaces R_old by D R_old (stage S D^T); 'recent' replaces R_recent by D R_recent."""
    d = Rotation.from_rotvec(delta, degrees=True).as_matrix()
    return stage @ d.T if end == 'old' else d @ stage


def solve(stage, points, n, moved, end, objective):
    x0 = (adjusted(np.eye(3), stage).inv() * Rotation.from_matrix(stage) if end == 'old'
          else adjusted(np.eye(3), stage) * Rotation.from_matrix(stage).inv()).as_rotvec(degrees=True)
    shift = lambda x: km(Rotation.from_rotvec(x[:3], degrees=True).apply(points), points)
    ok = ~np.isnan(n[:, 0])
    if objective == 'nearest':
        x = x0
    else:
        if objective == 'max':
            # Smooth surrogate for the largest shift; the reported maximum is exact
            fun = lambda x: np.mean((shift(x)/10)**16)**(1/16)
        else:
            fun = lambda x: np.mean(residuals(Rotation.from_rotvec(x, degrees=True).apply(moved), n)[ok]**2)
        cons = [{'type': 'eq', 'fun': lambda x: 1e2*constraint(perturbed(stage, x, end))}]
        result = minimize(fun, x0, method='SLSQP', constraints=cons,
                          options={'maxiter': 500, 'ftol': 1e-12})
        x = result.x
        if not result.success or abs(constraint(perturbed(stage, x, end))) > 1e-8:
            raise RuntimeError(f'{objective}: {result.message}')
    if not positive(perturbed(stage, x, end)):
        raise ValueError('Perturbed stage reverses the target direction')
    after = residuals(Rotation.from_rotvec(x, degrees=True).apply(moved), n)[ok]
    s = shift(x)
    return np.linalg.norm(x), s.max(), np.sqrt(np.mean(s**2)), np.sqrt(np.mean(after**2))


def main():
    data = picks()
    finite = {}
    for start, end, old, recent in stages():
        finite[start], finite[end] = old, recent
    print('Chron | AU AN | median nearest-pick km | conjugate chron | published cross-isochron RMS km (n)')
    split = {}
    for chron, age in AGES.items():
        xyz = data[chron]
        rotation = finite[age] if age in finite else None
        if rotation is None:
            continue
        au, gap = sides(xyz, rotation)
        moved = xyz[au] @ rotation.T
        match = min(AGES, key=lambda c: np.median(nearest(moved, data[c])))
        n = normals(moved, xyz[~au])
        r = residuals(moved, n)
        split[age] = moved, xyz[~au], n
        print(chron, au.sum(), (~au).sum(), f'{np.median(gap):.1f}', match,
              f'{np.sqrt(np.nanmean(r**2)):.2f} ({np.isfinite(r).sum()})')
    print('start end perturbed | objective | rotation ° | max km | RMS km | cross-isochron RMS km')
    for start, end, old, recent in stages():
        stage = recent @ old.T
        for chron_end, age in (('old', start), ('recent', end)):
            if age not in split:
                continue
            moved, fixed, n = split[age]
            points = np.vstack([moved, fixed])
            for objective in ('nearest', 'max', 'residual'):
                deg, top, rms, cross = solve(stage, points, n, moved, chron_end, objective)
                print(start, end, chron_end, objective, f'{deg:.3f} {top:.1f} {rms:.1f} {cross:.2f}')


if __name__ == '__main__':
    main()
