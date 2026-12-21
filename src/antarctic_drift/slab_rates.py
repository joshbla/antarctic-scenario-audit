"""Can any positive weights reproduce the GPS opening rates? Post hoc diagnostic."""

from itertools import product

import numpy as np
from numpy.linalg import norm
from scipy.optimize import linprog, nnls
from scipy.spatial.transform import Rotation

from .adare import gps_spins
from .cohorts import RADIUS
from .latitude_pilot import RAW, angle
from .opening import AU, geodesy, knots, stage
from .slabs import ORIGIN, pull, relative, snapshot
from .stations import ANTARCTIC, AUSTRALIAN, observed, sites
from .trenches import inputs


def projections(data):
    labels = list(product(ANTARCTIC, AUSTRALIAN))
    matrix, rates = [], []
    for ant, aus in labels:
        a, b = data[ant], data[aus]
        normal = np.cross(a.point, b.point)
        matrix.append(np.radians(1.) * RADIUS * normal / norm(normal))
        rates.append(observed(a, b))
    return labels, np.array(matrix), np.array(rates)


def minimax(columns, y):
    """Minimise max absolute residual with nonnegative weights and slack."""
    constraints = np.column_stack([np.vstack([columns, -columns]), -np.ones(2*len(y))])
    fit = linprog(np.r_[np.zeros(columns.shape[1]), 1], constraints, np.r_[y, -y])
    if not fit.success:
        raise ValueError(fit.message)
    return fit.x[:-1], fit.fun


def grouped(edges, age, pulls):
    """Vary assignment alone on a fixed map. Normalisation cannot affect the cone."""
    if age == 21:
        # Only retain upper IDs shared with Australian trenches east of the split.
        for keep in ({645, 608, 653}, {645, 608, 653, 673}):
            retained = [e for e in edges if set(e.plates) & keep]
            yield sorted(keep), pull(801, pulls[801].area, retained)
    elif age == 20:
        total = pull(801, pulls[801].area, edges)
        for i in (501, 511):
            extra = pull(i, pulls[801].area, edges)
            total.torque += extra.torque
            total.length += extra.length
        yield 'combined', total


def local_bound(vectors, target):
    """Least possible velocity mismatch at the Antarctic marker in Australian axes."""
    # Input angular velocities are moving Australia relative to Antarctica.
    def velocity(omega):
        return RADIUS * np.cross(AU.reference, np.radians(omega))

    return nnls(velocity(vectors.T).T, velocity(target))


def direction_check(vectors, targets, r):
    target = geodesy(AU)
    weights, error = local_bound(vectors, target)
    gps = [local_bound(vectors, t)[1] for t in targets]
    print('Marker mm/yr: weights, minimum, GPS, GPS deletion range', weights.round(4),
          np.round([error, gps[0], min(gps[1:]), max(gps[1:])], 3))
    def endpoint(w):
        return Rotation.from_rotvec(-10*w, degrees=True).apply(AU.reference)

    print('10 Myr apart (km)', round(RADIUS*angle(endpoint(target), endpoint(vectors @ weights)), 2))
    for a, b in ((20.1, 0), (20.1, 10.9), (10.9, 0), (6, 2.6), (2.6, 0)):
        later = stage(r[a], r[b], a-b)
        print(a, b, 'angular distance to cone (°/Myr)', round(nnls(vectors, later)[1], 5))


def main():
    model, features = inputs()
    data = sites()
    labels, x, y = projections(data)
    targets = np.degrees(gps_spins(data, AUSTRALIAN)/RADIUS)
    print('Max absolute error, geodesy', abs(x @ geodesy(AU)-y).max())
    r = knots(RAW / 'muller.rot', AU)
    starts = sorted(t for t in r if ORIGIN < t <= 43.8)
    print('Starts', starts)
    stages = np.array([stage(r[t], r[ORIGIN], t-ORIGIN) for t in starts]).T
    rates = x @ stages
    for age in (21, 20, 22, 25):
        pulls, edges = snapshot(model, features, age)
        for label, p in [('original', pulls[801]), *grouped(edges, age, pulls)]:
            s = relative(model, pulls | {801: p}, AU, age, ORIGIN)
            columns = np.column_stack([rates, x @ s])
            print(age, label, round(p.length), 'km; °/Myr', s.round(4))
            weights, error = minimax(columns, y)
            print('all stages', weights.round(4), round(error, 4))
            vectors = np.column_stack([stages, s])
            print('PMM minimum °/Myr and marker mm/yr', round(nnls(vectors, geodesy(AU))[1], 5),
                  round(local_bound(vectors, geodesy(AU))[1], 3))
            if age == 21 and label == 'original':
                direction_check(vectors, targets, r)
                consecutive = np.column_stack([stage(r[a], r[b], a-b)
                                               for a, b in zip(starts, [ORIGIN, *starts])])
                print('Consecutive stages alone: GPS maximum, marker minimum (mm/yr)',
                      round(minimax(x @ consecutive, y)[1], 4),
                      round(local_bound(consecutive, geodesy(AU))[1], 4))
                for j, name in enumerate(labels):
                    print(name, round(y[j], 4), columns[j].round(4))
                for site in ANTARCTIC + AUSTRALIAN:
                    mask = [site not in pair for pair in labels]
                    print('omit', site, round(minimax(columns[mask], y[mask])[1], 4))


if __name__ == '__main__':
    main()
