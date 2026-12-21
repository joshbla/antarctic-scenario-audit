"""Rolling relative position forecasts. See docs/models/benchmark.md."""

from itertools import permutations

import numpy as np
from scipy.optimize import lsq_linear
from scipy.spatial.transform import Rotation

from . import cohorts, slabs, trenches, turns
from .latitude_pilot import rotation_matrix, unit_vector
from .turn_scale import whole_myr

PAIRS = tuple(permutations(turns.PLATES, 2))
AGES = range(10, 181, 10)
LEADS = (10, 20, 50)


def history(model, features, offset):
    rotations = {t: {p: Rotation.from_matrix(rotation_matrix(cohorts.orientation(model, t, p)))
                     for p in turns.PLATES}
                 for t in set(range(0, 201, 10)) | set(range(10+offset, 191+offset, 10))}
    # Store torques in each plate's own coordinates for differencing.
    forcing = {}
    missing = {}
    gaps = []
    for t in range(10, 191, 10):
        polygons = []
        edges, gap = trenches.resolve(model, features, t+offset, polygons=polygons)
        gaps.append(gap)
        forcing[t] = {}
        for p in turns.PLATES:
            area = cohorts.RADIUS**2 * sum(g.get_resolved_geometry().get_area() for g in polygons
                                          if g.get_feature().get_reconstruction_plate_id() == p)
            if area > 0:
                force = slabs.pull(p, area, edges).velocity()
                forcing[t][p] = rotations[t+offset][p].inv().apply(force)
            else:
                missing.setdefault(p, []).append(t+offset)
    print('Map offset', offset, 'missing areas (Ma)', missing,
          'omitted boundary km min/median/max', np.percentile(gaps, [0, 50, 100]).round())
    return rotations, forcing


def relative(history, t, pair):
    i, j = pair
    return history[t][j].inv()*history[t][i]


def velocity(history, pair, start, end):
    stage = relative(history, end, pair)*relative(history, start, pair).inv()
    return stage.as_rotvec(degrees=True)/(start-end)


def features_at(history, forcing, t, pair):
    i, j = pair
    if any(p not in forcing[k] for k in (t, t+10) for p in pair):
        return None
    di, dj = [forcing[t][p]-forcing[t+10][p] for p in pair]
    change = relative(history, t, pair).apply(di)-dj
    return np.column_stack((velocity(history, pair, t+10, t), change))


def fit(history, inputs, t, lead):
    # Ages decrease as time advances. Even the youngest label must be at least t Ma.
    train = [(x, velocity(history, pair, age, age-lead))
             for (age, pair), x in inputs.items()
             if age-lead >= t and 802 not in pair and x is not None]
    if not train:
        raise ValueError('No eligible past stages')
    x, y = (np.concatenate(parts) for parts in zip(*train))
    fits = [lsq_linear(x[:, :k], y, bounds=(0, 1), method='bvls') for k in (1, 2)]
    if not all(f.success for f in fits):
        raise ValueError('Failed bounded regression')
    return np.r_[fits[0].x, fits[1].x]


def forecast(history, forcing, lead):
    inputs = {(t, pair): features_at(history, forcing, t, pair) for t in AGES for pair in PAIRS}
    rates, weights = {}, []
    for t in range(lead, 101, 10):
        alpha, a, b = fit(history, inputs, t, lead)
        weights.append([alpha, a, b])
        for pair in PAIRS:
            x = inputs[t, pair]
            if x is None:
                continue
            w = x[:, 0]
            rates[t, pair] = np.array([np.zeros(3), w, velocity(history, pair, t+20, t),
                                       alpha*w, x @ [a, b]])
    return rates, np.array(weights)


def score(rates, history, lead, marker=0):
    errors = {}
    for (t, pair), w in rates.items():
        point = unit_vector(*cohorts.MARKERS[pair[0]][marker])
        start = relative(history, t, pair).apply(point)
        actual = relative(history, t-lead, pair).apply(point)
        predicted = Rotation.from_rotvec(lead*w, degrees=True).apply(start)
        errors[t, pair] = cohorts.RADIUS*np.arctan2(np.linalg.norm(np.cross(predicted, actual), axis=1),
                                                    predicted @ actual)
    return errors


def report(label, errors):
    for subset in ('all', '802–801'):
        keys = [k for k in errors if subset == 'all' or k[1] == (802, 801)]
        dates = np.array([k[0] for k in keys])
        e = np.array([errors[k] for k in keys])
        print(label, subset, len(e), 'mean', e.mean(axis=0).round(1),
              'continuation p50/p90', np.percentile(e[:, 1], [50, 90]).round(1))
        if label == 'primary':
            drops = np.array([e[dates != t].mean(axis=0) for t in np.unique(dates)])
            print('Worst gain over better continuation on deleting one date',
                  (drops[:, 1:3].min(axis=1, keepdims=True)-drops[:, 3:]).min(axis=0).round(1))
            if min(dates) == 50:
                for t in np.unique(dates):
                    print(t, 'Ma', e[dates == t].mean(axis=0).round(1))


def main():
    model, features = trenches.inputs()
    rotations, forcing = history(model, features, 0)
    _, older = history(model, features, 1)
    circuit = whole_myr()
    alternate = {t: {p: r[t] for p, r in circuit.items()} for t in range(0, 101, 10)}
    print('km: hold, continue 10, continue 20, statistical, physical')
    for lead in LEADS:
        rates, weights = forecast(rotations, forcing, lead)
        shifted, _ = forecast(rotations, older, lead)
        print(lead, 'Myr, weights min/max', weights.min(axis=0).round(4), weights.max(axis=0).round(4))
        report('primary', score(rates, rotations, lead))
        report('second', score(rates, rotations, lead, 1))
        report('Vaes', score(rates, alternate, lead))
        report('older', score(shifted, rotations, lead))


if __name__ == '__main__':
    main()
