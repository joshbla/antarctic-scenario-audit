"""Southwest Indian Ridge hindcasts. See docs/models/ridge.md."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.spatial.transform import Rotation

from . import hellinger

# Archive ID: GTS12, GTS04, CK95 ages in Ma, inferred fracture-zone sections.
# C32y matches Table 2's C32Ay; the literal C32y age is a sensitivity test.
CHRON = {
    'C34y': (83.640, 84.000, 83.000, (1, 2, 3, 4, 5, 6)),
    'C33o': (79.900, 79.543, 79.075, (1, 2, 3, 4, 5)),
    'C33y': (74.309, 73.557, 73.619, (1, 2, 3, 4, 5)),
    'C32y': (71.449, 70.961, 71.071, (1, 2, 3, 4, 5, 6)),
    'C31y': (68.369, 67.809, 67.735, (1, 2, 3, 4, 5, 6)),
    'C28y': (63.494, 63.104, 62.499, (1, 3, 5)),
    'C26y': (58.959, 58.379, 57.554, (1, 3, 5)),
    'C24o': (53.983, 53.808, 53.347, (1, 2, 4, 9)),
    'C23o': (51.833, 51.901, 51.743, (1, 3, 5, 9)),
    'C22o': (49.344, 49.427, 49.714, (1, 2, 3, 9)),
    'C21o': (47.349, 47.235, 47.906, (1, 2, 3, 4, 5, 7, 8)),
    'C20o': (43.432, 42.774, 43.789, (1, 2, 4, 8)),
}
GTS12, GTS04, CK95 = ({k: v[i] for k, v in CHRON.items()} for i in range(3))
CHANGES = ('C33y', 'C32y', 'C31y', 'C24o')
REPEATED = {'C24o': (1, 2, 4), 'C23o': (1, 3, 5)}
METHODS = ('fixed', 'velocity', 'shrink', 'decay', 'raw_decay')
RADIUS = 6371.0


@dataclass
class Estimate:
    rows: np.ndarray
    rotation: Rotation  # Africa into Antarctic coordinates
    cov: np.ndarray  # left perturbation, rad²


def estimates(data, full=False, reuse=None):
    result = {}
    for name in CHRON:
        if not full and name == 'C26y':
            continue
        rows = data[name]
        if not full and name in REPEATED:
            rows = rows[~np.isin(rows[:, 1], REPEATED[name])]
        if reuse is not None and name in reuse and np.array_equal(reuse[name].rows, rows):
            result[name] = reuse[name]
            continue
        rotation, cov = hellinger.fit(rows)
        inv = rotation.inv()
        m = inv.as_matrix()
        result[name] = Estimate(rows, inv, m @ cov @ m.T)
    return result


def forecast(old: Estimate, issue: Estimate, interval: float, lead: float):
    if interval <= 0 or lead <= 0:
        raise ValueError('Expected positive interval and lead')
    z = (issue.rotation * old.rotation.inv()).as_rotvec()
    prior = np.eye(3) * np.deg2rad(0.2 * interval) ** 2
    u = np.linalg.solve(prior + old.cov + issue.cov, z)
    exp = Rotation.from_rotvec
    corrected = exp(-issue.cov @ u) * issue.rotation
    damped = -20 * np.expm1(-lead / 20)
    return {
        'fixed': issue.rotation,
        'velocity': exp(z * (lead / interval)) * issue.rotation,
        'shrink': exp((prior @ u) * (lead / interval)) * corrected,
        'decay': exp((prior @ u) * (damped / interval)) * corrected,
        'raw_decay': exp(z * (damped / interval)) * issue.rotation,
    }


def cartesian(rows):
    lat, lon = np.deg2rad(rows[:, 2:4]).T
    return np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))


def target_rows(rows, name, inputs, check):
    if check != 'with FZ':
        rows = rows[~np.isin(rows[:, 1], CHRON[name][3])]
    if check in ('east', 'west'):
        keep = [s for s in np.unique(rows[:, 1])
                if (rows[rows[:, 1] == s, 3].mean() >= 45) == (check == 'east')]
        rows = rows[np.isin(rows[:, 1], keep)]
    # Reject whole sections: retaining the other flank can distort the score.
    delta = cartesian(rows)[:, None] - cartesian(inputs)[None, :]
    chord = np.linalg.norm(delta, axis=2) * RADIUS
    same = rows[:, None, 0] == inputs[None, :, 0]
    threshold = 10 if check == '10 km' else 1e-8
    overlap = (same & (chord <= threshold)).any(axis=1)
    return rows[~np.isin(rows[:, 1], rows[overlap, 1])]


def distance(points, a, b):
    chord = np.linalg.norm(a.apply(points) - b.apply(points), axis=1)
    return RADIUS * 2 * np.arcsin(chord / 2).mean()


@dataclass
class Trial:
    old: str
    issue: str
    target: str
    scores: np.ndarray

    @property
    def lead(self):
        return GTS12[self.issue] - GTS12[self.target]

    @property
    def crossing(self):
        return any(GTS12[self.issue] >= GTS12[k] > GTS12[self.target] for k in CHANGES)


def hindcast(data, fits, ages=GTS12, check='primary'):
    series = [k for k in CHRON if k in fits]
    trials = []
    for o, i in zip(series, series[1:]):
        inputs = np.vstack((fits[o].rows, fits[i].rows))
        for t in CHRON:
            if not 3 <= GTS12[i] - GTS12[t] <= 20:
                continue
            predictions = forecast(fits[o], fits[i], ages[o] - ages[i], ages[i] - ages[t])
            rows = target_rows(data[t], t, inputs, check)
            if not len(rows):
                continue
            if check == 'distance':
                if t not in fits:
                    continue
                points = cartesian(rows[rows[:, 0] == 2])
                values = [distance(points, predictions[k], fits[t].rotation) for k in METHODS]
            else:
                dof = len(rows) - 2 * len(np.unique(rows[:, 1]))
                values = [hellinger.loss(rows, predictions[k].inv()) / dof for k in METHODS]
            trials.append(Trial(o, i, t, np.array(values)))
    return trials


def by_issue(trials):
    groups = defaultdict(list)
    for trial in trials:
        groups[trial.issue].append(trial.scores)
    return {k: np.mean(v, axis=0) for k, v in groups.items()}


def summarize(label, trials):
    groups = by_issue(trials)
    scores = np.array(list(groups.values()))
    wins = (scores[:, 2:4] < scores[:, 1:3]).sum(axis=0)
    print(f'{label:14} {len(trials):2} {len(groups):2}',
          *(f'{x:9.3f}' for x in scores.mean(axis=0)), 'wins', *wins)
    return scores.mean(axis=0)


def main():
    data = hellinger.load()
    fits = estimates(data)
    primary = hindcast(data, fits)
    print('check          n  i ', *(f'{k:>9}' for k in METHODS), 'wins shrink/velocity decay/shrink')
    summarize('primary', primary)
    for issue in by_issue(primary):
        summarize(issue, [r for r in primary if r.issue == issue])
    for short in (True, False):
        summarize('short' if short else 'long', [r for r in primary if (r.lead < 10) == short])
    for changed in (True, False):
        summarize('change' if changed else 'other', [r for r in primary if r.crossing == changed])
    for label, ages in [('GTS04', GTS04), ('CK95', CK95), ('32y', GTS12 | {'C32y': 71.939})]:
        summarize(label, hindcast(data, fits, ages))
    for check in ('west', 'east', '10 km', 'with FZ', 'distance'):
        summarize(check, hindcast(data, fits, check=check))
    summarize('full inputs', hindcast(data, estimates(data, full=True, reuse=fits)))
    deleted = np.array([summarize('drop ' + k, [r for r in primary if k not in (r.old, r.issue, r.target)])
                        for k in CHRON])
    diff = deleted[:, 2:4] - deleted[:, 1:3]
    print('Deletion ranges (shrink−velocity, decay−shrink):', diff.min(axis=0), diff.max(axis=0))


if __name__ == '__main__':
    main()
