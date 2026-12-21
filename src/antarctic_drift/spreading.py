"""Paired local spreading forecasts and constant-rate controls (docs/models/surveys.md)."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.spatial import KDTree

from . import hellinger as h
from .demets_ages import GTS12, GTS20
from .surveys import PREFIX, R, basis, local, rotation, surveys, xyz


def estimates(pair, offset=0, screen=False):
    frame = basis(pair, offset)
    a, b, _ = surveys(pair)
    if screen:
        for k, rows in b.items():
            tree = KDTree(xyz(a[k][:, 2:4]))
            chord = tree.query(xyz(rows[:, 2:4]))[0]
            b[k] = rows[chord >= 2 * np.sin(.5 / R)]
    return [{k: e for k, rows in group.items()
             if (e := local(rows, frame)) and e.df >= 5 and e.se <= 2.5}
            for group in (a, b)]


@dataclass(frozen=True)
class Case:
    side: int
    issue: str
    older: tuple[str, ...]  # 1, 2 and 4 stages
    target: str

    @property
    def lead(self):
        return GTS20[self.issue] - GTS20[self.target]


def schedule(groups):
    for side, history in enumerate(groups):
        keys = sorted(history, key=GTS20.__getitem__, reverse=True)
        for i in range(4, len(keys)):
            for k in groups[1 - side]:
                case = Case(side, keys[i], tuple(keys[i - j] for j in (1, 2, 4)), k)
                if 3 <= case.lead <= 20:
                    yield case


def forecast(case, positions, ages):
    """One input group only. Works on scalar observations or vectors of simulations."""
    issue = positions[case.issue]
    age = ages[case.issue]
    lead = age - ages[case.target]
    return np.stack([issue] + [issue + (issue - positions[k]) * lead / (ages[k] - age)
                               for k in case.older])


def scores(groups, frame, ages):
    positions = [{k: e.km for k, e in group.items()} for group in groups]
    result = {}
    for case in schedule(groups):
        prediction = forecast(case, positions[case.side], ages)
        target = groups[1 - case.side][case.target]
        misfit = [h.loss(target.rows, rotation(frame, p)) / target.df for p in prediction]
        result[case] = np.array([abs(prediction - target.km), misfit])
    return result


def by_issue(results):
    directions = defaultdict(list)
    for case, value in results.items():
        directions[case.issue, case.side].append(value)
    dates = defaultdict(list)
    for (date, _), values in directions.items():
        dates[date].append(np.mean(values, axis=0))
    return np.stack([np.mean(v, axis=0) for v in dates.values()])


def agreement(positions):
    """Cross-product of departures from the end-to-end slope on shared dates."""
    keys = sorted(positions[0].keys() & positions[1].keys(), key=GTS20.__getitem__)
    age = np.array([GTS20[k] for k in keys])
    a, b = [np.stack([group[k] for k in keys], axis=-1) for group in positions]

    def change(x):
        slope = (x[..., -1:] - x[..., :1]) / (age[-1] - age[0])
        return np.diff(x, axis=-1) / np.diff(age) - slope

    sd = np.sqrt(np.mean((a - b)**2, axis=-1) / 2)
    return sd, np.mean(change(a) * change(b), axis=-1)


def controls(groups, n=4000):
    rng = np.random.default_rng(273)
    positions = [{k: e.km for k, e in group.items()} for group in groups]
    keys = sorted(positions[0].keys() | positions[1].keys(), key=GTS20.__getitem__)
    age = np.array([GTS20[k] for k in keys])
    sd, product = agreement(positions)
    print(f'SD {sd:.3f}, stage product {product:.3f}')
    for mode in ('independent', 'serial', 'shared'):
        noise = rng.normal(0, sd, (2, n, len(keys)))
        if mode == 'serial':
            corr = np.exp(-abs(age[:, None] - age) / 3)
            noise = noise @ np.linalg.cholesky(corr).T
        if mode == 'shared':
            noise += rng.normal(0, sd, (n, len(keys)))
        draws = [{k: noise[j, :, i] for i, k in enumerate(keys) if k in group}
                 for j, group in enumerate(groups)]
        errors = {}
        for case in schedule(groups):
            pred = forecast(case, draws[case.side], GTS20)
            errors[case] = abs(pred[[1, 3]] - draws[1 - case.side][case.target])
        one, four = by_issue(errors).mean(axis=0)
        _, products = agreement(draws)
        print(mode, 'gain, four, product (2.5/50/97.5%)',
              np.quantile([one - four, four, products], [.025, .5, .975], axis=1).T.round(2))


def report(label, data):
    values = by_issue(data)
    print(label, len(data), len(values), 'wins', (values[:, :, 3] < values[:, :, 1]).sum(axis=0),
          'km and Hellinger (fixed, one, two, four)', values.mean(axis=0).round(3).flatten())


def main():
    for pair in PREFIX:
        groups = estimates(pair)
        base = scores(groups, basis(pair), GTS20)
        print(pair, *(len(g) for g in groups), 'lead', min(c.lead for c in base), max(c.lead for c in base))
        report('all', base)
        for field in ('direction', 'lead>=10', 'issue>=10'):
            for flag in (0, 1):
                report(f'{field}:{flag}', {c: v for c, v in base.items() if
                       {'direction': c.side, 'lead>=10': c.lead >= 10,
                        'issue>=10': GTS20[c.issue] >= 10}[field] == flag})
        report('GTS12', scores(groups, basis(pair), GTS12))
        report('1 km', scores(estimates(pair, screen=True), basis(pair), GTS20))
        for angle in (-10, 10):
            report(angle, scores(estimates(pair, angle), basis(pair, angle), GTS20))
        # Post-score check: does switching the surveys matter even on identical dates?
        shared = groups[0].keys() & groups[1].keys()
        matched = [{k: e for k, e in g.items() if k in shared} for g in groups]
        same_dates = scores(matched, basis(pair), GTS20)
        for side in (0, 1):
            report(f'matched:{side}', {c: v for c, v in same_dates.items() if c.side == side})
        print('max split difference (km, chron)',
              max((abs(groups[0][k].km - groups[1][k].km), k) for k in shared))
        controls(groups)


if __name__ == '__main__':
    main()
