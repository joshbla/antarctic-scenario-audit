"""Conjugate stripe overlaps in opening coordinates. See docs/models/gaps.md."""

import csv
from dataclasses import dataclass

import numpy as np
import pygplates as pg

from . import compression, rewind
from .adare import RADIUS
from .demets_ages import GTS20
from .footprint import bird_outlines
from .hellinger import verify_archive
from .pick_shifts import picks


EDGES = {'C2An.1n': '2An.1y', 'C3An.1n': '3An.1', 'C5n.2n': '5n.2', 'C6n': '6no'}
AGES = {c: tuple(dict.fromkeys((*rewind.AGES[c], GTS20[key]))) for c, key in EDGES.items()}


def boundary():
    with verify_archive(compression.STEPS, compression.SHA).open() as f:
        rows = [r for r in csv.reader(f) if r[1] == 'AU-AN']
    return compression.trace(rows).line.to_xyz_array()


def observations():
    ant, aus = bird_outlines()
    for chron, xyz in picks().items():
        if chron in AGES:
            points = [pg.PointOnSphere(tuple(p)) for p in xyz]
            au = np.array([aus.is_point_in_polygon(p) for p in points])
            if not np.array_equal(~au, [ant.is_point_in_polygon(p) for p in points]):
                raise ValueError('Flank assignment ambiguous')
            yield chron, xyz, au


def basis(spin):
    pole = spin / np.linalg.norm(spin)
    zero = np.cross([0, 0, 1], pole)
    zero /= np.linalg.norm(zero)
    return np.array([zero, np.cross(pole, zero), pole])


def coordinates(xyz, spin):
    a, b, c = basis(spin) @ xyz.T
    y = np.arctan2(b, a)
    if np.ptp(y) >= np.pi:
        raise ValueError('Check longitude wrap')
    return RADIUS * np.arcsin(c), RADIUS * y


def bracket(grid, x, y, cutoff):
    order = np.argsort(x)
    x, y = x[order], y[order]
    if len(x) < 2 or np.any(np.diff(x) == 0):
        raise ValueError('Need distinct crossing coordinates')
    j = np.clip(np.searchsorted(x, grid), 1, len(x)-1)
    valid = (x[0] <= grid) & (grid <= x[-1]) & (x[j]-x[j-1] <= cutoff)
    return np.where(valid, np.interp(grid, x, y), np.nan)


@dataclass
class Score:
    coverage: int
    bands: dict[int, float]

    @property
    def median(self):
        return np.median(list(self.bands.values())) if self.bands else np.nan

    def overshoot(self):
        n = len(self.bands)
        return n >= 3 and self.median < -20 and 3*sum(v < 0 for v in self.bands.values()) >= 2*n


def overlap(x, y, au, cutoff):
    """y already rewound. Count km by 1 km cell centres, including nonvoting bands."""
    grid = np.arange(np.floor(x.min()), np.ceil(x.max())) + .5
    diff = (bracket(grid, x[au], y[au], cutoff) - bracket(grid, x[~au], y[~au], cutoff))
    ok = np.isfinite(diff)
    residual = diff[ok] * np.cos(grid[ok]/RADIUS)
    bands = (grid[ok] // 600).astype(int)
    ids, sizes = np.unique(bands, return_counts=True)
    return Score(len(residual), {int(i): np.median(residual[bands == i]) for i in ids[sizes >= 25]})


def variation(x, y, error, backtrack=0):
    """Lower bound on total y variation through boxes with half-width error on both axes."""
    order = np.argsort(x)
    x, y = x[order], y[order]
    # A subsequence whose x boxes are disjoint has a forced order even after errors.
    # Maximize the sum of pairwise lower bounds along any such subsequence.
    best = np.zeros(len(x))
    for j, stop in enumerate(np.searchsorted(x, x-2*error-backtrack)):
        if stop:
            best[j] = np.max(best[:stop] + np.maximum(0, abs(y[j]-y[:stop])-2*error))
    return best.max()


def measured(xyz, au, rates, ages):
    for spin in rates:
        x, y = coordinates(xyz, spin)
        for age in ages:
            rewind_y = y - au * (RADIUS * np.linalg.norm(spin) * age)
            yield [overlap(x, rewind_y, au, k) for k in (100, 50)], [
                variation(x, rewind_y, e, b) for e, b in ((0, 0), (5, 0), (10, 0), (5, 10))]


def crossings(x, ridge_x, ridge_y):
    """First crossing of each x along a polyline, including near-vertical offsets."""
    left, right = ridge_x[:-1], ridge_x[1:]
    hit = ((np.minimum(left, right) <= x[:, None]) & (np.maximum(left, right) >= x[:, None])
           & (left != right))
    if not hit.any(axis=1).all():
        raise ValueError('Outside modern trace')
    j = hit.argmax(axis=1)
    return ridge_y[j] + (x-left[j])/(right[j]-left[j]) * (ridge_y[j+1]-ridge_y[j])


def synthetic(xyz, au, axis, rates, ages, *, stress):
    """Simulate steady opening, score with primary PMM and file age throughout."""
    rng = np.random.default_rng(7081)
    for w in rates if stress else rates[:1]:
        x, _ = coordinates(xyz, w)
        rx, ry = coordinates(axis, w)
        for t in ages if stress else ages[:1]:
            for shift in range(-300, 301, 10 if stress else 1):
                source = x + shift
                if stress:
                    source = source + rng.uniform(-5, 5, len(x))
                y = crossings(source, rx, ry)
                if stress:
                    y += 10*np.sin(source*2*np.pi/150 + rng.uniform(0, 2*np.pi))
                    y += rng.uniform(-5, 5, len(x))
                    y += (au-.5) * rng.uniform(0, 5) / np.cos(x/RADIUS)
                angle = y/RADIUS + (au-.5)*np.linalg.norm(w)*t
                radius = np.cos(x/RADIUS)
                points = np.column_stack((radius*np.cos(angle), radius*np.sin(angle),
                                          np.sin(x/RADIUS))) @ basis(w)
                sx, sy = coordinates(points, rates[0])
                sy -= au * (RADIUS*np.linalg.norm(rates[0])*ages[0])
                yield overlap(sx, sy, au, 100)


def mapped_variation(xyz, axis, spin):
    x, _ = coordinates(xyz, spin)
    rx, ry = coordinates(axis, spin)
    # Clip every step to the unshifted surveyed x range, retaining folds in the trace.
    clipped = np.clip(rx, x.min(), x.max())
    dx = np.diff(rx)
    if np.any(dx == 0):
        raise ValueError('Check vertical boundary step')
    return np.abs(np.diff(ry)*np.diff(clipped)/dx).sum()


def main():
    axis = boundary()
    rates = rewind.spins()
    for chron, xyz, au in observations():
        print(chron, 'AU AN', au.sum(), (~au).sum())
        cases, tv = zip(*measured(xyz, au, rates, AGES[chron]))
        for cutoff, scores in zip((100, 50), zip(*cases)):
            med = [s.median for s in scores]
            print(cutoff, 'covered km', scores[0].coverage, 'bands',
                  {i: float(v.round(1)) for i, v in scores[0].bands.items()},
                  'median primary, nonempty range', np.round([med[0], np.nanmin(med), np.nanmax(med)], 1),
                  'min bands', min(len(s.bands) for s in scores),
                  'empty', sum(not s.bands for s in scores),
                  'highest band', round(max(v for s in scores for v in s.bands.values()), 1),
                  'all pass', all(s.overshoot() for s in scores))
        scale = [mapped_variation(xyz, axis, w) for w in rates]
        print('variation primary, minimum by error', np.round([tv[0], np.min(tv, axis=0)]),
              'mapped primary, max', np.round([scale[0], max(scale)]))
        if chron in ('C5n.2n', 'C6n'):
            for stress in (False, True):
                trials = list(synthetic(xyz, au, axis, rates, AGES[chron], stress=stress))
                print('stress', stress, len(trials), 'median range',
                      np.round([min(s.median for s in trials), max(s.median for s in trials)], 1),
                      'min bands', min(len(s.bands) for s in trials),
                      'flagged', sum(s.overshoot() for s in trials),
                      'as negative and flagged', sum(s.overshoot() and s.median <= cases[0][0].median
                                                     for s in trials))


if __name__ == '__main__':
    main()
