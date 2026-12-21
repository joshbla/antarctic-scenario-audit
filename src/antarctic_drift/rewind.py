"""Rewind exposed geodetic motion to four marine reversals. See docs/models/rewind.md."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial.transform import Rotation

from . import pick_shifts as ps
from .adare import RADIUS, gps_spins
from .demets_ages import GTS12
from .opening import AU, geodesy, knots, verify_inputs
from .stations import AUSTRALIAN, sites

# GeeK2007 column, GTS2012 same edge, nominal reconstruction knot (Ma).
AGES = {
    'C2An.1n': (2.581, GTS12['2An.1y'], 2.6),
    'C3An.1n': (5.894, GTS12['3An.1'], 6.),
    'C5n.2n': (10.949, GTS12['5n.2'], 10.9),
    'C6n': (20.131, GTS12['6no'], 20.1),
}


def spins():
    """Australia relative to Antarctica, rad/Myr. First PMM, then MIDAS and deletions."""
    return np.vstack([np.radians(geodesy(AU)), gps_spins(sites(), AUSTRALIAN)/RADIUS])


@dataclass
class Sample:
    moving: np.ndarray
    fixed: np.ndarray
    normals: np.ndarray
    bins: np.ndarray

    def scores(self, rotation):
        residual = ps.residuals(self.moving @ rotation.T, self.normals)
        return np.array([np.median(residual[self.bins == i]) for i in np.unique(self.bins)])

    def nearest(self, rotation):
        return np.median(ps.nearest(self.moving @ rotation.T, self.fixed))


def sample(xyz, fit, reverse, cutoff):
    au, _ = ps.sides(xyz, fit)
    moving, fixed = xyz[au], xyz[~au]
    if reverse:
        moving, fixed = fixed, moving
    moved = moving @ (fit if reverse else fit.T)
    n = ps.normals(moved, fixed, cutoff)
    direction = np.cross((-1 if reverse else 1)*geodesy(AU), moved)
    n[np.sum(n*direction, axis=1) < 0] *= -1
    ok = np.isfinite(n).all(axis=1)
    x = moving if reverse else moved  # always bin in Antarctic axes
    lon = np.degrees(np.arctan2(x[:, 1], x[:, 0]))
    return Sample(moving[ok], fixed, n[ok], np.floor(lon[ok]/10).astype(int))


def flag(scores, reference):
    """Return common sign of robust discrepancy or zero. Rows are spin-age cases."""
    if scores.shape[1] < 3 or abs(np.median(reference)) > 10:
        return 0
    for sign in (-1, 1):
        if (np.all(np.median(sign*scores, axis=1) > 20)
                and np.all(3*(sign*scores > 0).sum(axis=1) >= 2*scores.shape[1])):
            return sign
    return 0


def unsigned(xyz, rotations):
    """All picks, best of both directions per point, no geological match required."""
    gaps = np.array([ps.sides(xyz, m)[1] for m in rotations])
    return np.median(gaps, axis=1), gaps.min(axis=1), (gaps < 20).sum(axis=1)


def main():
    data = ps.picks()
    r = knots(verify_inputs()['matthews'], AU)
    rates = spins()
    for chron, ages in AGES.items():
        fit = r[ages[-1]]
        rotations = Rotation.from_rotvec(np.vstack([-t*rates for t in ages])).as_matrix()
        gap = ps.km(AU.reference @ rotations, AU.reference @ fit)
        print(chron, 'marker km (primary, min, max)', np.round([gap[0], gap.min(), gap.max()], 1))
        median, closest, count = unsigned(data[chron], rotations)
        print('all picks, median (primary, min, max), closest primary km, max count <20 km',
              np.round([median[0], median.min(), median.max(), closest[0], count.max()], 2))
        scaled = Rotation.from_rotvec(-ages[0]*np.array([.9, .95, 1.])[:, None]*rates[0])
        print('median at 90%, 95%, 100% PMM', unsigned(data[chron], scaled.as_matrix())[0].round(2))
        flags = set()
        for reverse in (False, True):
            ref = fit.T if reverse else fit
            predictions = rotations.transpose(0, 2, 1) if reverse else rotations
            for cutoff in (100, 50):
                s = sample(data[chron], fit, reverse, cutoff)
                if not len(s.moving):
                    flags.add(0)
                    print('empty', reverse, cutoff)
                    continue
                reference = s.scores(ref)
                scores = np.array([s.scores(p) for p in predictions])
                med = np.median(scores, axis=1)
                flags.add(flag(scores, reference))
                print('AU' if reverse else 'AN', cutoff, len(s.moving), 'bins',
                      dict(zip((np.unique(s.bins)*10).tolist(), scores[0].round(1).tolist())),
                      'fit PMM MIDAS min max nearest(fit PMM)',
                      np.round([np.median(reference), med[0], med[1], med.min(), med.max(),
                                s.nearest(ref), s.nearest(predictions[0])], 1))
        print('flag', flags in ({1}, {-1}))


if __name__ == '__main__':
    main()
