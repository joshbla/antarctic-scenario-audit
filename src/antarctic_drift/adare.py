"""Opening forecasts from pre-extinction picks, checked against independent geodesy."""

import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial.transform import Rotation

from . import hellinger as h
from .stations import ANTARCTIC, AUSTRALIAN, sites
from .transfer import unit_vector

OLD = '7d061cb9a8b4558348697d131a8d5886e8a8c9fe9c89864f2e5ae5fbf1ca0ce5'
AGES = {'C18o': 40.145, 'C13o': 33.705, 'C12o': 31.034}
WEST = ('CLRK', 'MCAR', 'SDLY', 'KHLR')
RADIUS = 6371


def picks(chron, moving):
    """Select whole sections matching the requested pair; never pool the two ridges."""
    if chron not in AGES or moving not in (1, 3):
        raise ValueError('Unknown chron or plate')
    with zipfile.ZipFile(h.verify_archive(h.RAW / 'granot13.zip', OLD)) as z:
        member, = [n for n in z.namelist() if f'.{chron}.' in n and n.endswith('.pick')]
        lines = z.read(member).decode().splitlines()
    rows = np.loadtxt([line for line in lines if '-40.029041 12 1.187668' not in line],
                      usecols=range(5))
    sections = [s for s in np.unique(rows[:, 1]) if set(rows[rows[:, 1] == s, 0]) == {2, moving}]
    selected = rows[np.isin(rows[:, 1], sections)]
    selected[selected[:, 0] == moving, 0] = 1
    return selected


def solve(moving, chron, omit_section=False):
    rows = picks(chron, moving)
    if omit_section:
        if (moving, chron) != (1, 'C12o'):
            raise ValueError('Only omit the disputed Australian C12o section')
        rows = rows[rows[:, 1] != 12]
    return h.fit_details(rows, local_limit_deg=10 if moving == 3 else None)


def spin(group):
    """Least-squares fit to tangent velocities; radius absorbed into the spin."""
    # x × (omega × x) = (I - x xᵀ) omega for unit x.
    x = np.array([s.point for s in group])
    v = np.array([s.velocity for s in group])
    return np.linalg.solve(len(group)*np.eye(3) - x.T @ x, np.cross(x, v).sum(axis=0))


def gps_spins(data, names):
    def fit(group, drop):
        return spin([data[n] for n in group if n != drop])
    return np.array([fit(names, n) - fit(ANTARCTIC, n) for n in (None, *names, *ANTARCTIC)])


def projection(lat, lon, eastward):
    x = unit_vector(lat, lon)
    east = unit_vector(0, lon+90)
    direction = east if eastward else np.cross(x, east)
    return np.cross(x, direction)


def stages(rotations):
    def rate(a, b):
        return RADIUS * (rotations[b] * rotations[a].inv()).as_rotvec() / (AGES[a]-AGES[b])
    return np.array([rate('C18o', 'C13o'), rate('C13o', 'C12o'), rate('C18o', 'C12o')])


def draws(fits):
    rng = np.random.default_rng(804)
    return stages({c: Rotation.from_rotvec(rng.multivariate_normal(np.zeros(3), f.cov_left, 10000))
                   * f.rotation for c, f in fits.items()})


def forecasts(previous, latest, long_window):
    warning = previous > 0 and 0 < latest < .75*previous
    return np.array([latest/2 if warning else latest, latest, latest/2, 0., long_window])


def report(fits, moving, lat, lon, gps):
    print('Moving plate', moving, 'chron, picks, pole, condition')
    for c, f in fits.items():
        print(c, f.n_points, np.round(h.rotation_to_euler(f.rotation), 3), round(f.h112_cond))
    rates = stages({c: f.rotation for c, f in fits.items()})
    samples = draws(fits)
    print('lat lon; previous, latest, long; GPS, deletion range; errors rule/full/half/zero/long')
    for dy, dx in [(0, 0), (1, 0), (-1, 0), (0, 5), (0, -5)]:
        axis = projection(lat+dy, lon+dx, moving == 3)
        target = gps @ axis
        values = rates @ axis
        errors = abs(forecasts(*values) - target[0])
        print(lat+dy, lon+dx, values.round(2),
              np.round([target[0], target[1:].min(), target[1:].max()], 2), errors.round(2))
        if not dy and not dx:
            p, q, _ = samples @ axis
            print('95% latest, contrast', np.quantile([q, q-.75*p], [.025, .975], axis=1).T.round(2))


def main():
    cases = [(3, -71, 173, WEST), (1, -55, 120, AUSTRALIAN)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        jobs = {(m, c): pool.submit(solve, m, c) for m, *_ in cases for c in AGES}
        omit = pool.submit(solve, 1, 'C12o', True)
        data = sites() | sites(WEST, min_years=10)
        for m, lat, lon, names in cases:
            fits = {c: jobs[m, c].result() for c in AGES}
            if m == 3:
                print('Original West group: site speeds',
                      {n: round(float(np.linalg.norm(data[n].velocity)), 2) for n in names})
                print('Original projection, including deletions',
                      (gps_spins(data, names) @ projection(lat, lon, True)).round(2))
                print('Exploratory comparison excluding KHLR')
                names = tuple(n for n in names if n != 'KHLR')
            gps = gps_spins(data, names)
            report(fits, m, lat, lon, gps)
            if m == 1:
                print('Dropping all of section 12')
                report(fits | {'C12o': omit.result()}, m, lat, lon, gps)


if __name__ == '__main__':
    main()
