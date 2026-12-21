"""Changes of relative rotation implied by early maps. See docs/models/turns.md."""

from itertools import combinations
from zipfile import ZipFile

import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation, Slerp

from . import hellinger as h
from . import scenarios as s
from .closure import early_rotations
from .latitude_pilot import angle, rotation_matrix, verify_inputs
from .ridge import GTS12

PLATES = (101, 201, 301, 501, 701, 801, 802)


def separation(a, b):
    return np.degrees((a * b.inv()).magnitude())


def changes(series, lead, prior=10):
    """Series in increasing age at 1 Myr spacing. Compare later motion to continuation."""
    old, switch, end = series[lead+prior:], series[lead:-prior], series[:-lead-prior]
    first = switch * old.inv()
    continuation = Rotation.from_rotvec(first.as_rotvec() * (lead/prior)) * switch
    return separation(end, continuation)


def relative(model, moving, fixed, ages):
    def at(age):
        r = model.get_rotation(float(age), moving, anchor_plate_id=fixed,
                               use_identity_for_missing_plate_ids=False)
        if r is None:
            raise ValueError(f'Missing rotation {moving}–{fixed} at {age} Ma')
        return rotation_matrix(r)

    return Rotation.from_matrix(np.array([at(age) for age in ages]))


def continents(path):
    model = pg.RotationModel(str(path))
    return {pair: relative(model, *pair, range(201)) for pair in combinations(PLATES, 2)}


def capricorn(ages=GTS12):
    """Direct Table 3 solutions on the common dated subset, interpolated to whole Ma."""
    knots = {}
    with ZipFile(h.verify_archive(h.ARCHIVE_PATH, h.ARCHIVE_SHA256)) as archive:
        for member in archive.namelist():
            if '/SEIR_Tbl3/' in member and '.model.' in member:
                chron = member.split('.')[1]
                if chron in ages:
                    fit = h._parse_model_text(chron, archive.read(member).decode())
                    knots[ages[chron]] = fit.ahat
    if set(knots) != {age for chron, age in ages.items() if chron != 'C33y'}:
        raise ValueError('Unexpected dated subset of Table 3')
    dates = sorted(knots)
    rotations = Rotation.from_matrix(np.array([knots[d] for d in dates]))
    first = int(np.ceil(dates[0]))
    return first, Slerp(dates, rotations)(np.arange(first, int(dates[-1])+1))


def requirement(relative_map, lead):
    prior = Rotation.from_matrix(s.geodetic(10))
    expected = Rotation.from_matrix(s.geodetic(10 + lead))
    position = relative_map.inv().apply(s.ANT)
    gap = np.degrees(angle(position, expected.inv().apply(s.ANT)))
    return separation(relative_map, prior), separation(relative_map, expected), gap


def root_radius(target, allowance):
    """Upper bound in degrees on distance between principal square roots (small rotations)."""
    bound = target.magnitude() + np.radians(allowance)
    if allowance < 0 or bound >= np.pi/2:
        raise ValueError('Require a small rotation ball')
    return allowance / (2*np.cos(bound/4))


def midpoint(target, years, change_cap, map_error=2):
    """Marker angle to map midpoint, feasible radius and minimum geographic miss in km."""
    baseline = s.geodetic(years).T @ s.ANT
    center = (target ** .5).inv().apply(s.ANT)
    gap = np.degrees(angle(center, baseline))
    radius = root_radius(target, change_cap + map_error)
    return gap, radius, s.KM_PER_DEG * max(0, gap-radius)


def maximum(hist, lead, prior=10, oldest=100):
    def peak(pair, series):
        values = changes(series[:oldest+1], lead, prior)
        return max(values), pair, lead+values.argmax()

    return max(peak(pair, series) for pair, series in hist.items())


def main():
    paths = verify_inputs()
    models = {name: continents(path) for name, path in paths.items()}
    first, local = capricorn()
    for name, path in paths.items():
        series = relative(pg.RotationModel(str(path)), 501, 511, range(first, first+len(local)))
        print(name, 'India–Capricorn excursion °', max(separation(series, series[0])))
        hist = models[name]
        print('0–200 Ma peak', maximum(hist, 10, oldest=200))
        print('largest 10 Myr stage °', max(max(separation(r[10:101], r[:91])) for r in hist.values()))
        print('20 Myr stages', maximum(hist, 20, 20))
    print('Table 3 largest 10 Myr stage °', max(separation(local[10:], local[:-10])))
    for ages in (GTS12 | {'C32y': 71.939}, {k: v for k, v in GTS12.items() if k != 'C32y'}):
        print('Table 3 age sensitivity °', max(changes(capricorn(ages)[1], 10)))
    maps = {}
    for name in ('novon', 'pun'):
        _, _, ma, east, mb = early_rotations(name)
        maps[name] = Rotation.from_matrix(ma.T @ mb)
        maps[name+' east'] = Rotation.from_matrix(east.T @ mb)
        print(name, 'vs previous 20 Myr °', separation(maps[name], Rotation.from_matrix(s.repeat_stage())))
    for lead in (10, 15, 20):
        print(f'After 10 Myr continuation, {lead} Myr to go')
        maxima = []
        for name, hist in models.items():
            peak, pair, age = maximum(hist, lead)
            maxima.append(peak)
            print(name, pair, age, f'Ma {peak:.3f}°; AU–AN {max(changes(hist[801, 802][:101], lead)):.3f}°')
        values = changes(local, lead)
        maxima.append(max(values))
        print('Table 3', first+lead+values.argmax(), f'Ma {max(values):.3f}°')
        for name, target in maps.items():
            turn, delta, gap = requirement(target, lead)
            miss = max(0, gap - 2 - max(maxima)) * s.KM_PER_DEG
            print(name, f'remaining {turn:.3f}° departure {delta:.3f}° '
                  f'marker {gap:.3f}° minimum miss {miss:.1f} km')
    for half in (10, 15):
        cap = max(max(changes(local, half, half)),
                  *(maximum(hist, half, half)[0] for hist in models.values()))
        for name, target in maps.items():
            print(name, 'midpoint Myr, cap °, gap °, radius °, minimum km',
                  np.round([half, cap, *midpoint(target, half, cap)], 4))


if __name__ == '__main__':
    main()
