"""Historical sensitivity of the early-map test. See docs/models/turn-scale.md."""

from itertools import combinations
from zipfile import ZipFile

import numpy as np
from openpyxl import load_workbook
from scipy.spatial.transform import Rotation, Slerp

from . import hellinger, turns as t
from .transfer import RAW, VaesCircuit, euler_matrix, verify_circuit_file

TABLE_HASH = 'b8c445d21afd4ca3684c6d908aef4721d3ddfba85b5c9fea11cfc724490a783f'

# C12o, C13y, C18.1y, C20o, C21o, C22o, C23o, C24.1y, C24.3o, C25y,
# C26y, C28y, C31y, C32.1y, C33y, C33o. Table S1 and GMT boundaries.
TABLE_AGES = [30.977, 33.214, 38.398, 43.45, 47.76, 49.666, 51.724, 52.54,
              53.9, 57.101, 58.969, 63.537, 68.351, 71.451, 74.201, 79.9]
GTS12 = [31.034, 33.157, 38.615, 43.432, 47.349, 49.344, 51.833, 52.62,
         53.983, 57.101, 58.959, 63.494, 68.369, 71.449, 74.309, 79.9]
CK95 = [30.939, 33.058, 38.426, 43.789, 47.906, 49.714, 51.743, 52.364,
        53.347, 55.904, 57.554, 62.499, 67.735, 71.071, 73.619, 79.075]


def whole_myr(plates=t.PLATES):
    circuit = VaesCircuit()
    return {p: Rotation.from_matrix([circuit.to_reference(p, i) for i in range(101)])
            for p in plates}


def pairs(series):
    return {(a, b): series[b].inv() * series[a] for a, b in combinations(series, 2)}


def links(omit=()):
    path = verify_circuit_file(RAW / 'Table_S1.xlsx', TABLE_HASH)
    book = load_workbook(path, read_only=True, data_only=True)
    rows = dict(enumerate(book.active.values, 1))
    book.close()
    spans = [(26, 38), (99, 112), (162, 170), (222, 243), (244, 245), (275, 283),
             (323, 324), (340, 350), (382, 397), (398, 406)]
    result = {}
    for start, end in spans:
        values = [rows[i] for i in range(start, end+1) if i not in omit]
        key, = {(r[2], r[7]) for r in values}
        rotations = Rotation.from_matrix([euler_matrix(*r[4:7]) for r in values])
        result[key] = Slerp([r[3] for r in values], rotations)
    return result


def history(edges, ages):
    """Complete S1 paths to South Africa on the 31–79.9 Ma subinterval."""
    ages = np.asarray(ages)
    if ages.min() < 31 or ages.max() > 79.9:
        raise ValueError('Outside reconstruction interval')
    somalia = edges[709, 701](ages)
    old = ages > 51.724
    antarctica = Rotation.identity(len(ages))
    antarctica[~old] = edges[802, 701](ages[~old])
    antarctica[old] = somalia[old] * edges[802, 709](ages[old])
    old = ages > 59.237
    india = Rotation.identity(len(ages))
    india[~old] = somalia[~old] * edges[501, 709](ages[~old])
    india[old] = antarctica[old] * edges[511, 802](ages[old]) * edges[501, 511](ages[old])
    north = edges[101, 714](ages)  # S1 325–326: Northwest Africa fixed to South Africa
    return {101: north, 201: edges[201, 701](ages), 301: north * edges[301, 101](ages),
            501: india, 701: Rotation.identity(len(ages)),
            801: antarctica * edges[801, 802](ages), 802: antarctica}


def scan(edges, clock=TABLE_AGES):
    """Compare adjacent 10 Myr stages on the chosen clock at 0.01 Myr spacing."""
    dates = np.arange(3200, 7901)/100
    if dates[0] < clock[0] or dates[-1] > clock[-1]:
        raise ValueError('Outside dated boundaries')
    paths = history(edges, np.interp(dates, clock, TABLE_AGES))
    return {pair: t.changes(r, 1000, 1000) for pair, r in pairs(paths).items()}


def with_c30(edges):
    """Supplement Table S1 with the separate archived Table 3 C30y fit."""
    path = hellinger.verify_archive(hellinger.ARCHIVE_PATH, hellinger.ARCHIVE_SHA256)
    with ZipFile(path) as archive:
        member, = (n for n in archive.namelist() if '/SEIR_Tbl3/ANT-CAP.C30y.' in n and '.model.' in n)
        model = hellinger._parse_model_text('C30y', archive.read(member).decode())
    cap = edges[511, 802]
    dates = np.sort(np.r_[cap.times, 66.38])
    poles = cap(dates)
    poles[dates == 66.38] = Rotation.from_matrix(model.ahat.T)
    return edges | {(511, 802): Slerp(dates, poles)}


def varied_speed(edges, fraction=.8):
    """Adversarial example. Retain each direct rotation and its path, change speed."""
    if not 0 <= fraction < 1:
        raise ValueError('Require positive speeds')
    result = edges.copy()
    for pair, bends in {
        (511, 802): [(67.4, 1), (77.4, -1)],
        (101, 714): [(67.4, 1), (77.4, -1)],
        (802, 709): [(77.4, 1)],
        (301, 101): [(77.4, 1)],
    }.items():
        link = edges[pair]
        dates = np.sort(np.r_[link.times, [age for age, _ in bends]])
        poles = link(dates)
        for age, sign in bends:
            i = link.times.searchsorted(age)
            room = min(age-link.times[i-1], link.times[i]-age)
            poles[dates == age] = link(age + sign*fraction*room)
        result[pair] = Slerp(dates, poles)
    return result


def midpoint_range(target, cap, allowance=2):
    """Bracket the minimum +10 Myr position departure, in km."""
    gap, _, lower = t.midpoint(target, 10, cap, allowance)
    return lower, t.s.KM_PER_DEG * max(0, gap-(cap+allowance)/2)


def main():
    _, _, ma, _, mb = t.early_rotations('novon')
    target = Rotation.from_matrix(ma.T @ mb)

    def report(label, peak):
        cap, pair, age = peak
        print(label, pair, f'{age:g} Ma {cap:.5f}°', np.round(midpoint_range(target, cap), 2), 'km')

    series = whole_myr(t.PLATES+(102, 503, 709))
    all_pairs = pairs(series)
    for new in (False, True):
        subset = {p: r for p, r in all_pairs.items() if (p[1] not in t.PLATES) == new}
        report('added pairs' if new else 'original pairs', t.maximum(subset, 10))

    edges = links()
    direct = history(edges, np.arange(32, 80))
    print('largest S1 vs CSV discrepancy °', max(max(t.separation(series[p][32:80], r))
                                                  for p, r in direct.items()))
    for age in (51.724, 59.237):
        both = history(edges, [age, np.nextafter(age, np.inf)])
        print('join', age, 'Ma °', max(t.separation(r[0], r[1]) for r in both.values()))
    for label, clock in [('S1', TABLE_AGES), ('GTS12', GTS12), ('CK95', CK95)]:
        values = scan(edges, clock)
        report(label, max((max(d), p, 42+d.argmax()/100) for p, d in values.items()))
    for omit in [(237,), (236, 237), (236, 237, 238, 239)]:
        values = scan(links(omit))
        report(f'omit {omit}', max((max(d), p, 42+d.argmax()/100) for p, d in values.items()))

    model = t.pg.RotationModel(str(t.verify_inputs()['matthews']))
    for age in (42.93, 43.8, 44, 46, 68, 68.35):
        dates = age + np.array([-10, 0, 10])
        paths = pairs(history(edges, dates))
        for pair in [(501, 801), (501, 701), (301, 501)]:
            v, m = paths[pair], t.relative(model, *pair, dates)
            u = v*m.inv()
            print(age, pair, 'S1, Matthews, poses, stages °',
                  np.round(np.r_[t.changes(v, 1, 1), t.changes(m, 1, 1), t.separation(v, m),
                                  t.separation(u[1:], u[:-1])], 3))
    for name, base in [('S1', edges), ('plus C30y', with_c30(edges))]:
        for f in (0, .5, .8):
            r = pairs(history(varied_speed(base, f), [57.4, 67.4, 77.4]))[301, 501]
            report(f'{name} speed ±{f:g}', (t.changes(r, 1, 1)[0], (301, 501), 67.4))


if __name__ == '__main__':
    main()
