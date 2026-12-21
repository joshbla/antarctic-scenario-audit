"""Check if competing and single-ridge forecasts differ before opening GPS targets."""

from collections import defaultdict
from zipfile import ZipFile

import numpy as np

from .hellinger import RAW, verify_archive
from .ridge import CK95, GTS12, RADIUS
from .transfer import unit_vector

DIGEST = '16c267c259b20003b187f3fdd048241a0779b0c14741377ee2147e6dd345bb82'
WEST_SECTIONS = {'C20o': 17, 'C21o': 25, 'C22o': 20}
FLANKS = (('west', 'Canada'), ('east', 'Eurasia'))  # Greenland side first


def load():
    picks = defaultdict(dict)
    with ZipFile(verify_archive(RAW / 'gaina02.zip', DIGEST)) as archive:
        for chron, section in WEST_SECTIONS.items():
            name = f'NAM-EUR.{chron[1:3]}.final.data.Gaina++_2002_EPSL.pick'
            lines = archive.read('Gaina++_2002_EPSL/' + name).decode().splitlines()
            for line in lines[1:]:
                fields = line.split()
                if not fields:
                    continue
                plate, segment = map(int, fields[:2])
                lat, lon, sigma = map(float, fields[2:5])
                if segment == section and plate in (1, 3):
                    flank = 'west' if plate == 3 else 'Canada'
                elif plate == 3 and 59 <= lat <= 62 and -42.5 <= lon <= -32:
                    flank = 'east'
                elif plate == 2 and 57.75 <= lat <= 60 and -25 <= lon <= -16:
                    flank = 'Eurasia'
                else:
                    continue
                tag = fields[5] if fields[5].isdigit() else fields[6]
                picks[flank, chron][lat, lon] = (sigma, tag)
    return picks


def width(young, old, outward):
    """Normal spacing of two stripes on one plate in km; vectors in Cartesian space."""
    if min(len(young), len(old)) < 2:
        raise ValueError('Insufficient picks')
    y, o = young.mean(axis=0), old.mean(axis=0)
    basis = np.linalg.svd(y[None, :])[2][1:].T
    centred = np.vstack([young - y, old - o]) @ basis
    _, s, vt = np.linalg.svd(centred, full_matrices=False)
    if np.isclose(s[0], s[1]):
        raise ValueError('Indeterminate strike')
    normal = basis @ vt[-1]
    if normal @ outward < 0:
        normal = -normal
    return RADIUS * ((o - y) @ normal)


def estimate(picks, flank, start, omit):
    stripes = []
    variance = 0.
    for chron in ('C20o', start):
        rows = [(unit_vector(*pos), sigma) for pos, (sigma, tag) in picks[flank, chron].items()
                if tag != omit]
        if len(rows) < 2:
            raise ValueError(f'Insufficient picks: {flank} {chron}')
        points, sigmas = zip(*rows)
        stripes.append(np.array(points))
        variance += np.sum(np.square(sigmas)) / len(rows)**2
    north = np.array([0., 0., 1.])
    east = np.cross(north, stripes[0].mean(axis=0))
    outward = {'west': north, 'Canada': -north, 'east': -east, 'Eurasia': east}
    return width(*stripes, outward[flank]), variance


def rates(picks, start='C21o', ages=GTS12, omit=None):
    dt = ages[start] - ages['C20o']
    totals = np.array([np.sum([estimate(picks, f, start, omit) for f in pair], axis=0)
                       for pair in FLANKS])
    return totals[:, 0] / dt, np.sqrt(totals[:, 1]) / dt


def forecasts(full):
    return {'full': full, 'half': full/2, 'stop': np.zeros_like(full),
            'competition': np.where(full < full.max(), full/2, full),
            'single': np.where(full < 15, full/2, full)}


def main():
    picks = load()
    tags = []
    for pair in FLANKS:
        tags.append({tag for flank in pair for chron in ('C20o', 'C21o')
                     for _, tag in picks[flank, chron].values()})
        for f in pair:
            print(f, 'counts C20o/21o/22o', [len(picks[f, c]) for c in WEST_SECTIONS],
                  'C21o–20o width km', round(estimate(picks, f, 'C21o', None)[0], 2))
    print('Labrador / Reykjanes, mm/yr')
    for label, options in [('primary', {}), ('long', {'start': 'C22o'}), ('CK95', {'ages': CK95})]:
        full, sigma = rates(picks, **options)
        print(label, full.round(2), 'nominal SD', sigma.round(2))
        for rule, result in forecasts(full).items():
            print(rule, result.round(2))
    for tag in sorted(tags[0] | tags[1]):
        label = 'omit shared' if tag in tags[0] & tags[1] else 'omit'
        try:
            print(label, tag, rates(picks, omit=tag)[0].round(2))
        except ValueError as exc:
            print(label, tag, exc)


if __name__ == '__main__':
    main()
