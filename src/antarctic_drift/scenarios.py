"""Recover early scenario motion from the Davies tidal grids. See docs/models/scenarios.md."""

import struct
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from zipfile import ZipFile

import numpy as np
import pygplates
from scipy.ndimage import label
from scipy.optimize import least_squares
from scipy.spatial import KDTree
from scipy.spatial.transform import Rotation

from .latitude_pilot import RAW, SOURCES, angle, file_sha256, rotation_matrix
from .opening import AU, geodesy
from .transfer import unit_vector, vector_to_latlon

ARCHIVE = RAW / 'davies-grids.zip'
DIGEST = '222a5bbdc8a73f47d8b5163f8d807bc0c2724af0f586d5b4776cc4b384f019ba'
SCENARIOS = ('amn', 'aurn', 'pun', 'novon')
ANT = unit_vector(-80, 90)
AUS = unit_vector(-25, 135)
LAT = np.arange(-90, 90.25, .25)
WEIGHT = np.cos(np.radians(LAT))
KM_PER_DEG = np.pi * 6371 / 180
CELL = KM_PER_DEG / 4  # km at equator
CAP = 8  # exclude the artificial polar strips (nominally 2°)


def grids():
    if file_sha256(ARCHIVE) != DIGEST:
        raise ValueError('Unexpected Davies archive')
    return ZipFile(ARCHIVE)


def water(archive, scenario, time):
    """MATLAB grd_in, restricted to this archive. First column at 0°E."""
    data = archive.read(f'Grid files/{scenario}1_{time}')
    lon = -180 if scenario in ('amn', 'pun') else 0
    header = struct.unpack_from('>3i5f6i', data)
    if header != (32, 1440, 721, -90, 90, lon, lon+360, .25, 0, 32, 4, 0, 4, 4152960):
        raise ValueError('Unexpected grid header')
    depth = np.frombuffer(data, '>f4', 721*1440, 56)
    mask = np.frombuffer(data, '>i4', depth.size, 64+depth.nbytes)
    if not np.array_equal(mask, depth > 0):
        raise ValueError('Mask and depth disagree')
    return np.roll(mask.astype(bool).reshape(721, 1440), 4*lon, axis=1)


def xyz(i, j):
    lat, lon = np.radians(i/4 - 90), np.radians(j/4)
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))


def components(wet):
    # Don't let the numerical boundary join unrelated land.
    dry = ~wet
    dry[:CAP] = dry[-CAP:] = False
    ids, n = label(dry)
    remap = np.arange(n+1)
    for left, right in np.unique(ids[:, [0, -1]], axis=0):
        if left and right:
            remap[remap == remap[left]] = remap[right]
    ids = remap[ids]
    i, j = np.nonzero(ids)
    sizes = np.bincount(ids[i, j], weights=WEIGHT[i]) * CELL**2 / 1e6
    return ids, sizes


@dataclass
class Outline:
    center: np.ndarray
    coast: np.ndarray
    area: float


class Unresolved(ValueError):
    pass


def outline(parts, area):
    ids, sizes = parts
    matches = np.flatnonzero(abs(sizes/area - 1) < .1)
    if len(matches) != 1:
        raise Unresolved(f'{len(matches)} candidates near {area} million km²')
    land = ids == matches[0]
    i, j = np.nonzero(land)
    center = WEIGHT[i] @ xyz(i, j)
    # Midpoints of edges crossing the coast; omit edges to artificial polar rows.
    x, y = np.nonzero(land != np.roll(land, -1, axis=1))
    belt = land[CAP:-CAP]
    r, c = np.nonzero(belt[:-1] != belt[1:])
    coast = np.vstack((xyz(x, y+.5), xyz(r+CAP+.5, c)))
    return Outline(center / np.linalg.norm(center), coast, sizes[matches[0]])


def refine(points, tree, seed):
    def residual(v):
        moved = Rotation.from_rotvec(v).apply(points @ seed.T)
        return tree.query(moved)[0]

    result = least_squares(residual, np.zeros(3), loss='soft_l1', f_scale=np.radians(.25))
    if not result.success:
        raise Unresolved('Coast fit failed')
    return Rotation.from_rotvec(result.x).as_matrix() @ seed


def register(source, target):
    """Align centers, search all spins, then refine all three angles on coastlines."""
    tree = KDTree(target.coast)
    base, _ = Rotation.align_vectors(target.center, source.center)
    spins = Rotation.from_rotvec(np.radians(np.arange(0, 360, 2))[:, None] * target.center)
    trials = (spins * base).as_matrix()
    scores = np.array([np.quantile(tree.query(source.coast[::4] @ m.T)[0], .9) for m in trials])
    away = np.abs(np.arange(len(scores)) - scores.argmin())
    if np.any((np.minimum(away, len(scores)-away) >= 10) & (scores < np.radians(1))):
        raise Unresolved('Competing spin')
    matrix = refine(source.coast, tree, trials[np.argmin(scores)])
    moved = source.coast @ matrix.T
    d = max(np.quantile(tree.query(moved)[0], .9),
            np.quantile(KDTree(moved).query(target.coast)[0], .9))
    mismatch = np.degrees(2*np.arcsin(d/2))
    if mismatch >= 1:
        raise Unresolved(f'coast mismatch {mismatch:.2f}°')
    return matrix, mismatch


def separation_change(ma, mb, ant=ANT):
    return np.degrees(angle(ma @ ant, mb @ AUS) - angle(ant, AUS))


def speed_bound(delta, time):
    """At least one of the two markers travels this fast on average (cm/yr)."""
    return abs(delta)*KM_PER_DEG / (2 * time * 10)


def gap(ant, aus):
    d = KDTree(aus.coast).query(ant.coast)[0].min()
    return np.degrees(2*np.arcsin(d/2))


def geodetic(time):
    # ITRF2014-PMM, Cartesian mas/yr. Constant relative angular velocity in ANT.
    return Rotation.from_rotvec(geodesy(AU)*time, degrees=True).as_matrix()


def repeat_stage():
    name, digest = SOURCES['matthews']
    if file_sha256(RAW / name) != digest:
        raise ValueError('Unexpected Matthews rotations')
    model = pygplates.RotationModel(str(RAW / name))
    past = model.get_rotation(20., 801, anchor_plate_id=802, use_identity_for_missing_plate_ids=False)
    return rotation_matrix(past).T


def report(scenario):
    lines = [scenario]
    with grids() as archive:
        zero = components(water(archive, scenario, 0))
        ant, aus = outline(zero, 12), outline(zero, 7.7)
        lines.append(f'0 gap {gap(ant, aus):.2f}°')
        # Restrict the refit to the Indian Ocean side (0–180°E).
        east = ant.coast[ant.coast[:, 1] > 0]
        for time in (20, 40):
            wet = water(archive, scenario, time)
            cap = np.average(wet[CAP:40].mean(axis=1), weights=WEIGHT[CAP:40])
            parts = components(wet)
            lines.append(f'+{time} polar water {wet[:40].mean():.2%} weighted {cap:.2%}')
            try:
                shape = outline(parts, 12)
                ma, da = register(ant, shape)
                a = ma @ ANT
                alternative = refine(east, KDTree(shape.coast), ma)
                lat, lon = vector_to_latlon(a)
                lines.append(f'ANT {shape.area:.2f} Mkm² {lat:.2f} {lon:.2f}E '
                             f'travel {np.degrees(angle(ANT, a)):.2f} coast {da:.2f} '
                             f'east shift {np.degrees(angle(alternative @ ANT, a)):.2f}')
                australia = outline(parts, 7.7)
                lines.append(f'gap {gap(shape, australia):.2f}°')
                mb, db = register(aus, australia)
                b = mb @ AUS
                lat, lon = vector_to_latlon(b)
                delta = separation_change(ma, mb)
                lines.append(f'AUS {australia.area:.2f} Mkm² {lat:.2f} {lon:.2f}E coast {db:.2f} '
                             f'Δ {delta:.2f} east Δ {separation_change(alternative, mb):.2f} '
                             f'bound {speed_bound(delta, time):.2f} cm/yr')
                for lon in (45, 110, 135):
                    lines.append(f'75S {lon}E Δ {separation_change(ma, mb, unit_vector(-75, lon)):.2f}')
                if time == 20:
                    for years in (5, 10, 15):
                        change = separation_change(np.eye(3), geodetic(years))
                        rate = (delta - change) * KM_PER_DEG / (10*(20-years))
                        lines.append(f'After {years} Myr geodetic Δ {change:.2f}: {rate:.2f} cm/yr')
            except Unresolved as exc:
                lines.append(f'Stop: {exc}')
                break
    return '\n'.join(lines)


if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=len(SCENARIOS)) as pool:
        results = pool.map(report, SCENARIOS)
        print(f'Initial {np.degrees(angle(ANT, AUS)):.2f}°, '
              f'repeat 20 Myr Δ {separation_change(np.eye(3), repeat_stage()):.2f}°, '
              f'geodetic Δ {separation_change(np.eye(3), geodetic(20)):.2f}°')
        print(*results, sep='\n')
