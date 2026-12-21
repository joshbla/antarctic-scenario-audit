"""Conditional hindcast from dated Pacific volcanoes. See docs/models/pacific.md."""

from dataclasses import dataclass

import numpy as np
from openpyxl import load_workbook
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation, Slerp

from .latitude_pilot import (
    MARKER_LAT, MARKER_LON, RAW, SOURCES, angle, file_sha256, unit_vector,
)

RADIUS = 6371.0  # km; 1 km/Myr = 1 mm/yr
BOOK_HASH = '27186b36b13f6d4cf7808ad27da038bc4f13a6a0a32892cd12f6b1f5d3db9b0f'
CHAINS = ('Hawaii', 'Louisville HK19')
OLD = (40.13, 71.1)
MIDDLE = (20.1, 40.1)
YOUNG = (0.0, 20.1)


@dataclass(frozen=True)
class Volcano:
    chain: str
    name: str
    site: np.ndarray
    age: float
    error: float
    method: str


def volcanoes() -> list[Volcano]:
    path = RAW / 'pacific.xlsx'
    if file_sha256(path) != BOOK_HASH:
        raise ValueError('Unexpected Pacific workbook')
    book = load_workbook(path, data_only=True, read_only=True)
    rows = []
    try:
        for chain in (*CHAINS, 'Rurutu'):
            for row in book[chain].iter_rows(min_row=2, values_only=True):
                _, lat, lon, age, error, name, _, method = row[:8]
                if row[11] != 'g' or age is None or method is None:
                    continue
                if method not in ('40Ar/39Ar', 'K/Ar', 'K/Ar (Casignol technique)'):
                    raise ValueError(method)
                if error is None or error <= 0:
                    raise ValueError(name)
                rows.append(Volcano(chain, name, unit_vector(lat, lon), age, error, method))
    finally:
        book.close()
    return rows


class Circuit:
    """Read only the two local edges, avoiding the absolute rotation model."""

    def __init__(self):
        filename, digest = SOURCES['matthews']
        path = RAW / filename
        if file_sha256(path) != digest:
            raise ValueError('Unexpected Matthews file')
        edges = {(901, 804): [], (804, 802): []}
        for line in path.read_bytes().splitlines():
            fields = line.split(b'!')[0].split()
            if not fields or fields[0] not in (b'901', b'804'):
                continue
            age, lat, lon, degrees = map(float, fields[1:5])
            if age <= 73.6:
                key = int(fields[0]), int(fields[5])
                edges[key].append((age, np.radians(degrees) * unit_vector(lat, lon)))

        def interpolator(key):
            times, vectors = zip(*edges[key])
            return Slerp(times, Rotation.from_rotvec(np.array(vectors)))

        self.pacific = interpolator((901, 804))
        self.west = interpolator((804, 802))

    def transfer(self, site, age, locked=False):
        west = self.pacific(age).apply(site)
        return west if locked else self.west(age).apply(west)


@dataclass(frozen=True)
class Track:
    times: np.ndarray  # signed ages relative to origin, positive in training
    points: np.ndarray

    def unwind(self, omega):
        positions = Rotation.from_rotvec(-self.times[:, None] * omega).apply(self.points)
        center = positions.mean(axis=0)
        return positions, center / np.linalg.norm(center)


def tracks(rows, circuit, window, origin, *, shift='central', locked=False,
           argon_only=False, rurutu=False) -> dict[str, Track]:
    low, high = window
    chains = (*CHAINS, 'Rurutu') if rurutu else CHAINS
    groups = {chain: [] for chain in chains}
    for v in rows:
        if v.chain not in groups or (argon_only and v.method != '40Ar/39Ar'):
            continue
        if v.age - v.error < low or v.age + v.error > high or abs(v.age - origin) <= v.error:
            continue
        delta = {'central': 0, 'early': v.error, 'late': -v.error,
                 'older': 1, 'younger': -1}[shift]
        age = v.age + delta
        if not low <= age <= high or age == origin:
            age = v.age  # retain central age if full 1 Myr shift would leave the window
        groups[v.chain].append((age - origin, circuit.transfer(v.site, age, locked)))
    result = {}
    for name, group in groups.items():
        if not group:
            raise ValueError(f'No observations for {name} in {window}')
        times, points = zip(*group)
        result[name] = Track(np.array(times), np.array(points))
    return result


@dataclass(frozen=True)
class Fit:
    omega: np.ndarray
    sources: dict[str, np.ndarray]
    stationary: dict[str, np.ndarray]

    def predictions(self, name, lead, drift=0.0):
        # Plume drift after the origin, parallel to omega (signed mm/yr).
        source_rate = np.zeros(3)
        if drift:
            if not np.linalg.norm(self.omega):
                raise ValueError('Zero velocity has no drift axis')
            source_rate = self.omega * (drift / (RADIUS * np.linalg.norm(self.omega)))
        return np.array([
            Rotation.from_rotvec(lead * (source_rate - scale * self.omega)).apply(p)
            for scale, p in ((0, self.sources[name]), (0.5, self.sources[name]),
                             (1, self.sources[name]), (0, self.stationary[name]))
        ])


def fit(training: dict[str, Track]) -> Fit:
    if len(training) < 2 or any(len(g.times) < 2 or np.min(g.times) <= 0 for g in training.values()):
        raise ValueError('Need at least two tracks with older data')

    def residuals(omega):
        parts = []
        for group in training.values():
            positions, p = group.unwind(omega)
            parts.append((positions - p).ravel() / np.sqrt(len(positions)))
        return np.concatenate(parts)

    result = least_squares(residuals, np.zeros(3), gtol=1e-12)
    if not result.success or np.linalg.matrix_rank(result.jac) < 3:
        raise ValueError('No resolved rotation')
    sources = {k: g.unwind(result.x)[1] for k, g in training.items()}
    stationary = {k: g.unwind(np.zeros(3))[1] for k, g in training.items()}
    return Fit(result.x, sources, stationary)


def errors(model, targets, drift=0.0):
    for name, group in targets.items():
        for t, point in zip(group.times, group.points, strict=True):
            if t >= 0:
                raise ValueError('Scoring requires younger data')
            predictions = model.predictions(name, -t, drift)
            yield name, -t, RADIUS * np.array([angle(q, point) for q in predictions])


def rms(records):
    groups = {}
    for name, _, distances in records:
        groups.setdefault(name, []).append(distances ** 2)
    return np.sqrt(np.mean([np.mean(group, axis=0) for group in groups.values()], axis=0))


def report(rows, circuit, train_window, target_window):
    origin = target_window[1]
    print(f'Origin {origin} Ma. RMS km: stop, half, persist, stationary fit')

    def show(label, records):
        counts = [sum(name == chain for name, _, _ in records) for chain in CHAINS]
        print(f'{label:14} {counts!s:9}', np.round(rms(records), 1))

    variants = {'central': {}, 'Ar/Ar': {'argon_only': True}, 'locked': {'locked': True}}
    for shift in ('early', 'late', 'older', 'younger'):
        variants[shift] = {'shift': shift}
    if train_window == OLD:
        variants['+Rurutu'] = {'rurutu': True}
    for label, options in variants.items():
        training = tracks(rows, circuit, train_window, origin, **options)
        model = fit(training)
        targets = tracks(rows, circuit, target_window, origin,
                         **{k: v for k, v in options.items() if k != 'rurutu'})
        records = list(errors(model, targets))
        show(label, records)
        for chain in CHAINS:
            show(chain, [r for r in records if r[0] == chain])
        if label == 'central':
            marker = unit_vector(MARKER_LAT, MARKER_LON)
            print('training sizes', [len(g.times) for g in training.values()])
            print('marker, max speed mm/yr', np.round(RADIUS * np.array([
                np.linalg.norm(np.cross(model.omega, marker)), np.linalg.norm(model.omega)]), 2))
            show('<=10 Myr', [r for r in records if r[1] <= 10])
            show('>10 Myr', [r for r in records if r[1] > 10])
            for drift in (-10, -5, 5, 10):
                show(f'drift {drift:+}', list(errors(model, targets, drift)))


if __name__ == '__main__':
    rows, circuit = volcanoes(), Circuit()
    report(rows, circuit, OLD, MIDDLE)
    report(rows, circuit, MIDDLE, YOUNG)
