"""Development hindcasts from unsmoothed magnetic observations. See docs/models/magnetic-hindcast.md."""

import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

import numpy as np
import openpyxl
import pygplates

from .latitude_pilot import (
    ANTIPODE_TOL, COINCIDENT_TOL, HORIZONS, MARKER_LAT, MARKER_LON, MIN_TARGET_AGE,
    PLATE, RAW, angle, axis_rotation, file_sha256, rotation_matrix, unit_vector, verify_inputs,
)

TABLE_SHA256 = 'ee9c657935d75e2bf103efe0da313c0704ced346670d04a2aba4b63af6d2b3e9'
MARKER = unit_vector(MARKER_LAT, MARKER_LON)
CORE = {101, 102, 201, 301, 501, 701, 801, 802}


class Circuit(Protocol):
    def matrix(self, plate: int, age: int) -> np.ndarray: ...


class RelativeCircuit:
    def __init__(self, path: Path):
        self.model = pygplates.RotationModel(str(path))

    def matrix(self, plate: int, age: int) -> np.ndarray:
        if plate == 707:
            raise ValueError('707 has conflicting geographic assignments')
        rotation = self.model.get_rotation(age, plate, anchor_plate_id=PLATE,
                                           use_identity_for_missing_plate_ids=False)
        if rotation is None:
            raise ValueError(f'No circuit from {plate} to {PLATE} at {age} Ma')
        return rotation_matrix(rotation)


@dataclass(frozen=True)
class Record:
    row: int
    study: str
    plate: int
    low: float
    high: float
    age: float
    pole: np.ndarray


def development_records() -> list[Record]:
    path = RAW / 'Table_S2.xlsx'
    if file_sha256(path) != TABLE_SHA256:
        raise ValueError(f'Unexpected digest for {path}')
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    records = []
    try:
        rows = book.worksheets[0].iter_rows(min_row=3, max_col=34, values_only=True)
        header = next(rows)
        for i, values in enumerate(rows, 4):
            r = dict(zip(header, values))
            if r['excl'] != 0 or r['Deenen'] == False:  # match notebook; keep letter codes
                continue
            low, high = r['min_age'], r['max_age']
            if low < MIN_TARGET_AGE or high - low > 20:
                continue
            if not low <= r['age'] <= high:
                raise ValueError(f'Age outside interval at row {i}')
            records.append(Record(i, ' '.join(r['authors'].split()), r['plateID'], low, high,
                                  r['age'], unit_vector(r['plat'], r['plon'])))
    finally:
        book.close()
    return records


@dataclass(frozen=True)
class Estimate:
    pole: np.ndarray
    age: float
    studies: int


def direction(vectors: list[np.ndarray]) -> np.ndarray:
    total = np.sum(vectors, axis=0)
    if np.linalg.norm(total) < 1e-12:
        raise ValueError('Undefined mean direction')
    return total / np.linalg.norm(total)


def estimate(records: list[Record], circuit: Circuit) -> Estimate:
    groups = defaultdict(list)
    for r in records:
        groups[r.study].append(r)
    poles, ages = [], []
    for group in groups.values():
        poles.append(direction([r.pole if r.plate == PLATE else
                                circuit.matrix(r.plate, round(r.age)) @ r.pole for r in group]))
        ages.append(np.mean([r.age for r in group]))
    return Estimate(direction(poles), float(np.mean(ages)), len(groups))


def marker_latitude(south: np.ndarray) -> float:
    return math.degrees(angle(south, MARKER)) - 90


def predict(older: Estimate, latest: Estimate, target: float) -> np.ndarray:
    """Persistence, constant pole velocity and exponential decay, in degrees latitude."""
    if not older.age > latest.age > target:
        raise ValueError('Expected decreasing ages')
    theta = angle(older.pole, latest.pole)
    lat = marker_latitude(latest.pole)
    if theta < COINCIDENT_TOL:
        return np.full(3, lat)
    if math.pi - theta < ANTIPODE_TOL:
        raise ValueError('Cannot extrapolate antipodes')
    axis = np.cross(older.pole, latest.pole)
    speed = theta / (older.age - latest.age)
    dt = latest.age - target
    effective = -20 * math.expm1(-dt / 20)
    return np.array([lat, *(marker_latitude(axis_rotation(axis, speed * t) @ latest.pole)
                            for t in (dt, effective))])


def window(records: list[Record], start: int) -> list[Record]:
    return [r for r in records if start <= r.low and r.high < start + 20]


def enough(records: list[Record]) -> bool:
    return len({r.study for r in records}) >= 2


@dataclass(frozen=True)
class Score:
    origin: int
    horizon: int
    direct: bool
    prediction: np.ndarray
    target: Estimate
    target_rows: tuple[Record, ...]

    @property
    def errors(self):
        return abs(self.prediction - marker_latitude(self.target.pole))


def hindcast(records: list[Record], train: Circuit, score: Circuit,
             origins=range(160, 281, 20)) -> list[Score]:
    results = []
    for t in origins:
        recent, past = window(records, t), window(records, t + 20)
        if not (enough(recent) and enough(past)):
            continue
        used = {r.study for r in recent + past}
        older, latest = estimate(past, train), estimate(recent, train)
        for h in HORIZONS:
            start = t - h - 10
            if start < MIN_TARGET_AGE:
                continue
            prediction = predict(older, latest, t - h)
            for direct in (False, True):
                rows = [r for r in window(records, start)
                        if (r.plate == PLATE) == direct and r.study not in used]
                if enough(rows):
                    results.append(Score(t, h, direct, prediction, estimate(rows, score), tuple(rows)))
    return results


def compare_cluster(records: list[Record], circuit: Circuit):
    coeval = [r for r in records if r.low <= 187 and r.high >= 179]
    local = [r for r in coeval if r.plate == PLATE]
    other = [r for r in coeval if r.plate != PLATE]
    cases = [('all', local, other)]
    cases.append(('Australia alone', local, [r for r in other if r.plate == 801]))
    for p in sorted({r.plate for r in other}):
        cases.append((f'omit plate {p}', local, [r for r in other if r.plate != p]))
    for study in sorted({r.study for r in local}):
        cases.append((f'omit {study}', [r for r in local if r.study != study], other))
    for label, a, b in cases:
        direct, proxy = estimate(a, circuit), estimate(b, circuit)
        sep = math.degrees(angle(direct.pole, proxy.pole))
        x, y = marker_latitude(direct.pole), marker_latitude(proxy.pole)
        print(f'{label}: n={direct.studies}/{proxy.studies}, pole gap {sep:.2f}, '
              f'direct {x:.2f}, proxy {y:.2f}, delta {y-x:+.2f}')


def report(scores: list[Score], detail: bool):
    if detail:
        print('origin h target-type studies mean-age latitude | predictions P V D | errors P V D')
        for s in scores:
            y = s.target
            print(s.origin, s.horizon, 'direct' if s.direct else 'proxy', y.studies,
                  f'{y.age:.2f} {marker_latitude(y.pole):.2f}', s.prediction, s.errors)
    for h in HORIZONS:
        rows = [s for s in scores if s.horizon == h and not s.direct]
        if not rows:
            continue
        errors = np.array([s.errors for s in rows])
        print(f'h={h} n={len(rows)} proxy MAE P V D', errors.mean(axis=0))
        if detail and len(rows) > 1:
            dropped = (errors.sum(axis=0) - errors) / (len(rows) - 1)
            diffs = dropped[:, 2:] - dropped[:, :2]
            print('  leave-one-origin-out D minus (P,V) min/max', diffs.min(axis=0), diffs.max(axis=0))


def direct_sensitivity(scores: list[Score]):
    """Post hoc: treat each Table S2 direct row as a possible target in turn."""
    for s in scores:
        if s.direct:
            errors = []
            for r in s.target_rows:
                lat = marker_latitude(r.pole)
                errors.append(abs(s.prediction - lat))
                print(f'row {r.row} latitude {lat:.2f} h={s.horizon} errors P V D', errors[-1])
            print('Mean individual row errors P V D', np.mean(errors, axis=0))


def main():
    from .transfer import VaesCircuit

    records = development_records()
    common = [r for r in records if r.plate != 707]
    aligned = [r for r in common if r.plate not in (290, 291)]
    core = [r for r in records if r.plate in CORE]
    circuits = {'vaes': VaesCircuit()}
    circuits.update({k: RelativeCircuit(v) for k, v in verify_inputs().items()})
    print('Development records, common, core:', len(records), len(common), len(core))
    np.set_printoptions(precision=2, floatmode='fixed')
    for label, rows in [('common', common), ('aligned', aligned), ('core', core), ('all', records)]:
        for name, circuit in circuits.items():
            if label == 'all' and name != 'vaes':
                continue
            print(label, name)
            compare_cluster(rows, circuit)
            scores = hindcast(rows, circuit, circuit)
            report(scores, True)
            if label == 'common':
                direct_sensitivity(scores)
    for source, train in circuits.items():
        for target, score in circuits.items():
            if source != target:
                print('common train:', source, 'score:', target)
                report(hindcast(common, train, score), False)


if __name__ == '__main__':
    main()
