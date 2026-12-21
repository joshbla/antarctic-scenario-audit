"""40 Myr development comparison and synthetic controls. See docs/models/pole-noise.md."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .latitude_pilot import PLATE, unit_vector, verify_inputs
from .magnetic import MARKER, RelativeCircuit, development_records, hindcast, window
from .transfer import VaesCircuit


def normalize(x):
    length = np.linalg.norm(x, axis=-1, keepdims=True)
    if np.any(length < 1e-12):
        raise ValueError('Undefined direction')
    return x / length


def latitude(poles):
    return -np.degrees(np.arcsin(np.clip(poles @ MARKER, -1, 1)))


@dataclass
class Sample:
    age: float
    groups: dict[str, list[int]]

    @classmethod
    def build(cls, rows, index):
        groups = defaultdict(list)
        ages = defaultdict(list)
        for r in rows:
            groups[r.study].append(index[r.row])
            ages[r.study].append(r.age)
        return cls(float(np.mean([np.mean(a) for a in ages.values()])), dict(groups))

    def means(self, poles):
        # Leading axes: history, circuit. Average rows, then studies, on the sphere.
        studies = normalize(np.stack([poles[..., g, :].sum(axis=-2)
                                      for g in self.groups.values()], axis=-2))
        return normalize(studies.sum(axis=-2)), studies


def shrink(older, latest, sigma):
    def weight(sample, label):
        return float(label in sample.groups) / len(sample.groups)

    variance = sum((weight(latest, s) - weight(older, s))**2
                   for s in sorted(latest.groups.keys() | older.groups.keys()))
    return 1 / (1 + variance * (sigma / (0.35 * (older.age - latest.age)))**2)


@dataclass
class Trial:
    origin: int
    direct: bool
    older: Sample
    latest: Sample
    target: Sample

    def factors(self):
        dt = self.latest.age - (self.origin - 40)
        return np.array([0., 1., -20 * np.expm1(-dt / 20) / dt,
                         *(shrink(self.older, self.latest, s) for s in (5, 2.5, 10))])

    def forecast(self, poles):
        a, _ = self.older.means(poles)
        b, _ = self.latest.means(poles)
        dot = (a * b).sum(axis=-1, keepdims=True)
        tangent = dot * b - a
        sine = np.linalg.norm(tangent, axis=-1, keepdims=True)
        if np.any((sine < 1e-9) & (dot < 0)):
            raise ValueError('Antipodal training poles')
        tangent /= np.maximum(sine, 1e-12)
        dt = self.latest.age - (self.origin - 40)
        turn = np.arctan2(sine, dot) * dt / (self.older.age - self.latest.age) * self.factors()
        return latitude(np.cos(turn)[..., None] * b[..., None, :]
                        + np.sin(turn)[..., None] * tangent[..., None, :])

    def errors(self, poles, individual=False):
        prediction = self.forecast(poles)
        mean, studies = self.target.means(poles)
        if individual:
            return abs(prediction[..., None, :] - latitude(studies)[..., None]).mean(axis=-2)
        return abs(prediction - latitude(mean)[..., None])


def trials(records, circuit):
    index = {r.row: i for i, r in enumerate(records)}
    for s in hindcast(records, circuit, circuit):
        if s.horizon == 40:
            yield Trial(s.origin, s.direct, Sample.build(window(records, s.origin + 20), index),
                        Sample.build(window(records, s.origin), index), Sample.build(s.target_rows, index))


def transfers(records, circuits):
    return np.array([[np.eye(3) if r.plate == PLATE else c.matrix(r.plate, round(r.age))
                      for r in records] for c in circuits])


def observed(records, rotations, design):
    poles = np.einsum('crij,rj->cri', rotations, [r.pole for r in records])
    bins = {t.origin: t.latest for t in design}
    bins.update({t.origin + 20: t.older for t in design})
    squares, df = 0, 0
    for sample in bins.values():
        mean, studies = sample.means(poles)
        dots = (mean[:, None, :] * studies).sum(axis=-1)
        squares += (np.degrees(np.arccos(np.clip(dots, -1, 1)))**2).sum(axis=-1)
        df += len(sample.groups) - 1
    print('Scatter by circuit', np.sqrt(squares / (2 * df)), 'df', df)
    print('P V D S S(2.5) S(10); circuit order Vaes, Merdith, Matthews')
    for t in design:
        print(t.origin, 'direct' if t.direct else 'proxy', 'factors', t.factors())
        print('  pooled errors', t.errors(poles))
    scores = {}
    for direct in (True, False):
        for individual in (True, False):
            errors = np.stack([t.errors(poles, individual) for t in design if t.direct == direct])
            print('direct' if direct else 'proxy', 'individual' if individual else 'pooled',
                  'MAE', errors.mean(axis=0))
            scores[direct, individual] = errors.mean(axis=0)
    return scores[False, False][0]


def displacement_covariance(offsets):
    """Integrated stationary angular velocity along a great circle, in deg²."""
    def variance(dt):
        d = abs(dt)
        return 2 * 0.5**2 * 20 * (d + 20 * np.expm1(-d / 20))

    v = variance(offsets)
    return (v[:, None] + v - variance(offsets[:, None] - offsets)) / 2


class Generator:
    def __init__(self, records, shift=0):
        ages = np.array([r.age for r in records])
        self.offsets = 200 - ages
        self.studies = np.unique([r.study for r in records], return_inverse=True)[1]
        self.bins = np.unique((ages + shift) // 20, return_inverse=True)[1]
        values, vectors = np.linalg.eigh(displacement_covariance(self.offsets))
        if values.min() < -1e-8:
            raise ValueError('Invalid displacement covariance')
        # Symmetric square root is invariant to eigenvector signs and ordering.
        self.root = (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.T

    def draw(self, rng, count, speed, sigma, shared):
        anchor = unit_vector(-60, 240)
        east = unit_vector(0, 330)
        bearing = rng.uniform(0, 2*np.pi, (count, 1, 1))
        motion = np.cos(bearing)*east + np.sin(bearing)*np.cross(anchor, east)
        if speed is None:
            angles = rng.standard_normal((count, len(self.offsets))) @ self.root.T
        else:
            angles = self.offsets * speed
        phase = np.radians(angles)[..., None]
        true = np.cos(phase)*anchor + np.sin(phase)*motion
        along = -np.sin(phase)*anchor + np.cos(phase)*motion

        def noise(labels):
            return rng.standard_normal((count, labels.max()+1, 2))[:, labels, :]

        errors = np.radians(sigma * noise(self.studies) + shared * noise(self.bins))
        radius = np.linalg.norm(errors, axis=-1, keepdims=True)
        tangent = errors[..., :1]*along + errors[..., 1:]*np.cross(anchor, motion)
        return np.cos(radius)*true + np.sinc(radius / np.pi)*tangent


def screens(errors, reference):
    # Axes: history, circuit, origin, model. Strictly ahead after each deletion.
    margins = errors[..., :2] - errors[..., 2:3]
    summed = margins.sum(axis=2, keepdims=True)
    passes = (margins.mean(axis=2) >= 1).all(axis=(1, 2))
    passes &= (summed > margins).all(axis=(1, 2, 3))
    vaes = errors[:, 0].mean(axis=1)
    matches = (vaes[:, :2] - vaes[:, 2:3] >= reference[:2] - reference[2]).all(axis=1)
    return passes, passes & matches & (vaes[:, 0] >= reference[0])


def simulate(records, rotations, design, reference):
    # One source history for all circuits. Invert Vaes, then transfer.
    relative = rotations @ rotations[0].swapaxes(-1, -2)
    generators = {shift: Generator(records, shift) for shift in (0, 10)}
    rng = np.random.default_rng(802)
    print('speed (None = finite memory), study SD, shared SD, shift, passes, matches, '
          'D beats S by circuit, Vaes mean errors, Vaes D vs S win rate by origin')
    scenarios = [(v, 5, 0) for v in (0, 0.25, 0.8)]
    for speed in (0.5, None):
        scenarios.extend((speed, s, 0) for s in (0, 2.5, 5, 10))
        scenarios.extend((speed, 5, s) for s in (5, 10))
    cases = [(*case, 0) for case in scenarios] + [(0.5, 5, 5, 10), (None, 5, 5, 10)]
    for speed, sigma, shared, shift in cases:
        batches = []
        for _ in range(20):
            noisy = generators[shift].draw(rng, 200, speed, sigma, shared)
            poles = np.einsum('crij,brj->bcri', relative, noisy)
            batches.append(np.stack([t.errors(poles) for t in design if not t.direct], axis=2))
        errors = np.concatenate(batches)
        passes, matches = screens(errors, reference)
        mae = errors.mean(axis=2)
        print(speed, sigma, shared, shift, passes.sum(), matches.sum(),
              (mae[..., 2] < mae[..., 3]).mean(axis=0), mae[:, 0].mean(axis=0),
              (errors[:, 0, :, 2] < errors[:, 0, :, 3]).mean(axis=0))


def main():
    np.set_printoptions(precision=4, linewidth=120)
    circuits = [VaesCircuit(), *(RelativeCircuit(p) for p in verify_inputs().values())]
    common = [r for r in development_records() if r.plate != 707]
    print('Aligned')
    aligned = [r for r in common if r.plate not in (290, 291)]
    observed(aligned, transfers(aligned, circuits), list(trials(aligned, circuits[0])))
    print('Common')
    design = list(trials(common, circuits[0]))
    rotations = transfers(common, circuits)
    reference = observed(common, rotations, design)
    simulate(common, rotations, design, reference)


if __name__ == '__main__':
    main()
