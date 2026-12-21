"""Retention of patches behind spreading ridges. See docs/models/retention.md."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache

import numpy as np
import pygplates as pg
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from . import cohorts as c
from .latitude_pilot import rotation_matrix

ORIGINS = (80, 60, 40, 20, 50)
MAIN = (80, 60, 40, 20)
HORIZONS = (5, 10, 15, 20)
POINTS = 12000
TOLERANCE = 20.
SPACING = 10.
STEPS = np.arange(0, 3001, 25)
BANDS = (0, 100, 250, 500, 1000, np.inf)
KINDS = {pg.FeatureType.gpml_mid_ocean_ridge: 'ridge',
         pg.FeatureType.gpml_subduction_zone: 'trench'}
RULES = ('inset', 'reach')


def grid(n=POINTS):
    """Near-uniform Fibonacci points as unit vectors."""
    i = np.arange(n) + .5
    z = 1 - 2 * i / n
    lon = np.pi * (1 + 5 ** .5) * i
    r = np.sqrt(1 - z * z)
    return np.column_stack([r * np.cos(lon), r * np.sin(lon), z])


def arc_km(u, v):
    return c.RADIUS * np.arctan2(np.linalg.norm(np.cross(u, v), axis=-1),
                                 np.sum(u * v, axis=-1))


def reach(points, edge, closing, horizon, chunk=400):
    """Effective inset (km) of each point after allowing for convergence.

    edge: unit vectors sampling the plate's boundary; closing: velocity (km/Myr)
    of the plate relative to its neighbour at each sample. For every pair, take
    the distance minus horizon times the closing speed along the direction from
    the point through the sample. Return the minimum over samples. With zero
    closing this is the plain distance to the boundary.
    """
    out = np.empty(len(points))
    for i in range(0, len(points), chunk):
        p = points[i:i + chunk, None, :]
        dot = np.sum(p * edge, axis=-1)
        away = dot[..., None] * edge - p
        norm = np.linalg.norm(away, axis=-1)
        speed = np.sum(away * closing, axis=-1) / np.where(norm > 0, norm, 1)
        out[i:i + chunk] = np.min(arc_km(p, edge) - horizon * np.maximum(0, speed), axis=1)
    return out


class Plates:
    """Resolved plates and rotations for one reconstruction."""

    def __init__(self, model, features):
        self.model, self.features = model, features

    @cache
    def partitioner(self, age):
        return pg.PlatePartitioner(self.features, self.model, age, anchor_plate_id=c.ANCHOR)

    def hosts(self, age, xyz):
        part = self.partitioner(age)
        out = np.full(len(xyz), -1)
        for k, p in enumerate(xyz):
            hit = part.partition_point(pg.PointOnSphere(p))
            if hit is not None:
                out[k] = hit.get_feature().get_reconstruction_plate_id()
        return out

    @cache
    def matrix(self, age, plate):
        rot = self.model.get_rotation(age, int(plate), use_identity_for_missing_plate_ids=False)
        return None if rot is None else rotation_matrix(rot)

    def stage(self, plate, start, end):
        a, b = self.matrix(start, plate), self.matrix(end, plate)
        return None if a is None or b is None else b @ a.T

    def velocity(self, plate, other, age, xyz):
        """Velocity (km/Myr) of plate relative to other over the Myr before age."""
        a, b = self.stage(plate, age + 1, age), self.stage(other, age + 1, age)
        if a is None or b is None:
            raise ValueError(f'Missing stage for {plate} or {other} at {age} Ma')
        return c.RADIUS * np.cross(Rotation.from_matrix(a @ b.T).as_rotvec(), xyz)


@dataclass
class Edge:
    xyz: np.ndarray
    kind: np.ndarray
    closing: np.ndarray


def boundaries(plates, age):
    """Densified boundary of each plate ID with kinds and closing velocities.

    A plate ID can own several polygons. Sub-segments shared only by polygons
    with one ID are internal and skipped. Segments without a distinct
    neighbour get zero closing velocity.
    """
    polygons, sections = [], []
    pg.resolve_topologies(plates.features, plates.model, polygons, age, sections,
                          anchor_plate_id=c.ANCHOR)
    parts = defaultdict(list)
    for section in sections:
        label = KINDS.get(section.get_feature().get_feature_type(), 'other')
        for sub in section.get_shared_sub_segments():
            sharing = sub.get_sharing_resolved_topologies()
            ids = sorted({t.get_feature().get_reconstruction_plate_id() for t in sharing})
            if len(ids) < 2 and len(sharing) > 1:
                continue
            points = []
            for arc in sub.get_resolved_geometry().get_segments():
                if not arc.is_zero_length():
                    n = max(2, int(np.ceil(c.RADIUS * arc.get_arc_length() / SPACING)) + 1)
                    points += [arc.get_arc_point(f).to_xyz() for f in np.linspace(0, 1, n)]
            if not points:
                continue
            points = np.array(points)
            for plate in ids:
                others = [i for i in ids if i != plate]
                closing = (plates.velocity(plate, others[0], age, points) if len(others) == 1
                           else np.zeros_like(points))
                parts[plate].append((points, [label] * len(points), closing))
    return {p: Edge(*(np.concatenate([np.asarray(x[k]) for x in v]) for k in range(3)))
            for p, v in parts.items()}


@dataclass
class Track:
    origin: int
    plate: np.ndarray
    start: np.ndarray
    # Effective insets (km) per rule and horizon, and the nearest boundary kind.
    insets: dict
    kind: np.ndarray
    # Displacement (km) from rigid motion with the origin plate at each horizon.
    offset: np.ndarray
    ended: np.ndarray

    def lost(self, h, tol=TOLERANCE):
        """Lost by horizon h: any checkpoint up to h beyond tol, or rotation ended."""
        j = HORIZONS.index(h)
        return self.ended[:, j] | (np.max(np.nan_to_num(self.offset[:, :j + 1]), axis=1) > tol)


def track(plates, edges, origin, panel, xyz=None):
    """Advect points 1 Myr at a time with their current host from origin forward."""
    xyz = grid() if xyz is None else xyz
    host = plates.hosts(origin, xyz)
    keep = np.isin(host, list(panel))
    start, plate = xyz[keep], host[keep]
    insets = {(r, h): np.zeros(len(start)) for r in RULES for h in HORIZONS}
    kind = np.empty(len(start), dtype=object)
    for p in np.unique(plate):
        m, e = plate == p, edges[p]
        kind[m] = e.kind[cKDTree(e.xyz).query(start[m])[1]]
        plain = reach(start[m], e.xyz, np.zeros_like(e.xyz), 0)
        for h in HORIZONS:
            insets['inset', h][m] = plain
            insets['reach', h][m] = reach(start[m], e.xyz, e.closing, h)
    now = start.copy()
    ended = np.zeros((len(start), len(HORIZONS)), dtype=bool)
    offset = np.full((len(start), len(HORIZONS)), np.nan)
    dead = np.zeros(len(start), dtype=bool)
    for step in range(1, max(HORIZONS) + 1):
        age = origin - step + 1
        current = plates.hosts(age, now)
        for p in np.unique(current):
            m = current == p
            rot = None if p < 0 else plates.stage(p, age, age - 1)
            if rot is None:
                dead |= m
            else:
                now[m] = now[m] @ rot.T
        now /= np.linalg.norm(now, axis=1, keepdims=True)
        if step in HORIZONS:
            j = HORIZONS.index(step)
            rigid = np.full_like(start, np.nan)
            for p in np.unique(plate):
                m = plate == p
                rot = plates.stage(p, origin, origin - step)
                if rot is None:
                    dead |= m
                else:
                    rigid[m] = start[m] @ rot.T
            offset[:, j] = arc_km(now, rigid)
            ended[:, j] = dead
    return Track(origin, plate, start, insets, kind, offset, ended)


def history(plates, origin, point, horizon=max(HORIZONS)):
    """Host changes (age, plate) for one point advected from origin."""
    now, out = np.array(point), []
    for age in range(origin, origin - horizon, -1):
        host, = plates.hosts(age, now[None])
        if not out or out[-1][1] != host:
            out.append((age, int(host)))
        motion = None if host < 0 else plates.stage(host, age, age - 1)
        if motion is None:
            break
        now = motion @ now
        now /= np.linalg.norm(now)
    return out


def rule(tracks, name, h, quantile=0., tol=TOLERANCE):
    """Smallest t on the grid beyond which at most the quantile of points is lost."""
    inset = np.concatenate([t.insets[name, h] for t in tracks])
    lost = np.concatenate([t.lost(h, tol) for t in tracks])
    for t in STEPS:
        beyond = inset > t
        if beyond.any() and lost[beyond].mean() <= quantile:
            return float(t)
    return None


def table(tracks, name, h, tol=TOLERANCE):
    """Per band of effective inset: points, lost points, distinct (origin, plate) losses."""
    rows = []
    for lo, hi in zip(BANDS, BANDS[1:]):
        n = lost = 0
        units = set()
        for t in tracks:
            x = t.insets[name, h]
            m = (x >= lo) & (x < hi)
            bad = t.lost(h, tol)[m]
            n += m.sum()
            lost += bad.sum()
            units |= {(t.origin, int(p)) for p in t.plate[m][bad]}
        rows.append((lo, hi, int(n), int(lost), len(units)))
    return rows


def survival(tracks, maps, name, t, h=20, tol=TOLERANCE):
    """Per pair class (ridge label kept at +20 or not): points, lost, lost beyond t."""
    out = defaultdict(lambda: [0, 0, 0, 0])
    for tr in tracks:
        past, end = maps[tr.origin], maps[tr.origin - 20]
        lost, beyond = tr.lost(h, tol), tr.insets[name, h] > t
        for pair in sorted(past.cohort()):
            row = out[pair in end.lengths]
            for p in pair:
                m = tr.plate == p
                row[0] += int(m.sum())
                row[1] += int(lost[m].sum())
                row[2] += int((m & beyond).sum())
                row[3] += int((m & beyond & lost).sum())
    return dict(out)


def main():
    model, features, _ = c.inputs()
    plates = Plates(model, features)
    maps = {t: c.snapshot(model, features, t) for t in range(0, 81, 10)}
    tracks = {}
    for origin in ORIGINS:
        panel = {p for pair in maps[origin].cohort() for p in pair}
        tracks[origin] = t = track(plates, boundaries(plates, origin), origin, panel)
        print(f'{origin} Ma: {len(t.plate)} points on {len(panel)} plates; '
              f'rotation ended {t.ended[:, -1].sum()}')
    dev = [tracks[o] for o in MAIN]

    for name in RULES:
        for tol in (5., TOLERANCE, 100.):
            print(f'{name}, tolerance {tol:.0f} km. horizon band: points lost (origin, plate)')
            for h in HORIZONS:
                print(f'  {h} Myr', *(f'{lo:.0f}-{hi:.0f}: {n} {k} {u};'
                                      for lo, hi, n, k, u in table(dev, name, h, tol)))
    print('t(H) km at 20 km tolerance for zero loss, ≤1%, ≤5% on the four main origins')
    for name in RULES:
        for h in HORIZONS:
            print(name, h, *(rule(dev, name, h, q) for q in (0., .01, .05)))
    print('Leave one origin out at 20 Myr: rule, held out, quantile, t, lost beyond t, beyond t')
    for name in RULES:
        for o in (*MAIN, 50):
            rest = [tracks[x] for x in MAIN if x != o]
            for q in (0., .01, .05):
                t = rule(rest, name, 20, q)
                beyond = tracks[o].insets[name, 20] > (np.inf if t is None else t)
                print(name, o, q, t, int(tracks[o].lost(20)[beyond].sum()), int(beyond.sum()))
    budget = 113 - TOLERANCE
    print(f'Footprint budget: lost/points beyond {budget:.0f} km by origin and horizon')
    for name in RULES:
        for h in HORIZONS:
            print(name, h, *(f'{t.origin}: {int(t.lost(h)[b].sum())}/{int(b.sum())}'
                             for t in tracks.values() for b in [t.insets[name, h] > budget]))
    print('Nearest boundary kind among points lost by 20 Myr:', Counter(
        k for t in dev for k in t.kind[t.lost(20)]))
    print('Nearest boundary ridge within 500 km, reach >93 km: H, lost, retained candidates')
    for h in HORIZONS:
        candidates = [(t.kind == 'ridge') & (t.insets['inset', h] <= 500)
                      & (t.insets['reach', h] > budget) for t in dev]
        print(h, sum((t.lost(h) & m).sum() for t, m in zip(dev, candidates)),
              sum(m.sum() for m in candidates))
    print('Reach >93 km at +20: origin, ID, candidates, lost, losses south of 35°S in ID frame')
    for t in tracks.values():
        for p in (801, 802):
            keep = (t.plate == p) & (t.insets['reach', 20] > budget)
            lost = np.flatnonzero(keep & t.lost(20))
            rot = plates.stage(p, t.origin, 0)
            coords = [pg.PointOnSphere(rot @ t.start[k]).to_lat_lon() for k in lost]
            print(t.origin, p, keep.sum(), len(lost), sum(lat < -35 for lat, _ in coords))
            if p == 802:
                for k, point in zip(lost, coords):
                    print(' ', point, t.offset[k], history(plates, t.origin, t.start[k]))
    for name in RULES:
        print(f'Deepest lost points at 20 Myr by {name}: origin, plate, km, offsets, ended')
        for t in tracks.values():
            lost = np.flatnonzero(t.lost(20))
            for k in lost[np.argsort(-t.insets[name, 20][lost])][:3]:
                print(' ', t.origin, t.plate[k], round(t.insets[name, 20][k]),
                      t.offset[k].round(1), t.ended[k, -1], history(plates, t.origin, t.start[k]))
    for name in RULES:
        t = rule(dev, name, 20, .01)
        print(f'Ridge label at +20 -> points, lost, beyond {name} t={t}, lost beyond:',
              survival(dev, maps, name, t))


if __name__ == '__main__':
    main()
