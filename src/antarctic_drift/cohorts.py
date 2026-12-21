"""Measure changes in past spreading systems. See docs/models/cohorts.md."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import cache
from itertools import product

import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation

from .latitude_pilot import RAW, SOURCES, angle, file_sha256, rotation_matrix


FILES = (
    SOURCES['matthews'],
    ('matthews.gpmlz', '829fe8e52b195dba960e4c2ba85c13002386f5b14dfebe741298ed58464b38be'),
    ('matthews-static.gpmlz', 'e5c814c9ef0a6e08f065594cdf542e5cb5c5d56728e154118aee32f9c7cfcd42'),
)
ANCHOR = 701
RADIUS = 6371
ORIGINS = (80, 60, 40, 20, 50)
MARKERS = {
    101: ((55, -85), (55, -65)), 102: ((72, -42), (65, -45)),
    201: ((-15, -50), (-25, -60)), 301: ((55, 30), (62, 25)),
    304: ((40, -4), (38, -6)), 501: ((20, 78), (15, 77)),
    701: ((-15, 20), (-25, 25)), 801: ((-25, 135), (-30, 145)),
    802: ((-80, 90), (-75, 110)), 804: ((-78, -120), (-79, -135)),
    833: ((-34, 162), (-35, 161)),
}


def inputs():
    for name, digest in FILES:
        if file_sha256(RAW / name) != digest:
            raise ValueError(f'Unexpected checksum: {name}')
    rotations, boundaries, static = (str(RAW / name) for name, _ in FILES)
    return (pg.RotationModel(rotations, default_anchor_plate_id=ANCHOR),
            pg.FeatureCollection(boundaries), pg.FeatureCollection(static))


def orientation(model, age, plate):
    rot = model.get_rotation(age, plate, use_identity_for_missing_plate_ids=False)
    if rot is None:
        raise ValueError(f'Missing rotation for {plate} at {age} Ma')
    return rot


def opening_length(line, omega):
    """Kilometres passing the rate and obliquity cuts; omega left wrt right, rad/Myr."""
    arcs = [a for a in line.get_segments() if not a.is_zero_length()]
    if not arcs:
        return 0.
    points = [a.get_arc_point(.5).to_xyz() for a in arcs]
    normals = [a.get_rotation_axis() for a in arcs]
    velocity = RADIUS * np.cross(omega, points)
    normal = np.sum(velocity * normals, axis=1)
    keep = (normal >= 5) & (normal >= .5 * np.linalg.norm(velocity, axis=1))
    return RADIUS * sum(a.get_arc_length() for a, ok in zip(arcs, keep) if ok)


@dataclass
class Snapshot:
    lengths: dict[tuple[int, int], float | None]
    unmatched: float
    hosts: dict[int, int]

    def cohort(self, minimum=500):
        return {pair for pair, length in self.lengths.items()
                if length is not None and length >= minimum}


def positions(model, age, plate):
    rot = orientation(model, age, plate)
    return [rot * pg.PointOnSphere(p) for p in MARKERS[plate]]


def verify_markers(model, static):
    polygons = [(f.get_reconstruction_plate_id(), g) for f in static
                for g in f.get_geometries() if isinstance(g, pg.PolygonOnSphere)]
    for plate, points in MARKERS.items():
        # The Baltica static polygon follows Eurasia for this experiment.
        expected = 302 if plate == 301 else plate
        for point in points:
            if [i for i, g in polygons if g.is_point_in_polygon(point)] != [expected]:
                raise ValueError(f'Unexpected static plate at {point}')
    for age in range(0, 91, 10):
        a, b = (rotation_matrix(orientation(model, age, p)) for p in (301, 302))
        np.testing.assert_allclose(a, b, atol=1e-10)


def snapshot(model, features, age):
    polygons, sections = [], []
    pg.resolve_topologies(features, model, polygons, age, sections, anchor_plate_id=ANCHOR)

    @cache
    def stage(plate):
        old = orientation(model, age + 1, plate)
        return rotation_matrix(orientation(model, age, plate) * old.get_inverse())

    lengths = defaultdict(float)
    unmatched = 0.
    for section in sections:
        if section.get_feature().get_feature_type() != pg.FeatureType.gpml_mid_ocean_ridge:
            continue
        for sub in section.get_shared_sub_segments():
            line = sub.get_resolved_geometry()
            ids = [t.get_feature().get_reconstruction_plate_id()
                   for t in sub.get_sharing_resolved_topologies()]
            flags = sub.get_sharing_resolved_topology_on_left_flags()
            if sorted(flags) != [False, True] or len(set(ids)) != 2:
                unmatched += RADIUS * line.get_arc_length()
                continue
            left, right = ids[flags.index(True)], ids[flags.index(False)]
            if age == 0 and 925 in ids:  # No Galapagos rotation in this archive.
                lengths[tuple(sorted(ids))] = None
                continue
            omega = Rotation.from_matrix(stage(left) @ stage(right).T).as_rotvec()
            lengths[tuple(sorted(ids))] += opening_length(line, omega)

    hosts = {}
    for plate in MARKERS:
        ids = [[t.get_feature().get_reconstruction_plate_id() for t in polygons
                if t.get_resolved_boundary().is_point_in_polygon(point)]
               for point in positions(model, age, plate)]
        if len(ids[0]) != 1 or ids[0] != ids[1]:
            raise ValueError(f'Ambiguous host at {age} Ma for {plate}: {ids}')
        hosts[plate] = ids[0][0]
    return Snapshot(dict(lengths), unmatched, hosts)


def changes(model, pair, origin):
    """Rows are successive 10 Myr changes, columns are the four marker pairs."""
    distances = []
    for age in (origin + 10, origin, origin - 10, origin - 20):
        points = [positions(model, age, p) for p in pair]
        distances.append([RADIUS * angle(a.to_xyz(), b.to_xyz()) for a, b in product(*points)])
    return np.diff(distances, axis=0)


def outcome(km):
    if km[0].min() <= 50:
        return 'excluded'
    if km[1:].min() > 50:
        return 'opening'
    if km[1:].max() < -50:
        return 'reversal'
    return 'mixed'


def panel(past, cut):
    return sorted(pair for pair in past.cohort(cut)
                  if all(i in MARKERS and past.hosts[i] == i for i in pair))


def main():
    model, features, static = inputs()
    verify_markers(model, static)
    maps = {t: snapshot(model, features, t) for t in range(0, 81, 10)}
    for age, snap in maps.items():
        print(f'{age} Ma: {snap.unmatched:.1f} km unmatched. Divergent km by ridge pair:')
        print(' '.join(f'{i}-{j}:{round(km) if km is not None else "NA"}'
                       for (i, j), km in sorted(snap.lengths.items())))

    for age in ORIGINS:
        past, mid, end = maps[age], maps[age - 10], maps[age - 20]
        print(f'{age} Ma: {len(past.lengths)} ridge pairs. Cut, entering, absent, still pass:')
        for cut in (250, 500, 1000):
            pairs = past.cohort(cut)
            print(cut, len(pairs), len(pairs - end.lengths.keys()), len(pairs & end.cohort(cut)))
        print('pair, km, same IDs at +10/+20, end hosts, host ridge, outcome, 10 Myr changes (km)')
        for pair in panel(past, 250):
            hosts = tuple(end.hosts[i] for i in pair)
            km = changes(model, pair, age)
            print(pair, round(past.lengths[pair]), pair in mid.lengths, pair in end.lengths, hosts,
                  tuple(sorted(hosts)) in end.lengths, outcome(km),
                  *(f'{row.min():.1f}..{row.max():.1f}' for row in km))

    for cut in (250, 500, 1000):
        print(cut, 'km, main origins, label at endpoint and outcome:', Counter(
            (pair in maps[age - 20].lengths, outcome(changes(model, pair, age)))
            for age in ORIGINS if age != 50 for pair in panel(maps[age], cut)))
    print('Iberia–Eurasia diagnostic: start Ma, 10 Myr changes in km')
    for age in range(90, 30, -10):
        print(age, changes(model, (301, 304), age)[1].round(1))


if __name__ == '__main__':
    main()
