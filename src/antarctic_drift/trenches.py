"""Trench proximity at forecast time. See docs/models/trenches.md."""

from dataclasses import dataclass
from functools import cache, lru_cache
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pygplates as pg
from openpyxl import load_workbook
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .cohorts import RADIUS, orientation
from .latitude_pilot import RAW, file_sha256, rotation_matrix


FILES = {
    'muller.rot': 'f9c168d68f181bb2ff6b4ca969629b99108d44b80a5dbe7624c68a61433551a7',
    'muller.gpmlz': 'f9285885224e0f6902c8c2e2e22908a90d37d17d61a5312294d28f935307dbe1',
    'muller-blocks.gpmlz': '0511222b700384969d35676885cad9390993dd1c7a6230d28c67eebdab6f4144',
}
CATALOGUE = RAW / 'SZIdatabase1.zip'
SZI_SHA = '128af3bf5d4a6b4d550171c108d06640ac52f4d5f13686a7f0d1b884ecf80f44'
# PPrec entries of the nine events in the database's boundary analysis.
PARENTS = {
    'Aleutian': (901, 918), 'Halmahera': (608,), 'Izu-Bonin-Mariana': (901, 609),
    'LesserAntilles': (201,), 'NewHebrides-NewBritain': (922, 801),
    'Philippine': (608,), 'SouthSandwich': (201,), 'Sunda-Java': (501,),
    'Tonga-Kermadec': (901, 801),
}
TRENCH = pg.FeatureType.gpml_subduction_zone
TYPES = (pg.FeatureType.gpml_mid_ocean_ridge, pg.FeatureType.gpml_transform)
TOLERANCE = 250


def inputs():
    for name, digest in FILES.items():
        if file_sha256(RAW / name) != digest:
            raise ValueError(f'Unexpected checksum: {name}')
    return (pg.RotationModel(str(RAW / 'muller.rot')),
            [pg.FeatureCollection(str(RAW / name))
             for name in ('muller.gpmlz', 'muller-blocks.gpmlz')])


def catalogue():
    if file_sha256(CATALOGUE) != SZI_SHA:
        raise ValueError('Unexpected SZI archive')
    with ZipFile(CATALOGUE) as archive:
        for name in sorted(archive.namelist()):
            if Path(name).parent.as_posix() != 'SZIdatabase1/SZI_Events/+xlsx_Format':
                continue
            if name.endswith('.xlsx'):
                book = load_workbook(BytesIO(archive.read(name)), read_only=True, data_only=True)
                yield Path(name).stem, {r[2]: r[4:6] for r in book.active.values if r[2]}
                book.close()


@dataclass
class Edge:
    kind: pg.FeatureType
    line: pg.PolylineOnSphere
    plates: tuple[int, int]  # left, right
    polarity: str | None

    def lower_plate(self):
        if self.kind == TRENCH and self.polarity in ('Left', 'Right'):
            return self.plates[1 if self.polarity == 'Left' else 0]
        return None


def resolve(model, features, age, *, polygons=None):
    sections = []
    pg.resolve_topologies(features, model, [] if polygons is None else polygons, age, sections)
    edges, omitted = [], 0.
    for section in sections:
        feature = section.get_feature()
        polarity = feature.get_enumeration(pg.PropertyName.gpml_subduction_polarity)
        for sub in section.get_shared_sub_segments():
            line = sub.get_resolved_geometry()
            ids = [t.get_feature().get_reconstruction_plate_id()
                   for t in sub.get_sharing_resolved_topologies()]
            flags = sub.get_sharing_resolved_topology_on_left_flags()
            if sorted(flags) != [False, True] or len(set(ids)) != 2:
                omitted += line.get_arc_length() * RADIUS
                continue
            plates = ids[flags.index(True)], ids[flags.index(False)]
            edges.append(Edge(feature.get_feature_type(), line, plates, polarity))
    return edges, omitted


def nearest(point, edges):
    def measure(edge):
        angle, _, site = pg.GeometryOnSphere.distance(point, edge.line, return_closest_positions=True)
        return angle * RADIUS, edge, site
    return min(map(measure, edges), key=lambda x: x[0])


def exposure(lines, trenches, step=4):
    """Total km; lower, midpoint and upper km flagged at each radius."""
    nodes = [p.to_xyz() for edge in trenches for p in edge.line.to_tessellated(step / RADIUS)]
    arcs = [arc for line in lines for arc in line.to_tessellated(step / RADIUS).get_segments()
            if not arc.is_zero_length()]
    lengths = np.array([a.get_arc_length() * RADIUS for a in arcs])
    points = [a.get_arc_point(.5).to_xyz() for a in arcs]
    chord, _ = cKDTree(nodes).query(points)
    km = 2 * RADIUS * np.arcsin(np.minimum(chord / 2, 1))
    # Each point lies within half an arc of its midpoint, each nearest trench
    # point within half a step of a node. Nodes are on the trench itself.
    return lengths.sum(), {
        radius: (lengths[km + lengths / 2 <= radius].sum(), lengths[km <= radius].sum(),
                 lengths[km - lengths / 2 - step / 2 <= radius].sum())
        for radius in (500, 1500)
    }


def report(lines, trenches):
    total, bounds = exposure(lines, trenches)
    return f'{total:.1f} km ' + ' '.join(
        f'{radius}: {mid:.1f} ({mid/total:.2%}, {low/total:.2%}..{high/total:.2%})'
        for radius, (low, mid, high) in bounds.items())


def survey(edges, parent=None):
    trenches = [e for e in edges if e.kind == TRENCH]
    for kind in TYPES:
        lines = [e.line for e in edges if e.kind == kind
                 and (parent is None or parent in e.plates)]
        if lines:
            print(parent, kind, report(lines, trenches))


def strike_slip(model, edges, age, parent=None):
    """Sensitivity: select by relative motion across each source arc, ignoring label."""
    @cache
    def stage(plate):
        old = orientation(model, age + 1, plate)
        return rotation_matrix(orientation(model, age, plate) * old.get_inverse())

    for edge in edges:
        if edge.kind not in TYPES or (parent is not None and parent not in edge.plates):
            continue
        if age == 0 and 925 in edge.plates:  # Missing Galapagos rotation.
            continue
        left, right = edge.plates
        omega = Rotation.from_matrix(stage(left) @ stage(right).T).as_rotvec()
        arcs = [a for a in edge.line.get_segments() if not a.is_zero_length()]
        if not arcs:
            continue
        velocity = RADIUS * np.cross(omega, [a.get_arc_point(.5).to_xyz() for a in arcs])
        normal = np.sum(velocity * [a.get_rotation_axis() for a in arcs], axis=1)
        speed = np.linalg.norm(velocity, axis=1)
        for arc, use in zip(arcs, (speed >= 5) & (abs(normal) < .5 * speed)):
            if use:
                yield pg.PolylineOnSphere([arc.get_start_point(), arc.get_end_point()])


def modern(edges):
    trenches = [e for e in edges if e.kind == TRENCH]
    survey(edges)
    survey(edges, 802)
    ridge, = [e for e in edges if set(e.plates) == {802, 801}]
    print('Australia–Antarctica minimum km', nearest(ridge.line, trenches)[0])
    # Sensitivity to counting a stretch of the Australia–Pacific plate boundary
    # near Puysegur, labelled unclassified here, as a trench.
    boundary, = [e for e in edges if set(e.plates) == {801, 901}
                 and e.kind == pg.FeatureType.gpml_unclassified_feature]
    for south in (-48, -50):
        segment = pg.PolylineOnSphere([p for p in boundary.line if p.to_lat_lon()[0] >= south])
        extra = Edge(TRENCH, segment, boundary.plates, None)
        print('Puysegur to', segment[0].to_lat_lon(), nearest(ridge.line, [extra])[0],
              report([ridge.line], [*trenches, extra]))
    for e in edges:
        if 802 in e.plates or (815 in e.plates and e.kind == TRENCH):
            print(e.plates, e.kind, e.polarity, 'lower', e.lower_plate(),
                  np.round(e.line[0].to_lat_lon(), 1), np.round(e.line[-1].to_lat_lon(), 1),
                  report([e.line], trenches) if e.kind in TYPES else round(e.line.get_arc_length() * RADIUS))


def locate(model, edges, point, appearance, origin, parent, registration):
    candidates = [e for e in edges if parent in e.plates]
    if not candidates:
        return 'parent absent'
    stage = orientation(model, origin, parent) * orientation(model, appearance, parent).get_inverse()
    past = stage * point
    trenches = [e for e in edges if e.kind == TRENCH]
    distance = nearest(past, trenches)[0]
    offset, edge, site = nearest(past, candidates)
    info = f'trench {distance:.1f}, boundary {offset:.1f} {edge.kind} {edge.plates}'
    if origin <= appearance:
        return info + ' contaminated'
    if max(offset, registration) > TOLERANCE or edge.kind not in TYPES:
        return info + ' unmatched'
    lines = [e.line for e in candidates if e.kind == edge.kind]
    return info + f' site to trench {nearest(site, trenches)[0]:.1f}; ' + report(lines, trenches)


def main():
    model, features = inputs()

    @lru_cache(maxsize=8)
    def snapshot(age):
        edges, omitted = resolve(model, features, age)
        print(f'{age} Ma: omitted {omitted:.1f} km')
        return edges

    modern(snapshot(0))
    events = dict(catalogue())
    for name, data in events.items():
        age, error = data['t']
        print(name, age, '+/-', error, data['type'][0], data['formerSetting'][0],
              'dSub', data['dSub'], 'Msub', data['Msub'][0])
        if name not in PARENTS:
            continue
        appearance = data['tApp'][0]
        # Sunda-Java gives coordinates as strings with uncertainty appended.
        point = pg.PointOnSphere(*(float(str(data[k][0]).split()[0]) for k in ('latRec', 'lonRec')))
        registration = nearest(point, [e for e in snapshot(appearance) if e.kind == TRENCH])[0]
        print(f'At model appearance {appearance} Ma: {registration:.1f} km from trench')
        for t in dict.fromkeys((age, age - error, age + error, appearance)):
            origin = t + 10
            edges = snapshot(origin)
            if t == age:
                survey(edges)
            for parent in PARENTS[name]:
                print(origin, parent, locate(model, edges, point, appearance, origin, parent, registration))

    for origin in sorted({0} | {events[name]['t'][0] + 10 for name in PARENTS}):
        edges = snapshot(origin)
        trenches = [e for e in edges if e.kind == TRENCH]
        for plate in [None, *{0: [802], 62: [901]}.get(origin, [])]:
            print('Strike-slip', origin, plate, report(strike_slip(model, edges, origin, plate), trenches))


if __name__ == '__main__':
    main()
