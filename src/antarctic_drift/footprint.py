"""Position exclusions for rigid parts of two plates. See docs/models/footprint.md."""

import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation

from . import closure, scenarios as s

# Antarctic and Australian disk centres, (latitude, east longitude). A finite
# witness selected on the Novopangea fit. The first ten span the local spins.
LOCAL = [
    (-62, 135, -56, 150), (-52, 137, -43, 135),
    (-51.5, 138, -43, 132), (-51.75, 124.5, -48.5, 115.25),
    (-51.25, 125, -48.5, 115.25), (-50.5, 124.25, -44.75, 112.75),
    (-51.5, 137.75, -41, 122), (-54, 134.25, -44.25, 112.75),
    (-51.5, 138, -44.25, 109), (-61, 138, -55, 152),
]
DISTANT = [
    (-71, 204, -55, 152), (-67, 255, -47, 150), (-63, 252, -41, 110),
    (-63, 6, -47, 150), (-53, 45, -47, 152), (-51, 81, -47, 152),
    (-49, 72, -41, 108),
]


def bird_outlines():
    path = s.RAW / 'PB2002_plates.dig.txt'
    if s.file_sha256(path) != 'ff7e25dbf29658d4330b38e95e876533c5cdfd292ef71fa806e2340edfa3abc0':
        raise ValueError('Unexpected PB2002 plate outlines')
    segments = path.read_text().split('*** end of line segment ***')
    for code in ('AN', 'AU'):
        rows, = [seg.strip().splitlines()[1:] for seg in segments if seg.strip().startswith(code+'\n')]
        points = [tuple(map(float, row.split(',')[::-1])) for row in rows]
        yield pg.PolygonOnSphere(points)


def plate_maps():
    return zip(closure.plates(), bird_outlines(), strict=True)


def depth(center, polygons):
    """Radius (degrees) of an open disk inside every outline of this plate."""
    point = pg.PointOnSphere(center)
    if not all(poly.is_point_in_polygon(point) for poly in polygons):
        return 0.
    return np.degrees(min(pg.GeometryOnSphere.distance(point, poly, geometry_is_solid=False)
                          for poly in polygons))


def disks(maps, pairs):
    ant, aus = maps
    for lat, lon, other_lat, other_lon in pairs:
        a, b = s.unit_vector(lat, lon), s.unit_vector(other_lat, other_lon)
        yield a, b, min(8., depth(a, ant)), min(8., depth(b, aus))


def exclusion(rotation, pairs, *, extent=180, per_degree=100, marker=s.ANT):
    """Lower bound (degrees) on marker displacement from rotation @ marker.

    Restrict the residual spin to ±extent after shortest alignment of the
    marker. Subtract half the mesh interval to cover spins between nodes.
    """
    spins = np.arange(-extent * per_degree, extent * per_degree + 1) / per_degree
    turns = Rotation.from_rotvec(spins[:, None] * marker, degrees=True)
    margin = np.full(len(spins), -np.inf)
    for a, b, ra, rb in pairs:
        if min(ra, rb) <= 0:
            raise ValueError('Disk outside the common footprint')
        # Undo the fitted rotation on the Australian centre for this comparison.
        chord = np.linalg.norm(turns.apply(a) - rotation.T @ b, axis=1)
        distance = np.degrees(2 * np.arcsin(np.minimum(1., chord / 2)))
        margin = np.maximum(margin, ra + rb - distance)
    return max(0., margin.min() - .5 / per_degree)


def main():
    maps = tuple(plate_maps())
    pairs = list(disks(maps, LOCAL + DISTANT))
    for centers, (_, _, ra, rb) in zip(LOCAL + DISTANT, pairs):
        print(f'{centers}: {ra:.4f}° {rb:.4f}°')
    print(f'present {exclusion(np.eye(3), pairs):.4f}°')
    for scenario in ('novon', 'pun'):
        _, _, ma, east, mb = closure.early_rotations(scenario)
        for name, rotation in [('full', mb.T @ ma), ('east', mb.T @ east)]:
            point = s.vector_to_latlon(rotation @ s.ANT)
            radius = exclusion(rotation, pairs)
            local = exclusion(rotation, pairs[:len(LOCAL)], extent=30)
            print(f'{scenario} {name} {point}: {radius:.4f}° ({radius*s.KM_PER_DEG:.1f} km); '
                  f'local ±30° {local:.4f}°')


if __name__ == '__main__':
    main()
