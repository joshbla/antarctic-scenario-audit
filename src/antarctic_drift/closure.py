"""Basin shortening implied by the early scenario maps. See docs/models/closure.md."""

import numpy as np
import pygplates as pg
from scipy.spatial import KDTree
from scipy.spatial.transform import Rotation

from . import scenarios as s
from . import trenches
from .latitude_pilot import angle
from .transfer import vector_to_latlon

NEAR = np.sin(np.radians(.3))
# Southern Australian margin facing the Southeast Indian Ridge.
SOUTH = (-31, 114, 147)


def plane(a=s.ANT, b=s.AUS):
    n = np.cross(a, b)
    return n / np.linalg.norm(n)


def crossing(ant, aus):
    """Coast points where the marker great circle leaves Antarctica and reaches Australia."""
    n, span = plane(), angle(s.ANT, s.AUS)

    def on_arc(coast):
        keep = np.abs(coast @ n) < NEAR
        keep &= [angle(s.ANT, c) < span and angle(s.AUS, c) < span for c in coast]
        return coast[keep]

    a, b = on_arc(ant.coast), on_arc(aus.coast)
    a = a[np.argmin([angle(c, s.AUS) for c in a])]
    b = b[np.argmin([angle(c, s.ANT) for c in b])]
    return a / np.linalg.norm(a), b / np.linalg.norm(b)


def width_change(ma, mb, a, b):
    """Degrees; ma moves the Antarctic point, mb the Australian one."""
    return np.degrees(angle(ma @ a, mb @ b) - angle(a, b))


def margin_pairs(ant, aus):
    """Each southern Australian coast sample with its nearest Antarctic coast sample today."""
    lat, lon = np.array([vector_to_latlon(c / np.linalg.norm(c)) for c in aus.coast]).T
    keep = (lat < SOUTH[0]) & (lon > SOUTH[1]) & (lon < SOUTH[2])
    b = aus.coast[keep] / np.linalg.norm(aus.coast[keep], axis=1)[:, None]
    a = ant.coast[KDTree(ant.coast).query(b)[1]]
    return a / np.linalg.norm(a, axis=1)[:, None], b, lon[keep]


def plates():
    model, features = trenches.inputs()
    polygons = []
    pg.resolve_topologies(features, model, polygons, 0)
    for plate in (802, 801):
        polygon, = [t.get_resolved_boundary() for t in polygons
                    if t.get_feature().get_reconstruction_plate_id() == plate]
        yield polygon


def overlap(ant, aus, relative):
    """Find an inscribed disk common to both projected plates in Antarctic coordinates."""
    radius = 0.
    centers = None
    for lat in np.arange(-64, -35, .25):
        for lon in np.arange(114, 147, .25):
            a = pg.PointOnSphere(lat, lon)
            if not ant.is_point_in_polygon(a):
                continue
            b = pg.PointOnSphere(relative.T @ a.to_xyz())
            if not aus.is_point_in_polygon(b):
                continue
            r = min(pg.GeometryOnSphere.distance(p, c, geometry_is_solid=False)
                    for p, c in ((ant, a), (aus, b)))
            if r > radius:
                radius, centers = r, (a.to_lat_lon(), b.to_lat_lon())
    return np.degrees(radius), centers


def early_rotations(scenario):
    with s.grids() as archive:
        zero = s.components(s.water(archive, scenario, 0))
        ant, aus = s.outline(zero, 12), s.outline(zero, 7.7)
        parts = s.components(s.water(archive, scenario, 20))
        target = s.outline(parts, 12)
        ma, _ = s.register(ant, target)
        east = s.refine(ant.coast[ant.coast[:, 1] > 0], KDTree(target.coast), ma)
        mb, _ = s.register(aus, s.outline(parts, 7.7))
    return ant, aus, ma, east, mb


def report(scenario, polygons):
    ant, aus, ma, east, mb = early_rotations(scenario)
    a, b = crossing(ant, aus)
    lines = [scenario,
             f'crossing ANT {vector_to_latlon(a)} AUS {vector_to_latlon(b)} '
             f'width {np.degrees(angle(a, b)):.2f}°',
             f'marker Δ {s.separation_change(ma, mb):.2f}° crossing Δ {width_change(ma, mb, a, b):.2f}°']
    pa, pb, lon = margin_pairs(ant, aus)
    d = np.array([width_change(ma, mb, x, y) for x, y in zip(pa, pb)])
    km = d * s.KM_PER_DEG
    lines.append(f'margin pairs shortened {np.sum(d < 0)} of {len(d)} '
                 f'range {km.min():.0f} to {km.max():.0f} km median {np.median(km):.0f} km')
    for lo in range(114, 147, 6):
        sel = (lon >= lo) & (lon < lo+6)
        if sel.any():
            lines.append(f'  {lo}–{min(lo+6,147)}E n {sel.sum()} median {np.median(km[sel]):.0f} km')
    for label, rotation in [('full', ma), ('east', east)]:
        radius, centers = overlap(*polygons, rotation.T @ mb)
        lines.append(f'{label}: disk radius {radius:.3f}° ({radius*s.KM_PER_DEG:.1f} km), centers {centers}')
    relative = ma.T @ mb
    rotvec = Rotation.from_matrix(relative).as_rotvec(degrees=True)
    pole = vector_to_latlon(rotvec / np.linalg.norm(rotvec))
    lines.append(f'relative AUS in ANT pole {pole[0]:.1f} {pole[1]:.1f}E {np.linalg.norm(rotvec):.2f}°')
    for years in (0, 5, 10, 15):
        g = s.geodetic(years)
        before = np.array([width_change(np.eye(3), g, x, y) for x, y in zip(pa, pb)])
        need = (before - d) * s.KM_PER_DEG
        rate = need / (10 * (20 - years))
        lines.append(f'geodetic {years} Myr: distance decrease median {np.median(need):.0f} km, '
                     f'min {need.min():.0f}, mean rate {np.median(rate):.1f} cm/yr '
                     f'(max {rate.max():.1f})')
    return '\n'.join(lines)


def main():
    polygons = tuple(plates())
    for scenario in ('novon', 'pun'):
        print(report(scenario, polygons))


if __name__ == '__main__':
    main()
