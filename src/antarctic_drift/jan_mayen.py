"""Compare a static Jan Mayen rotation with transport by its 40 Ma host."""

import pygplates as pg

from . import cohorts as c


def host(polygons, point):
    plate, = [p for p in polygons if p.get_resolved_boundary().is_point_in_polygon(point)]
    depth = pg.GeometryOnSphere.distance(point, plate.get_resolved_boundary(), geometry_is_solid=False)
    return plate.get_feature().get_reconstruction_plate_id(), c.RADIUS * depth


def comparison():
    model, features, static = c.inputs()
    point = pg.PointOnSphere(69.7, -9)
    block, = [f.get_reconstruction_plate_id() for f in static for g in f.get_geometries()
              if isinstance(g, pg.PolygonOnSphere) and g.is_point_in_polygon(point)]
    if block != 907:
        raise ValueError('Expected the Jan Mayen static polygon')
    origin = c.orientation(model, 40, block) * point
    fixed = c.orientation(model, 40, 102).get_inverse() * origin
    for age in (40, 35, 30, 25, 20):
        polygons = []
        pg.resolve_topologies(features, model, polygons, age, anchor_plate_id=c.ANCHOR)
        jan = c.orientation(model, age, block) * point
        greenland = c.orientation(model, age, 102) * fixed
        yield (age, *host(polygons, jan), *host(polygons, greenland),
               c.RADIUS * pg.GeometryOnSphere.distance(jan, greenland))


if __name__ == '__main__':
    print('Ma, Jan Mayen host/depth, Greenland transport host/depth, separation (km)')
    for age, j, dj, g, dg, delta in comparison():
        print(age, j, f'{dj:.1f}', g, f'{dg:.1f}', f'{delta:.1f}')
