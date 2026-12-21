"""Remove whole disks from the position test. See docs/research/limits.md."""

import numpy as np
from scipy.spatial.transform import Rotation

from . import footprint as f


def comparisons(disks, antarctic, australian, loss_km=0):
    """All remaining cross-plate pairs. Row numbers start at one on each side."""
    loss = loss_km / f.s.KM_PER_DEG
    return [(a, b, ra-loss, rb-loss)
            for i, (a, _, ra, _) in enumerate(disks, 1) if i in antarctic and ra > loss
            for j, (_, b, _, rb) in enumerate(disks, 1) if j in australian and rb > loss]


ALL = set(range(1, 18))
CENTRAL = set(range(2, 10))
SCREENS = {
    'all': (ALL, ALL),
    'omit Macquarie': (ALL, ALL - {1, 10, 11}),
    'also omit epicentre disk': (ALL, ALL - {1, 10, 11, 15, 16}),
    'omit West Antarctica': (ALL - {11, 12, 13}, ALL),
    'omit southeast Australia': (ALL, CENTRAL | {13, 17}),
    'central': (CENTRAL, CENTRAL),
}


def placement(fit, spin, shift=0):
    """Spin at the target, then displace it by a shortest rotation (degrees)."""
    pole = fit @ f.s.ANT
    u = np.cross(pole, [0, 0, 1])
    u /= np.linalg.norm(u)
    # One direction found by scanning tilt axes perpendicular to the target.
    axis = Rotation.from_rotvec(150 * pole, degrees=True).apply(u)
    tilt = Rotation.from_rotvec(shift * axis, degrees=True)
    turn = Rotation.from_rotvec(spin * f.s.ANT, degrees=True)
    return tilt.as_matrix() @ fit @ turn.as_matrix()


def clearance(rotation, pairs):
    """Least edge gap (degrees); negative for overlap."""
    return min(np.degrees(f.s.angle(rotation @ a, b)) - ra - rb for a, b, ra, rb in pairs)


def main():
    disks = list(f.disks(f.plate_maps(), f.LOCAL + f.DISTANT))
    _, _, ma, east, mb = f.closure.early_rotations('novon')
    for label, fit in [('full', mb.T @ ma), ('east', mb.T @ east)]:
        print(label, 'lower bounds in degrees, spin ±5, ±20, ±30, free')
        for name, sides in SCREENS.items():
            pairs = comparisons(disks, *sides)
            print(name, *(f'{f.exclusion(fit, pairs, extent=e):.4f}' for e in (5, 20, 30, 180)))
        print('spin, marker shift, minimum clearance in degrees')
        for name, spin, shift in [('omit West Antarctica', 90, 0),
                                  ('omit southeast Australia', 50, 0),
                                  ('central', -30, 0), ('central', -12, 1.8)]:
            pairs = comparisons(disks, *SCREENS[name])
            print(name, spin, shift, f'{clearance(placement(fit, spin, shift), pairs):.4f}')
        print('edge loss per side (km), bounds ±5, ±20, clearance at -12 (km)')
        for loss in (0, 50, 90, 100, 150):
            pairs = comparisons(disks, CENTRAL, CENTRAL, loss)
            bounds = [f.exclusion(fit, pairs, extent=e) for e in (5, 20)]
            gap = clearance(placement(fit, -12), pairs)
            print(loss, *(f'{v*f.s.KM_PER_DEG:.1f}' for v in (*bounds, gap)))


if __name__ == '__main__':
    main()
