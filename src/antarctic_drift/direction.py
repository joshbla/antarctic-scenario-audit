"""Finite rotation errors needed to admit the modern marker direction."""

import numpy as np
from numpy.linalg import norm
from scipy.spatial.transform import Rotation

from .cohorts import RADIUS
from .latitude_pilot import RAW, angle, file_sha256
from .opening import AU, geodesy, knots
from .trenches import FILES


def velocity(omega):
    """Antarctic point relative to Australia today; rad/Myr to mm/yr."""
    return RADIUS * np.cross(AU.reference, omega)


TARGET = velocity(np.radians(geodesy(AU)))
T = TARGET / norm(TARGET)


def adjusted(old, recent):
    """Nearest forward stage for the target direction; reject zero or reversed projections."""
    q = Rotation.from_matrix(recent @ old.T).as_quat()
    q[:3] -= (q[:3] @ T) * T
    if norm(q) < 1e-12:
        raise ValueError('Indeterminate projection')
    projected = Rotation.from_quat(q)
    if velocity(projected.as_rotvec()) @ T <= 1e-12:
        raise ValueError('Projection does not attain positive speed')
    return projected


def stages():
    path = RAW / 'muller.rot'
    if file_sha256(path) != FILES[path.name]:
        raise ValueError('Unexpected Müller rotations')
    r = knots(path, AU)
    ages = sorted(a for a in r if 20.1 <= a <= 43.8)
    for i, start in enumerate(ages[1:]):
        for end in sorted({ages[0], ages[i]}):
            yield start, end, r[start], r[end]


def main():
    print('Target mm/yr', norm(TARGET))
    print('Ma start end | signed distance ° | projected speed mm/yr | weight | +10 Myr gap km')
    marker = AU.reference
    modern = Rotation.from_rotvec(-10*np.radians(geodesy(AU))).apply(marker)
    for start, end, old, recent in stages():
        q = Rotation.from_matrix(recent @ old.T).as_quat(canonical=True)
        delta = np.degrees(2*np.arcsin(q[:3] @ T))
        omega = adjusted(old, recent).as_rotvec() / (start-end)
        speed = norm(velocity(omega))
        weight = norm(TARGET) / speed
        point = Rotation.from_rotvec(-10*omega*weight).apply(marker)
        print(start, end, f'{delta:.5f} {speed:.2f} {weight:.3f} {RADIUS*angle(point, modern):.2f}')


if __name__ == '__main__':
    main()
