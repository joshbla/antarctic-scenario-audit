"""Check predicted rates against station velocities across the Southeast Indian Ridge."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial.transform import Rotation

from .latitude_pilot import RAW, file_sha256, verify_inputs
from .opening import AU, knots, stage
from .transfer import unit_vector

ANTARCTIC = ('SYOG', 'MAW1', 'DAV1', 'CAS1', 'DUM1')
AUSTRALIAN = ('PERT', 'CEDU', 'ALIC', 'KARR', 'TOW2')
DIGEST = '0e3ac38650780a517b142c07bf21be9cda8c426b37c20940d6db693c7fe9a036'


@dataclass
class Site:
    point: np.ndarray
    velocity: np.ndarray  # mm/year in Cartesian coordinates, horizontal component


def sites(names=ANTARCTIC + AUSTRALIAN, min_years=20):
    path = RAW / 'midas.IGS14.txt'
    if file_sha256(path) != DIGEST:
        raise ValueError('Unexpected MIDAS release')
    selected = {}
    for line in path.read_text().splitlines():
        row = line.split()
        if not row or row[0] not in names:
            continue
        name = row[0]
        if name in selected or len(row) != 27 or float(row[4]) < min_years:
            raise ValueError(f'Check MIDAS record for {name}')
        lat, lon = map(float, row[24:26])
        point = unit_vector(lat, lon)
        east = unit_vector(0, lon+90)
        north = np.cross(point, east)
        selected[name] = Site(point, 1000*(float(row[8])*east + float(row[9])*north))
    if set(selected) != set(names):
        raise ValueError('Missing station')
    return selected


def observed(a, b):
    """Differentiate R acos(a·b) on a sphere. Sites move tangentially."""
    return -(a.velocity @ b.point + b.velocity @ a.point) / np.linalg.norm(np.cross(a.point, b.point))


def predicted(fixed, moving, origin, omega, horizon):
    endpoint = Rotation.from_rotvec(omega*horizon, degrees=True).apply(origin @ moving)
    normal = np.cross(fixed, endpoint)
    # 1 km/Myr = 1 mm/yr
    return 6371 * np.radians(omega) @ normal / np.linalg.norm(normal)


def rates(data, rotations, start, origin, scale=1.):
    omega = scale * stage(rotations[start], rotations[origin], start-origin)
    return np.array([[predicted(data[a].point, data[b].point, rotations[origin], omega, origin)
                      for b in AUSTRALIAN] for a in ANTARCTIC])


def main():
    data = sites()
    actual = np.array([[observed(data[a], data[b]) for b in AUSTRALIAN] for a in ANTARCTIC])
    print('Observed opening (mm/yr), rows', *ANTARCTIC, 'columns', *AUSTRALIAN)
    print(actual.round(2))
    print(f'Median {np.median(actual):.2f}')
    r = knots(verify_inputs()['matthews'], AU)
    for start, origin in [(38.1, 20.1), (33.5, 20.1), (43.8, 20.1), (20.1, 10.9)]:
        pred = rates(data, r, start, origin)
        error = abs(pred-actual)
        half = abs(rates(data, r, start, origin, .5)-actual)
        drops = [np.median(np.delete(error, i, axis=axis))
                 for axis in (0, 1) for i in range(error.shape[axis])]
        print(f'{start}→{origin} median rate {np.median(pred):.2f}, '
              f'median absolute errors full {np.median(error):.2f} half {np.median(half):.2f}, '
              f'max full {error.max():.2f}, deletion range {min(drops):.2f}–{max(drops):.2f}, '
              f'underpredictions {(pred<actual).sum()}')


if __name__ == '__main__':
    main()
