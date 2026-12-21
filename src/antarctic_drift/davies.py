"""Read the first stages of the original GPlates scenarios, anchored at their present."""

import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation

from . import clock, scenarios, stations
from .latitude_pilot import RAW, file_sha256, rotation_matrix
from .opening import AU, geodesy

FILES = {
    '1_Pangea_Ultima.rot': '2341f9d5010c635c670a7969a2fbc2607b7d2a2c4a510528ce5be2ee4fa14460',
    '2_Novopangea.rot': '8cea95e52e76967687a9c6ea16a65d48840bd90ba044dd9e5b7a7d18ac10d0b2',
    '3_Aurica.rot': '46b1211c9190e938be7e443aa9b14060cdd11bc3642e2d13742a1d14cad446b0',
    '4_Amasia.rot': '206fdfe41d15700db532860e480fa663a32eff350ef9cf03d628e10e4b244a05',
}


def model(name):
    path = RAW / 'davies-check' / name
    if file_sha256(path) != FILES[name]:
        raise ValueError(f'Unexpected Davies file: {name}')
    return pg.RotationModel(str(path))


def stages(rotations, elapsed):
    """Active rotations of today's 802 and 801 points, in that order."""
    if not 0 <= elapsed <= 25:
        raise ValueError('Only the first interval is tested')
    return tuple(Rotation.from_matrix(rotation_matrix(rotations.get_rotation(
        300-elapsed, plate, 300, anchor_plate_id=0, use_identity_for_missing_plate_ids=False)))
        for plate in (802, 801))


def initial(rotations):
    ant, aus = stages(rotations, 25)
    return (aus.as_rotvec(degrees=True) - ant.as_rotvec(degrees=True)) / 25


def opening(data, velocity):
    return np.array([stations.predicted(data[i].point, data[j].point, np.eye(3), velocity, 0)
                     for i in stations.ANTARCTIC for j in stations.AUSTRALIAN])


def main():
    data = stations.sites()
    actual = np.array([stations.observed(data[i], data[j])
                       for i in stations.ANTARCTIC for j in stations.AUSTRALIAN])
    for name in [*FILES, 'NUVEL-1A']:
        if name in FILES:
            rotations = model(name)
            velocity = initial(rotations)
            for t in (1, 20, 25):
                ant, aus = stages(rotations, t)
                q = ant.inv()*aus
                change = scenarios.separation_change(ant.as_matrix(), aus.as_matrix())
                gaps = [clock.errors(q, w, [t])[0, 0] for w in (clock.NUVEL1A, geodesy(AU))]
                print(name, t, 'Myr: separation change (deg), marker error vs NUVEL-1A and PMM (km)',
                      np.round([change, *(np.array(gaps)*scenarios.KM_PER_DEG)], 4))
        else:
            velocity = clock.NUVEL1A
        rates = opening(data, velocity)
        print(name, 'initial vector (deg/Myr)', velocity, 'median rate, median absolute error, '
              'observed minus predicted range (mm/yr)',
              np.round([np.median(rates), np.median(abs(actual-rates)), min(actual-rates), max(actual-rates)], 3))


if __name__ == '__main__':
    main()
