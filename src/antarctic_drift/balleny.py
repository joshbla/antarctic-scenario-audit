"""Audit the archived Balleny constraints on post-C8o motion."""

import io
import zipfile
from collections import Counter

import numpy as np
from scipy.spatial.distance import cdist

from . import hellinger as h

ARCHIVE = '157a4817c9670307558cda480b31bfe3075973131da6b58fd3c3bc7a7faf1454'
GMT = {
    'cande04.gmt': 'f447fa4645859863d156d746f9271823cfd9540ed6b1f282d22f5381e68153e2',
    'granot18.gmt': '693334071d471cd423aa2ea57009571e9326648a334631e47263cb55312d3682',
}


def inputs():
    with zipfile.ZipFile(h.verify_archive(h.RAW / 'granot18.zip', ARCHIVE)) as z:
        def read(chron):
            member, = [n for n in z.namelist() if f'.{chron}.' in n and n.endswith('.pick')]
            return np.loadtxt(io.BytesIO(z.read(member)), usecols=range(5))
        rows = read('8o')
        return rows[rows[:, 1] <= 16], rows[rows[:, 1] == 17], read('3ay')


def catalogue(name):
    lines = h.verify_archive(h.RAW / name, GMT[name]).read_text().splitlines()
    counts = Counter()
    points = []
    for i, line in enumerate(lines):
        if line.startswith('# @D'):
            chron, edge = line[4:].split('|')[:2]
            counts[chron+edge] += 1
            if chron+edge == 'C8n.2no':
                points.append(list(map(float, lines[i+1].split()))[::-1])
    return counts, h._latlon_to_xyz(*np.array(points).T)


def overlap(west, catalogue_xyz):
    magnetic = west[west[:, 4] == 4]
    xyz = h._latlon_to_xyz(*magnetic[:, 2:4].T)
    return cdist(xyz, catalogue_xyz).min(axis=1) * 6371


def offsets(corridor, rotation):
    """Absolute distances to the great circle fitted only to the southern picks."""
    xyz = h._latlon_to_xyz(*corridor[:, 2:4].T)
    normal = np.linalg.svd(xyz[corridor[:, 0] == 3], full_matrices=False)[2][-1]
    north = rotation.apply(xyz[corridor[:, 0] == 1])
    return 6371 * np.arcsin(abs(north @ normal))


def main():
    west, corridor, young = inputs()
    for name in GMT:
        counts, xyz = catalogue(name)
        km = overlap(west, xyz)
        print(name, counts, len(km), 'western points, max nearest km', km.max())
    mcq = h.fit_details(young)
    print('C3Ay Macquarie to Antarctica', h.rotation_to_euler(mcq.rotation), mcq.kappahat)
    lock = h.fit_details(west).rotation
    print('C8o Australia to East Antarctica', h.rotation_to_euler(lock))
    print('Balleny km from southern line, lock', offsets(corridor, lock).round(2))
    published = h.euler_to_rotation(-11.88, -145.66, 15.98)
    print('Published Australia to West Antarctica', offsets(corridor, published).round(2))


if __name__ == '__main__':
    main()
