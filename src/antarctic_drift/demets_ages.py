"""Reversal ages and Somalia–Antarctic Table 8 rotations for the DeMets et al. (2021) SWIR picks.

Keys are the MGDS chron strings (field p[9] of a split `MagRev` row). See docs/research/demets-ages.md.
"""

import numpy as np
from scipy.spatial.transform import Rotation

from .marine_overlap import records, xyz

# MGDS key: (Table 1 designator, GTS20 age in Ma from Table 1).
TABLE1 = {
    '1n': ('1no', 0.773), '2ny': ('2ny', 1.775), '2An.1y': ('2An.1y', 2.595), '2An.3o': ('2An.3o', 3.596),
    '3n.1': ('3n.1y', 4.187), '3n.4': ('3n.4o', 5.235), '3An.1': ('3An.1y', 6.023), '3An.2': ('3An.2o', 6.727),
    '4n.1': ('4n.1y', 7.537), '4n.2': ('4n.2o', 8.125), '4A': ('4Ao', 9.105), '5n.1': ('5n.1y', 9.786),
    '5n.2': ('5n.2o', 11.056), '5An.2': ('5An.2o', 12.474), '5AC': ('5ACy', 13.739), '5AD': ('5ADo', 14.609),
    '5Cn.1': ('5Cn.1y', 15.974), '5D': ('5Dy', 17.235), '5E': ('5Ey', 18.007), '6ny': ('6ny', 18.636),
    '6no': ('6no', 19.535), '6Bn.1': ('6Bn.1y', 21.806), '6Cn.3': ('6Cn.3oo', 23.318), '7n.2': ('7n.2oo', 24.459),
    '8n.2': ('8n.2o', 25.987), '9no': ('9no', 27.439), '10n.2': ('10n.2o', 28.278), '11n.1': ('11n.1y', 29.183),
    '12no': ('12no', 30.977), '13o': ('13o', 33.726), '15ny': ('15ny', 35.102), '16n.2': ('16n.2y', 35.774),
    '17n.2': ('17n.1y', 36.573), '18y': ('18n.1y', 38.398), '18o': ('18n.2o', 40.073), '19c': ('19c', 41.105),
    '20y': ('20y', 42.196), '20o': ('20o', 43.450), '21y': ('21y', 46.235), '21o': ('21o', 47.760),
    '22y': ('22y', 48.878), '22o': ('22o', 49.666), '23y': ('23n.1y', 50.767), '23o': ('23n.2o', 51.724),
}
GTS20 = {k: age for k, (_, age) in TABLE1.items()}

# Same boundaries in GTS12 (Ogg 2012), transcribed from PmagPy get_ts('gts12'); 0–20 Ma only.
GTS12 = {
    '1n': 0.781, '2ny': 1.778, '2An.1y': 2.581, '2An.3o': 3.596, '3n.1': 4.187, '3n.4': 5.235, '3An.1': 6.033,
    '3An.2': 6.733, '4n.1': 7.528, '4n.2': 8.108, '4A': 9.105, '5n.1': 9.786, '5n.2': 11.056, '5An.2': 12.474,
    '5AC': 13.739, '5AD': 14.609, '5Cn.1': 15.974, '5D': 17.235, '5E': 18.056, '6ny': 18.748, '6no': 19.722,
}

# Table 8 best-fitting Somalia-relative-to-Antarctic finite rotations: (lat °N, lon °E, angle ° CCW positive).
# They move Somalia-plate points onto Antarctica and already include the 2 km outward-displacement correction.
TABLE8 = {
    '1n': (5.37, 315.77, -0.097), '2ny': (2.83, 320.76, -0.219), '2An.1y': (6.46, 316.16, -0.305),
    '2An.3o': (5.67, 316.84, -0.425), '3n.1': (3.79, 320.11, -0.496), '3n.4': (2.84, 320.20, -0.607),
    '3An.1': (4.14, 320.62, -0.711), '3An.2': (3.84, 322.32, -0.780), '4n.1': (5.73, 321.19, -0.889),
    '4n.2': (5.32, 321.92, -0.958), '4A': (6.18, 320.78, -1.108), '5n.1': (6.38, 321.00, -1.193),
    '5n.2': (7.59, 319.94, -1.382), '5An.2': (6.17, 323.20, -1.566), '5AC': (7.43, 322.56, -1.729),
    '5AD': (7.64, 322.41, -1.840), '5Cn.1': (7.50, 323.08, -2.062), '5D': (8.57, 321.76, -2.212),
    '5E': (9.01, 321.43, -2.344), '6ny': (9.27, 321.32, -2.429), '6no': (10.19, 320.39, -2.605),
}


def rotation(lat, lon, angle):
    return Rotation.from_rotvec(np.deg2rad(angle) * xyz([(lat, lon)])[0])


def closure(chron, sign=1):
    """Signed distances (km) of Table 8–rotated Somalia picks from each segment's Antarctic great circle.

    Positive values lie on the unrotated Somalia side, i.e. the rotation leaves a gap.
    """
    picks = [p for p in records('Sm') if p[1] == 'MagRev' and p[9] == chron]
    lat, lon, angle = TABLE8[chron]
    turn = rotation(lat, lon, sign * angle)
    out = []
    for seg in sorted({p[3] for p in picks}):
        an = xyz([p[4:6] for p in picks if p[3] == seg and p[2] == 'AN'])
        sm = xyz([p[4:6] for p in picks if p[3] == seg and p[2] == 'SM'])
        if len(an) < 2 or len(sm) < 1:
            continue
        normal = np.linalg.svd(an)[2][-1]
        side = np.sign(normal @ sm.mean(0))
        out.extend(6371 * np.arcsin(side * turn.apply(sm) @ normal))
    return np.array(out)


def main():
    print('chron GTS20 GTS12 n median_km mean_km reversed_median_km')
    for chron in TABLE8:
        d, r = closure(chron), closure(chron, -1)
        print(chron, GTS20[chron], GTS12[chron], len(d), f'{np.median(d):.2f} {d.mean():.2f} {np.median(r):.1f}')


if __name__ == '__main__':
    main()
