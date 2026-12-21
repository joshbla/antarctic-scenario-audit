"""Reproduce the DeMets–Cande proximity and cruise audit."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.spatial import KDTree

ROOT = Path('data/raw')
DIGESTS = {
    'Nb': '59b31eb12e93efd632153f8996b50757d397bb6735131e17e782ec38fba5ff54',
    'Lw': '7356330c950f3433d892209efc1f40824b175fe205a8ac41cc56954bec23068f',
    'Sm': '000ad075812067f0dbe5a2709ea4894e659fc36b331fb6a9595e4990caf6c686',
}
CANDE = {'CANDE', 'CNDEPATRT15', 'CNDEETAL2010'}


def records(pair):
    folder = ROOT / 'demets/MGDS_Download/PlateReconstructions_DeMets'
    raw = decompress((folder / f'{pair}_An_Data_2021.txt.gz').read_bytes())
    if sha256(raw).hexdigest() != DIGESTS[pair]:
        raise ValueError(f'Unexpected DeMets input for {pair}')
    fields = (s.split() for s in raw.decode('latin1').splitlines())
    return [p for p in fields if p and p[0].isdigit()]


def xyz(coords):
    lat, lon = np.deg2rad(np.asarray(coords, float)).T
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))


def main():
    data = []
    for pair in DIGESTS:
        rows = records(pair)
        data.extend(rows)
        picks = [p for p in rows if p[1] == 'MagRev']
        sources = Counter(p[9] for p in picks if p[7] in CANDE)
        totals = Counter(p[9] for p in picks)
        print(pair, Counter(p[1] for p in rows), sources.total(), 'Cande labels:',
              *(f'{k} {n}/{totals[k]}' for k, n in sources.items()))
    tree = KDTree(xyz([p[4:6] for p in data]))
    archive = ROOT / 'swir.zip'
    if sha256(archive.read_bytes()).hexdigest() != '4d90cdb21d73d920b61586dc1f3a361dca272c471d0c0155632811285b69930f':
        raise ValueError('Unexpected SWIR input')
    with ZipFile(archive) as z:
        for f in sorted(z.namelist()):
            if '/SWIR_Tbl2/' not in f or not f.endswith('.pick'):
                continue
            header, *lines = z.read(f).decode().splitlines()
            points = [p[2:4] for p in map(str.split, lines) if p and 1 <= int(p[1]) <= int(header)]
            chord, idx = tree.query(xyz(points))
            km = 12742 * np.arcsin(chord / 2)
            print(f.split('.')[1], len(km), *(sum(km < d) for d in (0.01, 1, 3)),
                  Counter(data[j][7] for j in idx[km < 0.01]))


if __name__ == '__main__':
    main()
