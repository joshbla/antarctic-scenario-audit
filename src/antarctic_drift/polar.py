"""Sensitivity to rotation of the spin axis relative to the Davies grids."""

from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.fft import irfft, rfft

from .latitude_pilot import Z, latitude
from .scenarios import ANT, LAT, SCENARIOS, components, grids, outline, register, water

RADIUS = 23.5  # degrees about the south spin pole
STEP = .25
LON = np.arange(0, 360, STEP)
STRIP = LAT <= -88
EDGES = np.r_[-90, LAT[:-1] + STEP/2, 90]
# Exact area of one nominal cell in each row (million km²).
AREA = 6371**2 * np.radians(STEP) * np.diff(np.sin(np.radians(EDGES))) / 1e6


def tie_shifts(a, b):
    """Minimum degrees of pole displacement for equal latitudes, separate vs shared poles."""
    separate = abs(latitude(a) - latitude(b)) / 2
    normal = a - b
    if not np.any(normal):
        return 0., 0.
    shared = np.degrees(np.arcsin(np.clip(abs(Z @ normal) / np.linalg.norm(normal), 0, 1)))
    return separate, shared


def marker(archive, name, time):
    start, end = (outline(components(water(archive, name, t)), 12) for t in (0, time))
    rotation, error = register(start, end)
    return rotation @ ANT, error


def endpoint(wet, name):
    """Lower bound from the Amasia mainland; upper bounds from *all* other land."""
    if name == 'amn':
        parts = components(wet)
        ant = outline(parts, 12)
        ids, sizes = parts
        return (ids == np.flatnonzero(sizes == ant.area).item()) & ~STRIP[:, None]
    return ~wet | STRIP[:, None]


def inside(shift, radius, rows, lon=0):
    """Nominal centers in a cap about (-90 + shift, lon), in degrees."""
    d = np.radians(shift)
    colat = np.radians(90 + LAT[:rows, None])
    dot = (np.cos(d) * np.cos(colat)
           + np.sin(d) * np.sin(colat) * np.cos(np.radians(LON - lon)))
    return dot >= np.cos(np.radians(radius)) - 1e-14


def cap_area(land, shift, lon, radius=RADIUS):
    return np.sum(AREA * np.count_nonzero(land & inside(shift, radius, len(LAT), lon), axis=1))


def disk_extremes(land, lower, limit=21):
    """One-sided area bounds over nested pole disks at quarter-degree steps."""
    if limit < 0 or limit % STEP:
        raise ValueError('Choose a nonnegative multiple of the pole step')
    # Half a step in each coordinate covers a pole between samples. Allow
    # another half step in each for all points within a cell, plus roundoff.
    margin = 2*STEP + 1e-8
    radius = RADIUS - margin if lower else RADIUS + margin
    rows = np.searchsorted(90 + LAT, limit + radius, side='right')
    spectrum = rfft(land[:rows] * AREA[:rows, None])
    reduce = np.minimum if lower else np.maximum
    extrema = []
    for shift in np.arange(0, limit + STEP/2, STEP):
        # Circular convolution evaluates every longitude. The cap at zero
        # longitude is even, so convolution and correlation agree.
        kernel = rfft(inside(shift, radius, rows))
        areas = irfft(np.sum(spectrum * kernel, axis=0))
        extrema.append(reduce.reduce(areas))
    return reduce.accumulate(extrema)


def report(archive, name):
    wet = water(archive, name, 200)
    land = endpoint(wet, name)
    all_dry = ~wet
    # Opposite strip choices for testing an actual reversal in total land.
    all_dry[STRIP] = name == 'amn'
    change = STEP + 1e-8
    witness = cap_area(all_dry, 23, 255, RADIUS + (change if name == 'amn' else -change))
    bounds = disk_extremes(land, name == 'amn')
    return name, bounds, witness


def main():
    with grids() as archive:
        for t in (20, 40):
            a, b = (marker(archive, s, t)[0] for s in ('novon', 'pun'))
            print(f'+{t} Novopangea / Pangea Ultima latitude, separate / shared tie (°)',
                  np.round([latitude(a), latitude(b), *tie_shifts(a, b)], 3))
        point, error = marker(archive, 'amn', 200)
        print(f'+200 Amasia latitude {latitude(point):.3f}°, coast mismatch {error:.3f}°')
        limits = np.array([0, 10, 20, 21])
        print('Disks', limits, 'degrees, then 23° total land check (million km²)')
        with ThreadPoolExecutor(max_workers=len(SCENARIOS)) as pool:
            results = [pool.submit(report, archive, name) for name in SCENARIOS]
            for result in results:
                name, bounds, witness = result.result()
                print(name, *(f'{v:.5f}' for v in [*bounds[(limits/STEP).astype(int)], witness]))


if __name__ == '__main__':
    main()
