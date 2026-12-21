# Turning Antarctica cannot by itself reach the early Novopangea position

**Conditional result.** In Australian coordinates, an East Antarctic point must stay at least **227 km** from its position on the +20 Myr Novopangea tidal map if the specified patches of today's plates stay rigidly attached and at the surface. This holds for every orientation of Antarctica. Reaching the exact target requires at least **40,000 km²** of today's surface to move differently or leave the surface. Deformation or plate breakup could allow that. The calculation gives no probability that the patches will stay attached.

**Forecast limit.** The [regional check](attachment.md) leaves that assumption unverified. [Removing either of two sectors](limits.md) permits an exact match for the remaining disks. This bound cannot rank forecasts.

## What changed when the orientation was freed?

The [earlier overlap](closure.md) used both continents' full map rotations. That left open whether Antarctica could simply turn around the predicted point and keep its seafloor. The new [calculation and proof](../models/footprint.md) allow a full turn and use only disks inside **both** the [Müller and Bird outlines](../../data/SOURCES.md#plate-footprints) of each plate. The outlines can share evidence. Neither establishes that the material will continue to move as one plate.

**Calculated from the [tidal maps](tidal-sources.md).** Positions of the point now at 80°S 90°E are given with Australia restored to today's coordinates. The radius describes a region excluded by the retained disks. The last column uses only the first ten pairs and assumes a residual spin within 30° either way from the fit. [Code](../../src/antarctic_drift/footprint.py) · [reproduction](../../README.md#reproduce-the-position-test).

| Map and Antarctic fit | Target | Radius, free spin | Radius, restricted spin |
|---|---|---:|---:|
| Novopangea, full | 80.156°S 115.037°E | 2.0453° (227.4 km) | 2.0453° |
| Novopangea, eastern | 80.052°S 114.868°E | 2.1293° (236.8 km) | 2.1412° |
| Pangea Ultima, full | 83.207°S 31.335°E | 0 | 0 |
| Pangea Ultima, eastern | 83.196°S 31.519°E | 0 | 0 |

Today's position also gives zero. Zero means these pairs fail to exclude the point. Other conflicts may exist. The pairs were selected for the primary Novopangea point. Replacing it with the three [alternative markers](scenarios.md) at 75°S gives zero for each with this same list. Comparing every Antarctic disk with every Australian disk then excludes 1.82° around the 110°E target. The other two remain unresolved. To repeat these exploratory checks in `main()` for the full Novopangea fit:

```python
all_pairs = [(a, b, r, t) for a, _, r, _ in pairs for _, b, _, t in pairs]
for lon in (45, 110, 135):
    marker = s.unit_vector(-75, lon)
    print(exclusion(rotation, pairs, marker=marker),
          exclusion(rotation, all_pairs, marker=marker, per_degree=20))
```

**Dependence on the distant pairs.** Omitting any one of the last seven pairs gives zero for the primary fit and free spin (`exclusion(rotation, pairs[:i]+pairs[i+1:], per_degree=10)` for indices 10 through 16). That diagnostic drops a comparison, so it cannot establish which piece of material must move. The restricted-spin result in the table needs none of those seven.

## How much freedom would the plates need?

* **Exact target.** The smallest disk radius is 1.043°. Even freeing everything within 1.02° (113 km) of either model's plate boundaries leaves overlap for every spin. The overlap of the original disks contains a disk of radius 1.02° and area 40,412 km². The area bound counts departures from rigid motion across both plates together. It allows small displacements and cannot identify a new trench.
* **Imperfect map.** Allow 1° error per continent in the fitted rotations. The target can move by up to 2°, leaving only about **5 km** guaranteed separation from the allowable positions. That margin would cover about 2 km of additional edge loss per plate. The 113 km and 2° allowances cannot be taken together. The [coast fits](scenarios.md) do not guarantee a 2° error limit.
* **Physical interpretation.** The exclusion applies at any time while those parts remain attached. The [calendar uncertainty](tidal-sources.md) changes how long that has to last. A model allowing motion within Antarctica or off southeast Australia needs to check which disks it can retain. Both are pertinent given the [Ross Sea and Macquarie history](ross-sea.md). The calculation cannot establish rigidity over 20 Myr, favour Pangea Ultima, constrain absolute latitude or give a deadline for a change in motion.
