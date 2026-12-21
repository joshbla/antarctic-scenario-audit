# How fragile is the direction error?

**Decision.** Keep the [7.55 and 3.21 mm/yr bounds](slabs.md) for the two specified sets of input rotations. The short-stage result can vanish with a shift of less than 7 km at the archived magnetic points, even improving a rough fit to those points. The longer windows require substantially larger rotation changes. Neither comparison establishes a physical failure of earlier motion to explain the modern direction: the [rejection criterion](../models/direction.md) requires simultaneous constraints on the endpoint rotations. See the [source audit](rotation-sources.md). Close this line without adopting a direction correction.

## Minimum rotation changes

**Calculation with hindsight.** For each forward stage in Antarctic axes, project its quaternion onto the set that admits the modern direction of the Antarctic marker relative to Australia. [Proof and frame](../models/direction.md) · [calculation](../../src/antarctic_drift/direction.py) · [commands](../../README.md#reproduce-the-rotation-tests). All eleven projections have positive speed and all original stages lie on the same side of the modern direction. The first interval belongs to both families. A weight can select just one adjusted stage and rescale its velocity to the modern 72.94 mm/yr.

| Older endpoint, Ma | Change needed to stage ending at 20.1 Ma | Younger endpoint of consecutive stage, Ma | Change needed to consecutive stage |
|---:|---:|---:|---:|
| 26.6 | 0.580° | 20.1 | 0.580° |
| 28.7 | 0.641° | 26.6 | 0.066° |
| 30.9 | 0.704° | 28.7 | 0.069° |
| 33.5 | 0.866° | 30.9 | 0.161° |
| 38.1 | 1.321° | 33.5 | 0.416° |
| 43.8 | 1.853° | 38.1 | 0.515° |

The two minima have projected speeds of 64.52 and 74.21 mm/yr. After scaling by 1.130 and 0.983 respectively (rounded), the instantaneous marker velocity matches. Continuing those adjusted spins for 10 Myr would still leave **2.73 and 1.84 km** between their marker positions and the geodetic extrapolation because the spin about the marker can differ. This exercise supplies no evidence about the integrated 20.1 Ma–present displacement or the accuracy of a future extrapolation.

## Cost at the magnetic observations

**Diagnostic.** [Code](../../src/antarctic_drift/pick_shifts.py) using [archived GSFML points](../../data/SOURCES.md#ross-sea). Change only the older endpoint. Maximum shifts measure how much the inferred relative alignment changes at the sampled locations. The last column tries an alternative axis to reduce that maximum. These are feasible examples, without any claim of global optimality for the second search.

| Stage, Ma | Maximum shift for nearest rotation | Cross-line RMS before → after | Maximum shift for alternative axis |
|---|---:|---:|---:|
| 26.6–20.1 | 60.1 km | 9.46 → 17.85 km | 39.9 km |
| 28.7–26.6 | 6.9 km | 4.70 → 4.41 km | 4.8 km |
| 30.9–28.7 | 7.3 km | 11.20 → 11.05 km | 4.9 km |
| 33.5–20.1 | 89.8 km | 4.84 → 24.92 km | 56.7 km |
| 38.1–20.1 | 136.6 km | 6.98 → 36.09 km | 78.8 km |

For 26.6–20.1, changing just the younger endpoint shifts the alignment by up to 61.1 km for the nearest rotation. The alternative axis reduces that to 43.1 km. Changing the shared 20.1 Ma endpoint affects all six overlapping stages. Even the alternative axis for the older endpoint costs 1.031° instead of 0.580° and increases cross-line RMS to 21.29 km. Directly minimising that RMS gives 16.04 km in this search. Moving both endpoints could be cheaper at each. The archived points do not cover the 43.8 Ma endpoint.

**Limit.** The fit diagnostic uses selected local lines, inferred flanks and fixed neighbours. A motion along a magnetic stripe may evade it but violate a fracture-zone constraint. It omits survey correlations, unobserved constraints and retuning of the line geometry. A decrease in residuals for two short intervals is evidence of ambiguity in this test. It cannot establish that either rotation passes the original geological fit or provide a confidence interval.
