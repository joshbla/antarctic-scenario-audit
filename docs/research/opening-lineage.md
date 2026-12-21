# What evidence is shared across the opening tests?

**File evidence.** Filter both [archived rotation files](../../data/SOURCES.md#reconstruction-proxies) to active rows with the indicated moving and fixed IDs (first and sixth fields). The listed ages and rotations agree in both files. [The code](../../src/antarctic_drift/opening.py) checks equality at the recent forecast and scoring knots. The sources below are from the file annotations. Their original fits remain unverified here.

| Pair | Knots through 56 Ma | Source annotations |
| --- | --- | --- |
| 801–802 Australia–Antarctica | 0, 2.6, 6.0, 10.9, 20.1, 26.6, 28.7, 30.9, 33.5, 38.1, 43.8, 46.3, 53.3 | [Cande & Stock](https://doi.org/10.1029/151GM02) to 38.1 Ma except 6.0, cited to Krijgsman et al.; [Whittaker et al.](https://doi.org/10.1126/science.1143769) from 43.8 Ma |
| 802–701 Antarctica–Africa | 0, 10.9, 20.1, 33.1, 47.9, 55.9 | [Royer et al.](https://doi.org/10.1029/91JB00897) to 33.1 Ma; [Cande et al.](https://doi.org/10.1111/j.1365-246X.2010.04737.x) from 47.9 Ma |
| 201–701 South America–Africa | 0, 10.9, 20.1, 33.1, 40.1, 47.9, 55.9 | [Müller et al.](https://doi.org/10.1016/S1874-5997(99)80036-7) |
| 301–101 Eurasia–North America | 0, 10.9, 20.1, 33.1, 47.9, 55.9 | [Gaina et al.](https://doi.org/10.1016/S0012-821X(02)00499-5) |

**Implications.** A 40 Ma start would interpolate between sources for Australia–Antarctica and Antarctica–Africa. The [primary experiment](../models/opening.md) avoids that join for Australia; the older stress test spans the join in the scoring interval. The timing, size and interpretation of the modelled change depend on the reconstruction. [GSFML holdings](marine-lineage.md) primarily cover the older Australian stages.

The 802–701 series uses a single African reference. [DeMets et al.](https://doi.org/10.1093/gji/ggab107) distinguish Nubia and Somalia and report slower spreading over 31–18 Ma. The sparse knots cannot resolve that history cleanly. Treat Nubia as an approximation. The South American and Antarctic comparisons also share this fixed plate.

No explicit modern geodetic constraint appears in the annotations. Whether older studies imposed closure, used younger picks or inherited modern constraints is unresolved. The 6.0 Ma citation gives little information on fit provenance. No rotation younger than 20.1 Ma enters the primary forecast. The [station targets](../../data/SOURCES.md#station-velocities) use a separate measurement technique from the marine anomalies. Geodetic stations and reference-frame inputs may overlap with the plate motion model used for the other modern check. The tests condition on long-lived plates still observable today and miss extinct spreading systems.
