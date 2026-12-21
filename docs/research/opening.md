# A close match in distance hides a rate error

**Selection limit.** All four comparisons below use spreading systems observable today. A [follow-up starting from past boundaries](cohorts.md) includes extinct systems and tracks the original blocks after changes of plate identity. Losing the ridge label often leaves substantial opening in this reconstruction. Neither sample establishes a probability of reversal.

**Finding.** Carrying forward Australian motion relative to East Antarctica from 38.1–20.1 million years ago gives a close match to the following 20.1 million years of reconstructed opening. But the forecast falls short of modern GPS opening rates at all 25 station pairs tested. Both checks favour continued opening over stationary or half-speed projections on this boundary. The size of the error depends strongly on the training interval.

## Reconstructed distances and geodetic velocities

[Design](../models/opening.md) and [code](../../src/antarctic_drift/opening.py). The target is today's distance minus the distance 20.1 Myr ago between two continental points. The last column compares the forecast relative angular velocity vector to [ITRF2014-PMM](../../data/SOURCES.md#station-velocities). Errors are for the last stage continued at **full / half / zero** speed.

| Moving relative to fixed | Reconstructed opening, km | Predicted at full speed, km | Errors, km | Vector errors, °/Myr |
| --- | ---: | ---: | --- | --- |
| Australia–East Antarctica | 1,293 | 1,280 | 13 / 653 / 1,293 | .107 / .365 / .660 |
| South America–Nubia | 802 | 970 | 168 / 317 / 802 | .184 / .060 / .277 |
| Eurasia–North America | 369 | 355 | 14 / 191 / 369 | .067 / .139 / .238 |
| East Antarctica–Nubia | 268 | 390 | 122 / 74 / 268 | .092 / .019 / .127 |

**Decision.** Full speed beats zero on both scores across all four pairs. It beats half speed on both scores for just two pairs, failing the three-pair criterion. Simply continuing the scalar separation rate gives errors of 16, 167, 10 and 107 km. A full rotation has little demonstrated advantage here. Matthews and Merdith repeat [the same inputs](opening-lineage.md); the distance scores are reconstruction proxies. The present-day identity endpoint and modern point coordinates are built into their definition.

**Sensitivity.** The Australian distance error is 7–19 km for the alternative East Antarctic markers. Moving the training start from 38.1 Ma to 33.5 Ma raises the main marker error to 67 km; starting at 43.8 Ma raises it to 185 km. Forecasting from 10.9 Ma with 20.1–10.9 Ma motion misses by 85 km. The older test from 43.8 Ma, using 67.7–43.8 Ma motion, predicts only 157 km of the 1,301 km reconstructed opening to 20.1 Ma. That interval spans a [change of source](opening-lineage.md). These tests share data, with no basis for turning their spread into a confidence interval.

## How fast are the GPS stations separating now?

[Station calculation](../../src/antarctic_drift/stations.py) from [NGL MIDAS horizontal velocities](../../data/SOURCES.md#station-velocities). The median observed rate is 70.41 mm/yr over the five by five station pairs. Evaluate the forecast speed at the position reached by continuing the stage. Each row predicts today's rate from the younger end of the training interval.

| Training interval, Ma | Median prediction, mm/yr | Median absolute error, full / half | Underpredictions |
| --- | ---: | ---: | ---: |
| 38.1–20.1 | 62.30 | 8.26 / 39.64 | 25 |
| 33.5–20.1 | 66.46 | 4.43 / 38.06 | 24 |
| 43.8–20.1 | 53.97 | 16.85 / 43.87 | 25 |
| 20.1–10.9 | 59.08 | 11.88 / 41.18 | 25 |

The primary stage passes the 10 mm/yr check. I chose that exploratory threshold after seeing the plate motion model results. Station inputs may overlap with that model. Omitting one station at a time gives median absolute errors of 6.87–8.75 mm/yr. Two alternative windows fail the threshold. The 25 pairs share just ten sites and one plate pair. Present-day measurements test the final rate only. The analysis neglects vertical motion, local deformation, glacial adjustment, ellipsoidal corrections and correlated station errors. The repeated underestimate supports testing changes in speed; it cannot establish steady acceleration.

## Conditional forecast

For the [scenario markers](scenarios.md), continuing the past 20.1 Myr stage, the past 10.9 Myr stage or modern geodetic motion gives **644, 679 or 724 km** more separation after 10 Myr and **1,287, 1,358 or 1,447 km** after 20 Myr. Use these as explicit continuations for a persistent ridge. The older failure cannot separate a tectonic reorganisation from a change of reconstruction source. This sample of surviving systems cannot say how likely a change is or assign odds against Novopangea. The estimate constrains relative position only.
