# How far could the South Pole move before the maps change rank?

**At +200 million years**, a spin pole shift of up to **21°** in any direction leaves at least 3.55 million km² of Amasia's Antarctic mainland south of 66.5°S. Each other map has at most 3.30 million km² there, even counting every continent and allowing a different pole on each map. A single **23°** shift can reverse the total land comparison with Aurica. An individual East Antarctic point can leave the polar cap well before the maps lose their contrast in polar area.

## Evidence from the grids

These are [calculations](../../src/antarctic_drift/polar.py) on the [Davies tidal maps](../../data/SOURCES.md#future-scenarios) using the [spherical bounds](../models/polar.md). The angle is the net change of the pole relative to the grid. The test lets the pole move while preserving every plate's position on its map. It uses a fixed latitude threshold throughout.

| +200 Myr, million km² south of 66.5°S | Fixed axis | Up to 10° | Up to 20° | Up to 21° |
|---|---:|---:|---:|---:|
| Amasia, Antarctic mainland at least | 11.16 | 7.48 | 3.85 | 3.55 |
| Aurica, all land at most | 0.18 | 0.51 | 2.95 | 3.30 |
| Pangea Ultima, all land at most | 1.12 | 2.52 | 2.60 | 2.68 |
| Novopangea, all land at most | 0.18 | 0.18 | 0.26 | 0.31 |

Bounds rounded outward. The artificial polar strip counts against Amasia throughout. The 21° column also covers 20° of wander plus a 1° rigid alignment error on each map. The larger latitude shifts considered here are comparable in magnitude to the roughly 21° net displacement reconstructed near 200 Ma by [Vaes & van Hinsbergen](https://doi.org/10.1029/2024AV001515) ([source notes](verification.md)). A past estimate supplies neither a ceiling nor a probability for the future.

**Counterexample.** Put the south spin pole at grid coordinates 67°S, 255°E on both maps. Aurica now has at least 3.52 million km² of polar land and Amasia at most 3.41 million, even counting the uncertain strip in Amasia alone. This brackets the first possible loss of Amasia's lead in total polar land between 21° and 23°. The angle and direction came from inspecting the maps. The Aurica land could belong to other continents. The result says nothing directly about ice cover or a climate simulation.

## What happens to the same point in East Antarctica?

The [outline match](scenarios.md) places today's 80°S 90°E point at **79.33°S** on the +200 Amasia map (coast mismatch 0.50°). A shift of just **12.83°** in the right direction takes it to 66.5°S. With up to 21° of wander its possible latitude runs from the pole to 58.33°S. Assuming a 1° marker error for sensitivity changes the crossing threshold by up to 1°. The coastline mismatch alone cannot establish that accuracy. The other maps have splits or mergers by +200, so the land comparison avoids extrapolating the point through them.

| Time | Novopangea | Pangea Ultima | Minimum shift for a tie, separate poles | One shared pole |
|---|---:|---:|---:|---:|
| +20 Myr | 72.10°S | 79.57°S | 3.73° | 9.28° |
| +40 Myr | 59.09°S | 76.21°S | 8.56° | 12.41° |

Separate poles allow the two scenarios to develop different internal mass distributions. A common shift has less leverage because the two points occupy similar sectors of the globe. Allowing 1° of location error on each map lowers the separate-pole thresholds by at most 1°. Even unrestricted polar wander leaves the [1,220 km contrast in Antarctic–Australian separation](scenarios.md) unchanged because both points on each map rotate together.

**Limit on inference.** The [physical input audit](polar-inputs.md) addresses whether a direction and magnitude can be predicted. Treating a map as fixed to the mantle is an assumption. If the author already specified a geographic latitude, the exercise measures how much a revised scenario would have to move it. These calculations cannot tell whether Amasia is rotationally stable or which scenario will occur.
