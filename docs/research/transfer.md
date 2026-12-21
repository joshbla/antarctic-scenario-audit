# Does remaining inside the same plate polygon imply attachment?

**Counterexample within a reconstruction.** At 40 Ma a point on the Jan Mayen block lies 172 km inside the Greenland polygon. Over the next 5 Myr, the block's own rotation moves the point **47 km** away from the prediction for a rigid Greenland plate. Both positions still lie within that same plate. The discrepancy grows to **129 km** in 20 Myr. This tests a proxy used to study [ridge flank retention](retention.md). Only the change of spreading system has independent geological support here. The offsets are model calculations.

## Transfer between plates

**Geological evidence.** [Brekke, abstract](https://doi.org/10.1144/M57-2023-12) describes two stages: spreading east of the Jan Mayen microcontinent at the Ægir Ridge, then west of it at the Kolbeinsey Ridge, cutting the block off from Greenland. [Dannowski et al., conference abstract](https://doi.org/10.5194/egusphere-egu2020-10040) report a seismic and magnetic profile at 69.7°N. They interpret roughly 100 km of thinned continental crust between oceanic crust with likely ~52 Ma anomalies to the east and ~19–16 Ma to the west. The profile supports transfer of a substantial block. It does not measure the horizontal offset of a point on it. Rifting could already have been under way at the forecast origin. [ExRidges](https://portal.gplates.org/static/html/ExRidges/ExRidges_HTML_pages/1-01_Aegir_Ridge.html) gives both 28.2 and 33 Ma for cessation. Neither age is required below.

**Development check.** Pick today's 69.7°N 9°W inside static polygon 907 in the [Matthews files](../../data/SOURCES.md#reconstruction-proxies). The latitude follows the profile; the longitude is an illustrative selection after inspecting the polygons. Reconstruct with 907 to 40 Ma. From that common origin predict continued attachment to Greenland (102), using its actual subsequent rotations to isolate transport error. Compare with the 907 path. At each age locate both in the resolved polygons. Calculate shortest spherical distances to polygon edges and between paths. [Code](../../src/antarctic_drift/jan_mayen.py) · [reproduction](../../README.md#reproduce-the-past-ridge-inventory).

| Ma | Host of 907, depth (km) | Host if fixed to Greenland, depth (km) | Separation (km) |
|---:|---|---|---:|
| 40 | Greenland 172 | Greenland 172 | 0 |
| 35 | Greenland 172 | Greenland 217 | 47 |
| 30 | North America 239 | North America 267 | 47 |
| 25 | North America 0.5 | North America 49 | 65 |
| 20 | Eurasia 35 | North America 84 | 129 |

The 25 Ma assignment lies close enough to the edge to be especially sensitive to mapping. The rotation file cites [Gaina et al.](https://doi.org/10.1144/0016-76492008-112) for 907 and makes it rigid with Eurasia from 27 Ma. Greenland joins North America at 33.1 Ma in [this model](cohorts.md). Neither the static assignment nor the younger rotations were available to a forecaster. They diagnose disagreement within the archive. The case was chosen because of its history. It is a continental fragment, so applying its displacement to ocean floor at the Southeast Indian Ridge would be speculative.

## Transfer while the ridge survives

**Calculated from [the inventory](cohorts.md).** Between 80 and 60 Ma, South America and Africa (201–701) keep sharing a spreading ridge. The length passing the divergence screen exceeds 7,400 km at all five snapshots spaced 5 Myr apart (`snapshot(model, features, age).lengths[201, 701]` in [cohorts.py](../../src/antarctic_drift/cohorts.py)).

**Marine evidence.** [Sager et al., abstract](https://doi.org/10.1029/2020GC009390) interpret discordant seafloor fabric and unusual magnetic anomaly spacing between Rio Grande Rise and Walvis Ridge as evidence of a microplate later captured by South America as the axis moved east. They trace reorganisation back to about 92 Ma and place its end before 66.4 Ma. This example overlaps the window but may already have been recognisable at its start. The interpretation challenges retention based on ridge survival. It leaves the fate of particular sampled disks unresolved. Survey overlap with Matthews has not been checked.

## Deformation after spreading stops

**Marine observations.** In the [Wharton Basin](fossil-ridges.md), [Singh et al., results and Fig. 6](https://doi.org/10.1126/sciadv.1601689) map fracture zones and cross-cutting shear using bathymetry and seismic profiles. They infer reactivation around 17.5 Ma from vertical offsets with depth along profile WB03. They report 4–10 m of vertical relief on normal faults associated with shear zones. This is much younger than even the late ~36.5 Ma estimate of ridge extinction. It cannot verify the onset of deformation in the 60–40 Ma India–Australia test. It does show that cessation alone gives no enduring guarantee of rigidity. Vertical offsets cannot supply the horizontal budget needed for the [position calculation](limits.md).

**Implication.** A polygon can miss differential motion, and a physical break can affect only part of a plate. Both processes matter for retention. These examples cannot calibrate the probability of losing an Antarctic patch, the amount by which to shrink its radius, or a forecast horizon.
