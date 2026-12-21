# Changing speed alone misses the direction of East Antarctic motion

**Finding on one plate pair.** Start 20.1 million years ago and predict the velocity of an East Antarctic point relative to Australia today. Even with hindsight, any nonnegative mixture of six overlapping geological stages ending at 20.1 Ma and pull towards the trenches on the earlier map leaves at least **7.55 mm/yr** of vector error against a modern geodetic plate model. A separate fit to GPS stations gives **7.90 mm/yr**. Yet the earlier [opening experiment](opening.md) matched 1,293 km of reconstructed separation to within 13 km. A scalar distance match can conceal a consequential directional error.

**Strongest caveat.** The bound holds for specified rotations and trench assignments. A [rotation sensitivity test](direction.md) shows that a shift of under 7 km at the magnetic points could erase the consecutive-stage bound. The earlier map combines India, Capricorn and Australia. Changing which trenches pull Australia can remove the local error in hindsight. The comparison cannot establish which geometry to use in a future forecast. Retain modern geodesy as a conditional baseline, allow the direction to change and leave the [future scenarios](scenarios.md) unweighted.

## Can any nonnegative weights match the GPS observations?

**Post hoc check.** [Method](../models/slabs.md), [calculation](../../src/antarctic_drift/slab_rates.py), [commands](../../README.md#reproduce-the-slab-test). Use [the same ten sites](../../data/SOURCES.md#station-velocities) as before. Two of the 25 rates suffice to show why changing weights fails. Each column gives predicted separation rate in mm/yr for one stage ending at 20.1 Ma (headed by its start age) or for the 21 Ma trench proxy alone. GPS gives the estimated modern rate.

| Sites | 26.6 | 28.7 | 30.9 | 33.5 | 38.1 | 43.8 | Pull | GPS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MAW1–TOW2 | 55.66 | 58.07 | 60.56 | 60.33 | 57.22 | 49.25 | 60.19 | 66.81 |
| DUM1–PERT | 56.57 | 58.31 | 60.24 | 59.92 | 56.28 | 49.37 | 65.27 | 59.66 |

The upper prediction never exceeds **1.0168** times the lower one (using unrounded rates). This inequality survives addition with any nonnegative weights. The observed ratio is **1.120**. For maximum error e, the first observation minus e cannot exceed that limiting ratio times the second observation plus e. Solving with the exact ratio gives **e ≥ 3.050 mm/yr**. Scaling just the 38.1 Ma stage by 1.1142 attains this bound to rounding across all 25 rates. Deleting any one station and solving again gives 2.59–3.05. The modern plate model itself misses the station rates by at most 1.11 mm/yr.

**Consequence for position.** At 80°S 90°E, fitting the two horizontal components instead selects 1.0443 times the 33.5 Ma stage alone. Its 7.55 mm/yr mismatch gives a **76 km** difference in position after 10 Myr if both this estimate and modern geodetic motion continue unchanged in Australian coordinates. The minimum instantaneous error using GPS rotations ranges from 7.52 to 8.20 mm/yr under station deletions. Plate model and GPS inputs may overlap. The station work assumes rigid plates on a sphere and neglects ice adjustment, local deformation and correlated measurement errors. None of these ranges is a confidence interval. The calculation gives no lower bound on future error.

**Window sensitivity raised in review.** Use the same seven geological dates but form the six consecutive intervals, allowing the older short intervals their own weights. Even without pull the minimum marker error falls to **3.21 mm/yr** and the smallest worst GPS pair error to **2.25 mm/yr**. Short stages can also amplify rotation error. Neither choice of windows has been independently validated.

**Time averaging.** In the [same geological reconstruction](slab-lineage.md), the smallest angular velocity error in the original family is 0.00038°/Myr against the full 20.1–0 Ma stage. Against 10.9–0 it is 0.041, against 2.6–0 it is 0.069 and against modern geodesy 0.069. These overlapping comparisons share endpoints. They illustrate the distinction between a long-term average and an endpoint rate. Dating, finite rotation error and actual changes in motion could all contribute.

## The assignment of trenches matters

**Geometry sensitivity, using the answers to fit weights separately in each column.** The [resolved boundaries](../models/trenches.md) put no lower-plate trench on Antarctica in the main 21 Ma map. Australia has 10,520 km and occupies 61.84 million km². At 20 Ma, India and Capricorn have separate polygons, leaving Australia with 4,611 km and 37.39 million km². The change in the map does not date a physical break.

| Map and attribution of trenches | Worst GPS pair, mm/yr | Angular error, °/Myr | Antarctic point, mm/yr |
|---|---:|---:|---:|
| 21 Ma, original | 3.05 | .069 | 7.55 |
| 22 or 25 Ma, original | 3.05 | .069 | 7.55 |
| 21 Ma, keep eastern 4,102 km | .84 | .044 | 0 |
| 21 Ma, keep 5,537 km including all of the divided section | 1.05 | .059 | 1.14 |
| 20 Ma, original (look-ahead) | .84 | .043 | 0 |
| 20 Ma, combine with India and Capricorn | 3.05 | .069 | 7.55 |

Removing contributions on the older map, or restoring them on the younger map, changes the attainable direction without moving the trenches. An exact local fit can still miss the full angular velocity. The alternative assignments use later knowledge and could be compensating for errors in stage axes or other forces. The result challenges extrapolating the whole plate's trench pattern through a change of identity.

## How did the fixed forecast perform?

**Development test.** The [source check](slab-lineage.md) and [coverage limit](../models/slabs.md) leave fewer than three independent unseen systems. No unused geodetic velocities entered this test. The four known comparisons share plates and a geodetic solution. The [fixed rule](../../src/antarctic_drift/slabs.py) adds one quarter of the estimated pull velocity to 75% of the older angular velocity. Errors against modern relative angular velocities in °/Myr:

| Moving–fixed | Full | Half | 75% | With pull | With pull, shorter stage | With pull, 20 Ma map |
|---|---:|---:|---:|---:|---:|---:|
| Australia–Antarctica | .107 | .365 | .223 | .143 | .120 | .096 |
| South America–Nubia | .184 | .060 | .076 | .154 | .161 | .148 |
| Eurasia–North America | .067 | .139 | .095 | .096 | .093 | .095 |
| Antarctica–Nubia | .092 | .019 | .038 | .098 | .100 | .091 |
| Mean | .113 | .146 | .108 | .123 | | |

The correction loses to 75% speed on average. Removing all pairs involving one plate makes it win against 75% only for removal of Nubia or South America. It beats full speed on average only when Antarctica is removed, by less than .001°/Myr. The target would have to move at least .082°/Myr for the primary Australian comparison to tie full speed, the perpendicular distance to the plane of equal errors. For Eurasia against 75% the corresponding margin is only .0027°/Myr. The component of the residual along pull after optimising scalar shrinkage is negative for Eurasia and South America (−.024 and −.00025°/Myr). The latter sign is especially fragile.

**Sensitivity.** Halving or doubling the pull scale gives .163 and .242°/Myr error for Australia. Requiring a nearby trench on the same lower plate at 31 Ma changes only South America's result, to .138. Resolved trench lengths and net contributions differ because the directions can cancel. At 21 Ma the 10,520 Australian km give a net equivalent of 9,070 km. Omitted lengths of all boundary types are 5,806 km at 21 Ma, 6,057 at 31 Ma, 5,494 at 20 Ma and 125,400 at 20.1 Ma. Unresolved sections can affect assignments.

**Decision.** Applied to today's trenches and geodesy for 10 Myr, the rule gives 693 km more marker separation versus 724 km at full speed and 543 km at 75%. The 31 km difference from continuation misses the specified 50 km threshold. At 20 Myr the corresponding changes are 1,385, 1,447 and 1,085 km. Both accuracy and relevance criteria fail. This rules out adopting this particular correction. A model of slab depth, buoyancy and coupling could give different directions.
