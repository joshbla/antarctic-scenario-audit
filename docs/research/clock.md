# All four scenarios start with too little Antarctic–Australian opening

**Finding.** At every one of 25 station pairs across the Southeast Indian Ridge, the initial separation rate implied by the [original Davies et al. GPlates files](../../data/SOURCES.md#original-supercontinent-scenarios) falls short of GPS by **over 20 mm/yr**. The NUVEL-1A model in the [source chain](tidal-sources.md#which-present-velocities) comes within **2.62 mm/yr** at every pair. Treating any of these scenarios as steady continuation of present relative motion for the first 25 Myr would introduce an immediate error. The original files specify a different starting velocity even for Pangea Ultima, Aurica and Amasia, which all share the same two plate motions.

## Direct check of the original scenarios

**Observed files.** The archive readme sets present day at GPlates time 300 and identifies plates 801 (Australia) and 802 (East Antarctica). All four files rotate both directly against 000. Their next keyframe is 275, or +25 Myr. Today's Australian rotation is already 0.5459° about 26.5366°N 59.5075°E. East Antarctica starts at identity. For each plate take the +25 rotation times the inverse of its present rotation. Divide the principal rotation vector by 25 Myr. These are the constant angular velocities under GPlates interpolation. At the present instant subtract the East Antarctic velocity from the Australian one. At later times compose the rotations separately. [Code](../../src/antarctic_drift/davies.py) · [direct differentiation check](../../tests/test_davies.py) · [reproduction](../../README.md#reproduce-the-clock-test).

**Calculation.** The [ten stations](opening.md#how-fast-are-the-gps-stations-separating-now) have a median opening rate of 70.41 mm/yr. Evaluate the derivative of great-circle distance at the same locations for each model. The last column tracks a point at 80°S 90°E relative to Australia and compares against extending ITRF2014-PMM for the indicated duration.

| Scenario | Initial relative angular velocity (x, y, z), °/Myr | Median predicted opening, mm/yr | GPS minus predicted, range in mm/yr | Position difference at +1 / +20 Myr, km |
|---|---|---:|---:|---:|
| Pangea Ultima, Aurica, Amasia | 0.3181, 0.2695, 0.1769 | 48.46 | 20.48 to 24.50 | 25 / 498 |
| Novopangea | 0.1398, −0.3084, 0.5268 | 1.00 | 58.65 to 85.41 | 82 / 1,734 |

**Sensitivity and limits.** Extending NUVEL-1A instead gives +20 discrepancies of 478 and 1,696 km. A common rotation of the globe cannot change any station distance. Individual sites can have local motion, and the 25 pairs share ten sites on two plates. The [test](../models/clock.md) reuses exposed observations. GPS checks the starting derivative only. The files could represent simplified averages over an interval with unresolved changes of course. A successful forecast at +20 Myr could still start at the wrong speed.

**Clock check.** At +20 Myr the original files give separation changes of +8.59° and −2.44° for the [two interior points](scenarios.md), close to +8.61° and −2.36° from the two resolved tidal grids. The archive supplies the rotations for Aurica and Amasia directly. The cause of the failed Australian coastline fits remains unknown. The files establish the timing without relying on video frame counts. Agreement with the grids is a check on the reading of the files; the two products share a construction.

## Can a change of date explain the tidal maps?

**Conditional finding.** At today's relative velocity, the +20 Myr Pangea Ultima tidal map looks like roughly **13½ Myr** of motion between Australia and Antarctica. The Novopangea position stays **over 250 km away at every time from 0 to 25 Myr** under the same test. Changing the clock alone can explain only one of the two geometries. Both maps have explicit +20 labels. No evidence here justifies changing either date.

## Which velocities can be checked?

**Published inputs.** The [citation trail](tidal-sources.md#which-present-velocities) leads to [DeMets et al. (1994)](../../data/SOURCES.md#geological-angular-velocities). Their Table 1 gives Antarctic and Australian angular velocities relative to the Pacific, respectively (0.000689, −0.006541, 0.013676) and (0.009349, 0.000284, 0.016252) radians/Myr. Subtracting gives the Australia relative to Antarctica motion, consistent to table precision with the directly tabulated pole at 13.2°N, 38.2°E and rate 0.65°/Myr. The calculation uses that Table 2 row. A common frame spin cancels in this subtraction. Extrapolating two separate rotations in a hotspot frame can still change the relative endpoint.

**Attribution limit.** The original files establish the actual rotations. They give no derivation from the cited velocities. The tests below use only the [tidal grids](scenarios.md) to ask whether errors of timing, registration or composition alone could reconcile their geometry with steady motion.

## Where would the Antarctic point be?

**Calculation.** Track 80°S 90°E relative to Australia. The first two columns compare the map with a fixed relative angular velocity. The last two give conservative lower bounds on the position error after varying both pole and rate, allowing separate rotations and assigning 1° of error to each continental rotation. [Derivation](../models/clock.md) · [code](../../src/antarctic_drift/clock.py) · [tests](../../tests/test_clock.py) · [reproduction](../../README.md#reproduce-the-clock-test).

| Map and velocity | Point error at +20 | Whole rotation error at +20 | Minimum point error at +20 | Lower bound over 0–25 Myr |
|---|---:|---:|---:|---:|
| Novopangea, NUVEL-1A | 15.18° | 17.96° | ≥9.98° | ≥2.28° |
| Novopangea, ITRF2014-PMM | 15.52° | 18.28° | ≥10.28° | ≥2.27° |
| Pangea Ultima, NUVEL-1A | 4.28° | 4.41° | ≥0.63° | 0° |
| Pangea Ultima, ITRF2014-PMM | 4.45° | 4.58° | ≥0.84° | 0° |

**Timing.** In Novopangea even the nearest sampled nominal point is today's position. Refitting only eastern Antarctica leaves a lower bound above 2.26° throughout the interval (111.19 km per degree). Pangea Ultima lies close to the path: NUVEL-1A misses by 0.46° at +13.41 Myr. At +13.5 both models fit the **whole** relative rotation within 2°, also with the eastern refit. Both miss the point throughout +19 to +25 Myr. A 1 Myr clock error cannot account for the discrepancy under these assumptions.

**Fragility.** For Pangea Ultima the fitted Antarctic point travels just 8.67° in Australian coordinates. Even the minimum travel from the NUVEL-1A bound is 11.30° at +20. This leaves only 0.63° after the 2° allowance. Another degree of map error would erase the guarantee. The assumed Antarctic angular speed cap of 1°/Myr allows 20° in the common frame, compared with fitted grid rotations of 2.86° and 14.31° for Pangea Ultima and Novopangea. The grid frame could itself have moved. Increasing the cap to 2°/Myr removes the guarantee for Pangea Ultima, while Novopangea still misses by over 7.7° at +20. The test allows a pole change of 3° and a rate change of 0.03°/Myr around each published estimate. These are sensitivity ranges. They cannot cover arbitrary editing of continents or systematic registration error.

## Did the geological rates anticipate GPS?

**Evidence.** [NUVEL-1](../../data/SOURCES.md#geological-angular-velocities) predates all ten [station series](opening.md#how-fast-are-the-gps-stations-separating-now). It combined marine spreading rates over about 3 Myr, fault directions and earthquake slip vectors. It includes seismology, so it fails a strict requirement for geology alone. NUVEL-1A multiplied its velocities by 0.9562 following a revision of magnetic reversal ages. The authors already discussed differences with space geodesy (pp. 2191–2194). The [MIDAS data](../../data/SOURCES.md#station-velocities), fields 3–5 for the ten sites, start in the recalibration year or the following year and span 22–31 years. Only DUM1 and SYOG against TOW2 start entirely after the year of the revision. The original model preceded the first observations by about four years. A 3 Myr averaging interval gives no equivalent forecast lead.

**Calculated opening rates**, mm/yr. The observed median is 70.41. For the two published velocities, evaluate the instantaneous rate at today's station locations. For the [older stage](opening.md), retain its forecast endpoint and the same scoring rule.

| Estimate | Median rate | Median absolute error | Error omitting one site | Error on two later pairs |
|---|---:|---:|---:|---:|
| 38.1–20.1 Ma stage | 62.30 | 8.26 | 6.87–8.75 | 9.57 |
| NUVEL-1 | 72.32 | 1.97 | 1.47–2.08 | 1.27 |
| NUVEL-1A | 69.13 | 1.33 | 1.20–1.75 | 1.78 |

**Sensitivity.** Evaluating the old angular velocity at the same present station locations gives 8.12 mm/yr median absolute error. The location convention explains little of the difference.

**Inference.** Both published velocities improve on the older stage for this initial rate. Their ranking switches on the two later pairs. The subsequent station measurements are external to the original inversion, but this project already knew the results at these sites when choosing the comparison. The 25 pairs share stations, reference frame and one plate pair. Both NUVEL estimates share the same inversion. These data support the scale of the starting velocity. They cannot distinguish persistence for 13 Myr from a turn in the next few Myr. No additional geodesy is warranted for that question.
