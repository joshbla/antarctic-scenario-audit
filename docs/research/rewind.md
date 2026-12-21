# How far back does steady motion fit the seafloor?

**Follow-up.** Comparing [only bracketed portions](gaps.md) preserves the 11 Myr discrepancy but leaves inadequate coverage at 20 Myr. The [survey check](replication.md) shows how much the 11 Myr test depends on one corridor.

**Finding.** Run today's measured motion between Australia and East Antarctica backwards for 10.949 million years. Even the closest two surveyed points on that magnetic stripe miss by **27.4 km**. At 20.131 million years the closest miss is **36.0 km**. Gaps between ship tracks can contribute to both distances. The signed line comparison suggests too much opening at both ages, across all tested chronologies, station deletions, frames and neighbourhood sizes. It depends heavily on extrapolating the stripes beyond observations. Treat this as evidence against steady motion over the past 11 Myr, with the magnitude of the error unresolved. It gives no date for a change and no deadline for a future one.

## Measured discrepancies

**Calculation.** [Code](../../src/antarctic_drift/rewind.py) · [tests](../../tests/test_rewind.py) · [commands](../../README.md#reproduce-the-seafloor-rewind). The [magnetic picks](../../data/SOURCES.md#ross-sea) mark reversals on both sides of the Southeast Indian Ridge. The [present velocity](../../data/SOURCES.md#station-velocities) comes from the ITRF2014 plate motion model (PMM), with a separate estimate from the same ten GPS stations as in the [opening comparison](opening.md). No magnetic points enter the extrapolation. The [geological rotations](opening-lineage.md) select flanks and neighbouring points for the local lines. They also supply an in-sample comparison. The plate history and magnetic catalogue were already exposed.

Signed cross-line distances in km, median of 10° longitude bin medians. Negative means too much opening. Primary: Australia moving, Antarctic frame, two neighbours within 100 km, ages from the file. Range includes the reversed roles, 50 km cutoff, three sets of ages and all velocity estimates. The final column measures the gap between two reconstructions of 80°S 90°E in Australian coordinates (PMM versus geological), a different quantity from the stripe mismatch.

| Reversal | Age, Ma | Moving picks used | Geological | PMM | Ten sites | Range | Marker gap, km |
|---|---:|---:|---:|---:|---:|---:|---:|
| C2Ay | 2.581 | 43 | 0.4 | −4.1 | −3.7 | −6.7 to −3.6 | 4.7 |
| C3Ay | 5.894 | 59 | −0.6 | −7.2 | −5.2 | −17.3 to −3.9 | 5.7 |
| C5o | 10.949 | 56 | 0.8 | −44.0 | −43.0 | −54.4 to −36.8 | 60.7 |
| C6o | 20.131 | 51 | 2.2 | −117.1 | −109.6 | −157.3 to −77.6 | 201.1 |

At C5o all six primary bins from 80–140°E have medians between −50 and −38 km. At C6o the westernmost bin gives −74 km and the 120–130°E bin gives −164 km. Switching to Australia fixed moves the overall primary C6o median to −154 km. Both older ages pass the [screen for large discrepancies](../models/rewind.md). The alternative ages use [GTS2012](demets-ages.md) and [nominal knots](opening-lineage.md). The age and velocity choices alone put the C5o marker gap at 57–69 km and C6o at 180–207 km, conditional on the geological fit.

**Review check.** Only **5 of 56** primary PMM projections at C5o fall between the two observations defining the comparison line, and **0 of 51** at C6o. The −44 and −117 km medians depend on how those lines continue. To reproduce the count, take the two nearest fixed picks a,b to each moving pick at the geological fit, as in [normals](../../src/antarctic_drift/pick_shifts.py). For each retained site let n be its unit line normal and p its PMM position. Count `(n·(a × p))(n·(p × b)) ≥ 0` (all arcs here are local). The same counts for C2Ay and C3Ay are 26 of 43 and 40 of 59.

## Does the result depend on the geological matching?

**Follow-up after scoring.** Drop the geological rotations, flank labels, regional bins and fitted lines. Rotate each archived pick both ways and keep the shortest distance to **any** point of the same chron. Even an accidental match counts. At full PMM speed the closest approach anywhere is **27.4 km** at C5o (126 picks) and **36.0 km** at C6o (106 picks). At each age at most two picks come within 20 km in any one age–spin combination tested at full speed. Median nearest distances in km:

| Reversal | 90% PMM | 95% PMM | Full PMM | Full speed across ages and spins |
|---|---:|---:|---:|---:|
| C2Ay | 34.3 | 9.7 | 9.4 | 9.4–10.9 |
| C3Ay | 38.6 | 19.0 | 11.3 | 10.8–19.3 |
| C5o | 36.8 | 11.9 | 46.6 | 40.0–54.3 |
| C6o | 37.4 | 80.6 | 136.2 | 108.7–137.9 |

**Interpretation.** Simply reducing the rate can bring many more old points into proximity at the same sampling density. The factors were tried after seeing the discrepancy. They are unsuitable as forecast corrections. This check is sensitive to gaps in sampling along a continuous stripe. Two perfectly coincident stripes can have widely separated survey crossings.

**Limits.** The [catalogue](rotation-sources.md) lacks segment and cruise identifiers usable for validation. Lines through two points may span offsets between segments, especially when the rewind moves a point far from the fitted line segment. Navigation bias, reversal identification, spreading outside the ridge axis and distributed deformation could affect the picks. The check has no joint bound on those errors or on the geodetic spin. PMM and MIDAS can share stations. Four nested intervals on one surviving plate pair cannot give a frequency of change or establish better forward prediction. Treat the [modern continuation](opening.md) as a conditional scenario, with the observed historical discrepancy as a stress test.
