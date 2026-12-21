# Do gaps in the ship surveys explain the rewind error?

**Result.** At about 11 Ma (C5o), rewinding today's Australia–Antarctica motion carries one magnetic stripe **43 km past its counterpart** (median across qualifying regions). With steady motion and a modern ridge shape, survey gaps alone produce less than 1 km of apparent overshoot. Adding errors in age, motion and position and extra bends in the ridge gives up to 10 km. At about 20 Ma (C6o) the regional coverage test fails. The results challenge constant motion over the last 11 Myr, conditional on the ancient ridge geometry and interpretation of the stripes. They give no deadline for a future change.

**Strongest caveat.** Removing [one corridor surveyed by air](replication.md) leaves too little coverage to pass the stricter test at C5o. The surveys checked cannot establish independent replication.

## Where do both sides have observations?

**Calculation.** [Design](../models/gaps.md) · [code](../../src/antarctic_drift/gaps.py) · [tests](../../tests/test_gaps.py) · [commands](../../README.md#reproduce-the-seafloor-rewind). The [original test](rewind.md) mostly projected beyond surveyed segments. Here every comparison falls between observations on **each** flank. Use [Cande & Stock's reversal picks](../../data/SOURCES.md#ross-sea), [Bird outlines](../../data/SOURCES.md#plate-footprints) for flank assignment and the [exposed spins](../models/rewind.md). No geological fit enters. The primary age and spin are the file age and ITRF2014-PMM. The range combines all [age choices](../models/gaps.md), 12 spins and both gap limits. Distances are along the opening direction. Negative means overshoot.

| Reversal | AU / AN picks | Overlap km, 100 / 50 km gap limits | Median km at 100 / 50 | Range of medians, km |
|---|---:|---:|---:|---:|
| C2Ay | 48 / 50 | 843 / 496 | −6.4 / −4.4 | −7.8 to −3.0 |
| C3Ay | 70 / 66 | 1,209 / 669 | −7.1 / −4.0 | −17.5 to −1.6 |
| C5o | 63 / 63 | 1,254 / 586 | −42.8 / −45.2 | −52.9 to −33.7 |
| C6o | 57 / 49 | 789 / 69 | −130.6 / insufficient | −130.6 to −80.0 at 100 only |

At C5o the six qualifying 600 km bands have primary medians from −49.2 to −33.9 km. With 50 km gaps only three qualify, all at negative x (the eastern part of the survey). Even the least negative individual band across all cases gives −27.1 km. C5o alone passes the [regional test](../models/gaps.md). At C6o the stricter limit leaves only one qualifying band under the primary assumptions and none in four cases. Counting nearby interpolated cells as independent evidence would hide that loss of coverage.

## Could a common ridge yield those results?

**Simulation.** Sample a shifted copy of the [mapped boundary](../../data/SOURCES.md#plate-footprints) at the observed gaps. Generate steady motion and score at the primary settings, 100 km limit. [Stress cases](../models/gaps.md#implementation-and-sensitivity-assumptions) also perturb curvature, pick positions, outward displacement, age and spin. Ranges are across simulated medians in km.

| Reversal | 601 shifts alone | Stress cases | Stress range | Stress cases passing the 20 km and regional criteria at 100 km |
|---|---:|---:|---:|---:|
| C5o | −0.2 to +0.2 | 2,196 | −10.0 to +15.2 | 0 |
| C6o | −2.3 to +0.8 | 2,928 | −61.2 to +8.9 | 1,465 |

No case reaches the observed primary overshoot. The C6o results illustrate why checking several timescales matters: the [file age](rewind.md) and [GTS2020](demets-ages.md) differ by 0.596 Myr. The trials share a boundary and sampling. The counts give no probability of steady motion.

**Unknown offsets.** A segmented trace can exactly pass through all the rewound picks by zigzagging between the surveys. At C5o, in the primary coordinates, joining them in order requires 4,552 units of [summed variation along flow](../models/gaps.md#implementation-and-sensitivity-assumptions) against 1,754 for the modern boundary in the surveyed span. Allow ±5 in each coordinate and a 10 km reversal of order across flow. The lower bound is still 2,054 across all tested ages and spins, above the largest corresponding modern total of 1,801. With ±10 and no reversal of order the bound falls to 1,652. That last comparison is inconclusive. A lower bound below the modern value does not establish a fit.

**Interpretation.** The discrepancy survives removal of line extrapolation and the tested survey gaps. The modern map can miss short offsets. An ancient ridge could be rougher, could overlap itself or could be sampled selectively. A coherent shift in reversal identification or navigation would evade independent pick jitter. The [archive](rotation-sources.md) cannot identify independent cruises or constrain those errors jointly. The four ages share one plate pair and nested time intervals. This is a development result on an exposed catalogue. It supports an independent check before drawing any physical conclusion about persistence.
