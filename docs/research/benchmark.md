# Does a change in slab pull improve a position forecast?

**Decision.** Keep recent motion as the baseline. A model using changes in the estimated pull of sinking plates gives a smaller average error at 50 Myr, but its Antarctic advantage depends on one starting date. Neither learned forecast passes the [selection rule](../models/benchmark.md). All errors below measure agreement with reconstructed history. Other plate pairs can share Antarctic boundaries and rotation links, even with Antarctic pairs excluded from training. Independent observational skill remains unverified.

## Historical comparison

**Calculation.** Use [Müller rotations and trench geometry](../../data/SOURCES.md#subduction-initiation) at successive forecast origins from 100 Ma to the lead time, spaced 10 Myr apart. Fit the amount of motion retained and the response to changes in trench geometry using older intervals on other plate pairs. The Antarctic plate is excluded from fitting. At each origin, score the forecast positions of seven continental markers in other plates' coordinates, then examine the East Antarctic marker relative to Australia separately. [Implementation](../../src/antarctic_drift/benchmark.py) · [tests](../../tests/test_benchmark.py) · [reproduction](../../README.md#reproduce-the-historical-forecast-benchmark).

Mean errors in km. The two continuation columns refer to the duration used to estimate the starting velocity. Statistical scales the 10 Myr velocity. Physical also includes the estimated change in pull.

| Sample | Lead, Myr | Cases | Fixed | Continue 10 | Continue 20 | Statistical | Physical |
|---|---:|---:|---:|---:|---:|---:|---:|
| All directions | 10 | 384 | 423 | 150 | 175 | 149 | 152 |
| All directions | 20 | 342 | 848 | 393 | 428 | 379 | 387 |
| All directions | 50 | 252 | 2,110 | 1,411 | 1,430 | 1,335 | 1,293 |
| East Antarctica in Australia | 10 | 10 | 324 | 109 | 133 | 116 | 119 |
| East Antarctica in Australia | 20 | 9 | 624 | 280 | 340 | 310 | 310 |
| East Antarctica in Australia | 50 | 6 | 1,382 | 1,115 | 1,045 | 1,128 | 1,012 |

For the 10 Myr continuation the all-direction median and 90th percentile errors are 94 and 381 km at +10, 246 and 951 at +20, and 1,028 and 3,177 at +50. Each lead covers different intervals. The errors combine real changes with interpolation, measurement and reconstruction choices. They cannot set probabilities or prediction intervals for Earth.

## Why the longer lead looked promising

**Sensitivity.** For East Antarctica at +50, using the second marker gives 1,017 km mean error for the physical forecast against 1,046 for the better continuation. Changing the scoring circuit to [Vaes](india-lineage.md) gives 992 against 1,020. Moving both trench snapshots 1 Myr earlier gives 986 against 1,045. All three favour the physical estimate on average.

The six starting dates explain the fragility. For the forecast from 50 Ma to today the physical model cuts the miss from 2,507 to 1,991 km compared with continuing the preceding 20 Myr. From 90 Ma it increases the miss from 86 to 356 km. Omitting the 50 Ma start leaves the physical model **64 km worse** on average than the better continuation. In the all-direction sample its mean advantage over the statistical model also disappears without that start. The 50 Myr windows overlap by 40 Myr between neighbouring dates. Even the apparent repetitions involve many of the same events.

**Missing data.** At the primary dates India lacks resolved area at 30, 40 and 140–190 Ma, South America at 150–190 and Antarctica at 170–190. The older maps also lose India at 21 Ma; the all-direction +10 sample falls to 372, confounding timing with sample selection. Unassigned boundary length ranges from 0 to about 19,495 km on the primary maps and 0 to 29,846 km on older maps. Even a resolved plate can acquire or lose a long trench by [reassignment](slabs.md). This limits inference about actual forces. A change in the pull estimate can also follow a change of motion, and the present experiment cannot identify causal direction.
