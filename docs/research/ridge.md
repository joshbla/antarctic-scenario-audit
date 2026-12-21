# A slowdown helps in the early part of the ridge record

**Decision:** neither modification of constant velocity passed the [development test](../models/ridge.md). Decay reduced the average error substantially, but the entire win count came from the four oldest forecast origins. Uncertainty shrinkage gave a small average gain that reversed on western targets. Keep constant velocity as a comparator; neither result establishes how Antarctica moves in an absolute frame.

## Evidence

Run `uv run --locked python -m antarctic_drift.ridge` with the [pinned archive](../../data/SOURCES.md) as in the [README](../../README.md). The [fits](../models/hellinger.md) reproduce all 12 archived rotations from picks to within 0.000024°. The primary experiment uses 29 overlapping forecast pairs at nine issues, C33o through C21o. The following are means of issue means. Lower is better. Units are weighted residual sum per remaining degree of freedom except the last row, which is mean displacement in km against target fits on 25 pairs. The decay column includes uncertainty shrinkage. Raw decay alone scored 61.01 in the primary comparison.

| Check | Fixed position | Constant velocity | Shrinkage | Decay |
|---|---:|---:|---:|---:|
| Magnetic targets | 284.16 | 111.73 | 109.16 | 59.05 |
| 3 to <10 Myr | 219.87 | 70.53 | 67.14 | 39.09 |
| 10 to 20 Myr | 425.25 | 197.43 | 194.11 | 90.51 |
| Crossing reported changes | 366.01 | 159.17 | 155.04 | 71.71 |
| Other | 155.62 | 31.42 | 31.53 | 30.58 |
| West | 218.86 | 104.70 | 105.24 | 93.56 |
| East | 408.87 | 129.78 | 125.42 | 39.06 |
| GTS04 | 284.16 | 101.00 | 98.10 | 57.72 |
| CK95 | 284.16 | 114.77 | 111.91 | 66.18 |
| C32y age | 284.16 | 114.63 | 112.20 | 72.32 |
| Include fracture-zone targets | 121.59 | 50.44 | 49.30 | 27.20 |
| All input fits (34 pairs) | 276.98 | 102.83 | 100.43 | 57.92 |
| Target-fit distance (km) | 209.03 | 126.33 | 124.58 | 84.40 |

Decay beat shrinkage at C33o, C33y, C32Ay and C31y and lost at every subsequent issue (4/9 wins; 4/10 with full inputs). Deleting each chron in turn, the mean score difference ranged from −77.13 to −19.15. Shrinkage beat constant velocity at 7/9 issues with a deletion range of −4.49 to −0.02. The 10 km screen changed no magnetic targets, consistent with the [proximity audit](marine-lineage.md). Windows, cruises and geological events are shared. The deletion check cannot turn one slowdown into four independent events.

## A numerical failure that changed the decision

After the initial scoring run, the distance check exposed a bad minimum for C23o after removing three shared sections. The initial fit gave a loss of 43.477 and the mean distance for persistence exceeded 1100 km. That run favoured decay at 6/9 issues. Leaving one section out of initialization at a time and fitting **all** retained points found loss 38.550, changing the decision. The [regression test](../../tests/test_hellinger.py) checks the lower minimum. Repeating those starts at every primary fit found no further improvement to six decimals. The restart rule uses only same-chron data and selects on training loss. This repair followed score inspection; results remain exploratory. A projected great-circle misfit can stay small for very poor spatial predictions because the fitted line can turn or slide along strike.

## Interpretation

[Cande and Patriat](https://doi.org/10.1093/gji/ggu392), Figs 13–14, report falling spreading rates from C34y to C31y and sensitivity to the timescale. This makes the early cluster plausible even if the later velocity has no general tendency to decay toward zero. The [DeMets archive](demets.md) provides a way to test performance on a younger interval and to separate surveys. This development comparison gives no calibrated extrapolation beyond 20 Myr or into future latitude.
