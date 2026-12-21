# Could noise explain the 40 Myr result?

**Decision: keep the younger targets sealed and test relative motion separately.** Ordinary study scatter can occasionally make damping look useful under steady motion. At the observed scale of scatter it struggled to reproduce the size of the errors. A hypothetical bias shared by studies of similar ages changed the outcome. Its size and time structure are unknown, so this test cannot identify a physical decay time.

All calculations below use [the design](../models/pole-noise.md), [pinned inputs](../../data/SOURCES.md) and [`pole_noise.py`](../../src/antarctic_drift/pole_noise.py). Run the [README commands](../../README.md#reproduce-the-magnetic-hindcasts) for the complete output. The six overlapping forecasts use the [same study exclusions](../models/magnetic-hindcast.md) as the original comparison. P holds position, V continues observed velocity, D lets it decay over 20 Myr, and S reduces it once according to estimated uncertainty, then continues at that speed. All errors are absolute marker latitude differences in degrees.

## What the observations show

Scatter within training bins gives component SDs of 5.28°, 5.69° and 5.65° for Vaes, Merdith and Matthews (42 nominal degrees of freedom per component). With the rounded 5° working value, S keeps 76–91% of the velocity. D travels only 36–38% of V's distance. The distinction matters at individual origins:

| Issue Ma | Vaes P | V | D | S | Merdith D / S | Matthews D / S |
|---:|---:|---:|---:|---:|---:|---:|
|160|15.95|3.20|0.77|3.22|3.48 / 4.34|3.48 / 4.34|
|180|27.57|49.80|35.47|45.10|33.59 / 44.96|33.59 / 44.96|
|200|7.31|35.01|17.34|28.45|18.08 / 28.74|18.08 / 28.74|
|220|11.74|9.54|4.04|7.10|2.91 / 12.57|3.14 / 12.14|
|240|22.70|6.34|16.77|8.72|22.59 / 16.73|21.88 / 15.69|
|260|17.62|3.22|9.68|1.38|7.60 / 5.82|7.57 / 5.67|
|Proxy MAE|17.15|17.85|14.01|15.66|14.71 / 18.86|14.62 / 18.59|

At 180 and 200 Ma even P beats D. At 240 and 260 Ma S beats D in every circuit. Averaging individual study errors within each origin gives D / S of 14.67 / 16.09, 15.45 / 18.78 and 15.33 / 18.51. For the [only direct Antarctic cluster](magnetic-results.md), Vaes S scores 14.17° against the pooled target and 13.97° across individual studies; D scores 3.03° and 10.14°, P scores 4.67° and 7.67°.

Two sensitivities weaken the proxy result:

- Dropping [ambiguous blocks 290 and 291](magnetic-results.md) changes the pooled Vaes comparison to D 16.33°, S 15.19°. At 160 Ma, the latest bin loses half its studies and D's error jumps from 0.77° to 11.62°. In the other circuits D still leads S by 0.22° and 0.13° overall.
- Doubling the assumed error in S gives pooled MAEs of 13.25°, 14.78° and 14.56° on the common set. The maximum absolute difference from D is 0.76°. Halving it gives 16.85°, 21.78° and 21.48°. The stronger shrinkage could equally follow from halving the assumed velocity scale. These are development comparisons with no independent tuning data.

## What known motion can reproduce

Each row below represents 4,000 synthetic histories (seed 802 for the sequence). The screen requires D to beat P and V by at least 1° on average in every circuit and remain ahead on deleting any one origin. The stricter column also requires at least the measured Vaes advantages over P and V (about 3.14° and 3.84°) and P error (17.15°). It checks three summaries, with no requirement to match the exact path or errors at each origin. The last column gives the percentage of histories with smaller MAE for D than S in Vaes / Merdith / Matthews. S always assumes 5° independent study error here.

| Motion (°/Myr) | Study SD | Shared SD | Pass screen | Also reach observed thresholds | D beats S (%) |
|---|---:|---:|---:|---:|---:|
|Steady 0.25|5|0|222|0|58 / 73 / 71|
|Steady 0.5|0|0|0|0|0 / 10 / 10|
|Steady 0.5|5|0|145|0|19 / 27 / 27|
|Steady 0.8|5|0|2|0|1 / 3 / 3|
|Steady 0.5|10|0|488|165|60 / 61 / 61|
|Steady 0.5|5|5|614|296|74 / 73 / 73|
|Steady 0.5|5|5 shifted|292|65|44 / 47 / 47|
|20 Myr memory|0|0|142|6|76 / 82 / 81|
|20 Myr memory|5|0|142|11|86 / 86 / 86|
|20 Myr memory|5|5|142|37|94 / 93 / 93|

The screen passes almost equally often for steady 0.5 and the finite-memory control at 5° study error alone (145 vs 142). Even the latter rarely reaches the observed thresholds. With that error model, D vs S gets the right sign for finite memory in about 86% of histories but only 73–74% for steady motion under the alternative circuits. This fails the 80% criterion across circuits. Monte Carlo standard errors for single proportions are at most 0.8 percentage points, from √[p(1−p)/4000]. Circuit results share the same simulated observations.

At steady 0.5, mean Vaes V error rises from 0.99° without noise (window averaging and timing) to 7.44° with study error alone and 17.91° with an additional shared 5° error. The latter shifts whole training bins, so adding studies cannot average it away. A post hoc check moved the bias boundaries by 10 Myr, splitting training bins and aligning with target windows. V error then fell to 12.11°, and the number reaching all thresholds fell from 296 to 65. The threshold counts depend strongly on this arbitrary alignment. [Shared ages and rotations](transfer-lineage.md) motivate checking correlated error but supply no estimate of a bin-wide bias.

These controls concern a single great circle and one anchor geometry. The finite-memory process can reverse direction and has smaller typical net displacement than the steady case (Vaes P MAE 9.24° vs 15.71° at 5° study noise). Thus even successful classification could exploit displacement scale. Real changes in apparent pole motion, transfer errors and age uncertainty remain possible in combination. The next useful comparison needs observations whose shared errors can be constrained independently.
