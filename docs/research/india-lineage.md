# Which Indian Ocean rotations supply a distinct comparison?

**Assessment.** [Vaes et al. Table S1](../../data/SOURCES.md#paleomagnetic-coverage) changes several fitted rotations at the two fast events in the [historical test](turn-scale.md). The strongest source change around 44–46 Ma is India relative to Somalia. The Australia–Antarctica link still uses the same poles. Around 68 Ma the Indian path uses a different Capricorn reconstruction from Matthews, but the [earlier local comparison](turns.md) already sampled that series. Treat the results as sensitivity to the chosen sources.

## What the files show

Filter [Matthews and Merdith](../../data/SOURCES.md#reconstruction-proxies) by moving and fixed IDs (first and sixth columns), ignoring disabled rows. The two files agree on the Indian paths in these windows. Compare with the S1 plate IDs in columns C and H, ages and rotations in D–G and sources in K. The [code](../../src/antarctic_drift/turn_scale.py) lists the exact row ranges used for the calculation.

| Link | Matthews and Merdith | Vaes S1 |
|---|---|---|
| India (501), 34–54 Ma | Fixed to Capricorn (511), which rotates against Antarctica (802, Royer & Chang) until 40.1 Ma, then Africa (701, Cande et al.) | Direct to Somalia (709) through 59.237 Ma, [DeMets & Merkouriev](https://doi.org/10.1093/gji/ggab295), rows 198–243 |
| Antarctica to Africa, 34–54 Ma | [14.8 Myr gap](opening-lineage.md) from 33.1 to 47.9 Ma | To 701 through 51.724 Ma, then to 709 using Cande & Patriat Table 2, rows 354–406 |
| Australia (801) to Antarctica | Cande & Stock then a Whittaker attribution at 43.8 Ma | Same transition at 43.45 Ma, rows 342–343. The 43.45, 46.24, 53.90 and 62.28 Ma poles match the other files at 43.8, 46.3, 53.3 and 60.9 Ma respectively. The C20o–C24o duration changes from 9.50 to 10.45 Myr. |
| India, 58–78 Ma | Through Capricorn to Antarctica (Gibbons et al.) | Changes parent at 59.237 Ma. Fixed to Capricorn with the Bull et al. offset from there through 83.65 Ma (rows 244–245). Capricorn to Antarctica uses a crossover followed by Cande & Patriat Table 3 (rows 275–283). |
| Americas and Eurasia | Müller et al. on the Atlantic legs from North and South America to Africa in the older window, Gaina et al. among the Eurasia to North America sources | Also Müller et al. for North America to NW Africa and South America to South Africa (rows 26–38, 105–112). Eurasia to North America uses Vissers & Meijer and Srivastava & Roest (rows 163–170), including chron midpoints. |

## Why the largest changes remain uncertain

**Smoothing and shared observations.** The S1 Antarctica–701 rotations match [DeMets et al. Table 3](../../data/SOURCES.md#marine-relative-motion) with sign reversed. At C20o the pole is (0.78°, 327.82°, 8.286°) versus (0.14°, 327.89°, 8.383°) from Table 2 in the same direction. Table 3 smooths the sequence jointly. The [archive audit](demets.md) also found Cande-derived cruise labels on all reversal crossings at C21o, C22o and C23o. A prediction starting at any of those ages would need to exclude younger observations from the fit. Survey overlap and smoothing of the separate India–Somalia series remain unresolved.

**African reference.** S1 rows 323–324 hold Somalia fixed relative to South Africa for ages older than 19.535 Ma. DeMets et al. §5.4 report 109 ± 38 km of divergence from 40 to about 26 Ma under an [assumption about Antarctic rigidity](marine-lineage.md). The S1 paths through both African blocks omit this possible motion.

**Crossover.** At 59.237 Ma the Capricorn–Antarctica rotation in row 275 is (13.595°, 14.85°, −38.377°). The [Cande & Patriat Table 3](../../data/SOURCES.md#marine-relative-motion) C26y fit at 58.959 Ma is (11.77°, 18.89°, −39.64°) in that direction. The rotations differ by 3.162° across these different ages and sources. Comparing each with the S1 C27y pole in row 276 gives 6.303° in 3.041 Myr versus 4.178° in 3.319 Myr, using the [angular distance](../models/turns.md#calculation). This is a source sensitivity. The actual discontinuity between S1 paths at 59.237 Ma is only 0.019°. Any 58–68–78 Ma comparison spans the join, so its change cannot be attributed to physical acceleration alone.

**Dates.** S1 row 389 assigns 41.18 Ma to the Antarctic C19 rotation. The [original midpoint](demets-ages.md) is 41.105 Ma. Row 347 assigns 71.69 Ma to C32n.1n on the Australian link, while rows 280 and 403 use 71.451 Ma on the other two links. Even younger ages differ: for example S1 row 378 uses 25.304 Ma while DeMets Table 1 puts the old edge at 25.987 Ma. The [chronology check](../models/turn-scale.md) uses S1 as supplied and changes the clock jointly. It leaves such differences between links unresolved.
