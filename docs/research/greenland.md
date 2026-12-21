# Greenland cannot distinguish these two spreading forecasts

**Decision.** I stopped before GPS scoring. Halving the slower of Greenland's two opening rates and halving any rate below 15 mm/yr give exactly the same predictions. No choice of GPS stations, marker or ice correction could give one rule lower error than the other on those predictions. This comparison fails the [criterion for using the competing ridge](../models/greenland.md). The result leaves open whether competition matters in nature.

## What the marine observations resolve

[Code](../../src/antarctic_drift/greenland.py), [inputs](../../data/SOURCES.md#greenland), [commands](../../README.md#reproduce-the-greenland-comparison). These are estimates of local opening normal to the magnetic stripes. The two widths in each row come from rocks on opposite sides of the original axis. Adding the widths avoids using subsequent widening of the basin to infer the earlier rate.

| Boundary | C21o–20o width, Greenland + opposite flank (km) | Full rate ± nominal SD (mm/yr) | Both rules (mm/yr) | Full, C22o–20o | Full, C21o–20o on CK95 |
|---|---:|---:|---:|---:|---:|
| Labrador Sea | 32.90 + 22.18 | 14.06 ± 1.58 | 7.03 | 14.08 | 13.38 |
| Reykjanes | 39.39 + 51.92 | 23.31 ± 0.51 | 23.31 | 25.49 | 22.18 |

**Sensitivity.** Any threshold above the lower rate through the higher one gives the same split (roughly 14.06–23.31 mm/yr for the main window). The fixed threshold lies inside all three intervals. Its margin over the main Labrador estimate is smaller than one nominal standard deviation. Actual rates might place the two rules on different sides of that threshold. The standard deviations assume independent picks, fixed directions and exact ages; correlated errors could be large.

**Survey dependence.** The [Gaina et al. archive](../../data/SOURCES.md#greenland) has three plate codes despite the two names in the file titles. I used the numeric survey field after the uncertainty, or the following string where a decimal precedes a cruise name. The same tag, `8585001`, supplies 7/8 and 5/9 of the Greenland picks in Labrador at C20o and C21o, and 17/22 at each age on the other side of Greenland. Deleting it leaves a single point in the first group, failing the minimum coverage criterion. Omitting any other single tag leaves 13.50–14.85 and 22.14–23.75 mm/yr respectively. The tags suggest shared surveying; physical track identities are unverified.

**Lineage.** All 195 retained locations across the three ages occur in the Atlantic magnetic catalogue under Gaina et al., at the old edges of C20n, C21n or C22n (match by chron, latitude and longitude at four decimals). The catalogue repeats the observations. [Matthews and Merdith](opening-lineage.md) cite the same study. The [pick notes](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/AtlanticOcean/readme.Gaina++_2002_EPSL.txt) describe synthetic profiles using field and paleopole models. Rigid rotation of either plate leaves its measured width unchanged. This property cannot remove information used by the original interpreters when selecting anomalies or rejecting points. The eastern windows also combine segments whose strikes may differ. These estimates alone do not establish either historical plate rotation.

**Forecast implication.** Even an accurate prediction of low modern Labrador opening would leave the [Antarctica–Australia reversal](scenarios.md) unresolved. The [station assessment](greenland-gps.md) also shows why a small residual velocity would be hard to interpret. To isolate competition would require independent systems where the rules make different predictions, including cases with rapid opening on both sides. This case provides no basis for selecting a damping factor or assigning a probability of reversal.
