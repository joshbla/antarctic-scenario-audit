# From Pacific volcanoes to East Antarctica

**Assessment.** The [test](../models/pacific.md) uses the relative chain Pacific (901) → Marie Byrd Land (804) → East Antarctica (802). The younger comparison is a plausible proxy, conditional on the West Antarctic correction. The development fit relies on extrapolated motion. This audit found no continuous marine record for the full interval. The calculation never uses an absolute plate rotation.

## Evidence for the selected links

The following observations come from the [pinned rotation files](../../data/SOURCES.md), filtering for moving/fixed pairs `901/804` and `804/802`. The relevant rotations are shared by Matthews and Merdith. Comparing those models would give little information about the uncertainty of this transfer.

- **Pacific to West Antarctica.** Matthews cites [Croon et al.](https://doi.org/10.1029/2008GC002019) through 43.8 Ma, then Wright et al. (see [Paleogene reconstruction](https://doi.org/10.1130/G36303.1)). Marine anomalies and fracture zones constrain this link. The file has knots at 0, 10.9, 20.1, 33.1, 40.1 and 43.8 Ma; 33.1 is labelled interpolated. The two origins are knots. At each origin the training calculation uses only ages at or older than that knot on this edge. Per-pick sharing and smoothing in the source fits remain unchecked.
- **West to East Antarctica.** Matthews fixes 804 to 802 from 0 to 26.55 Ma. The next two rotations (1.33° at 30.94 and 4.48° at 40.13 Ma) cite [Granot et al.](https://doi.org/10.1029/2012GL054181), combining constraints from the West Antarctic rift and Southeast Indian Ridge. Older knots at 53.3, 61.1, 65 and 71.1 Ma keep the 40.13 Ma axis and increase the angle to 4.8°, 6.2°, 7° and 7.5°. Their annotations say “Angle Increased”. Whether hotspot fits influenced those increases is unverified. [Granot & Dyment](https://doi.org/10.1038/s41467-018-05270-w) place the onset of Adare Basin spreading around 43 Ma. The development training window extends well beyond it.
- **Younger complication.** Granot & Dyment infer motion between about 26 and 11 Ma, including a constraint from Terror Rift extension. Their three-plate closure corrects for Macquarie motion at about 6 Ma. This challenges the identity assumption used here, but substituting their fit into training at 20.1 Ma would import younger evidence. The locked sensitivity in the test removes *all* West–East motion; it cannot resolve the size of this younger correction.

## How local differences propagate

Calculated examples: apply the two rotations on the West–East edge separately to the same unit vector, measure the great-circle distance between the images on a 6371 km sphere. These are example directions in the input coordinates of that edge, not reconstructed Pacific sites.

| Pair | Adare (70°S, 173°E) | Hawaii (19.55°N, 155.52°W) | Louisville (50.44°S, 139.15°W) |
|---|---:|---:|---:|
| Matthews 40.13 to 71.1 Ma extrapolation | 101 km | 323 km | 195 km |
| Vaes Table S1 rows 435–436, 40.07 to 43.45 Ma | 40 km | 482 km | 230 km |

For reproduction, the first pair uses (latitude, longitude, angle) = (−85.87, −139.51, 4.48) and (−85.87, −139.51, 7.5) in degrees. The second starts with the same first pole and ends at (−18.15, −17.85, 1.70) in [Table S1](../../data/SOURCES.md). A change in source and pole across that short interval can have a disproportionate effect at distant sites. Avoid treating the interpolated Vaes circuit as an independent continuous validation path across the change.

**Alternatives and limits.** Tasman Sea spreading ([Gaina et al.](https://doi.org/10.1029/98JB00386)) and Australia–Antarctica spreading ([Whittaker et al.](https://doi.org/10.1002/ggge.20120)) might constrain older stages if Lord Howe Rise moved with the Pacific. Relative motion within the southwest Pacific is itself uncertain ([Matthews et al.](https://doi.org/10.1016/j.earscirev.2014.10.008)). Choosing a circuit by its agreement with the tested tracks risks circularity. This audit used the Granot & Dyment full text, rotation tables, [GSFML](https://www.soest.hawaii.edu/PT/GSFML/HELL/index.html) inventories and abstracts or metadata for the other papers. Chron timescales and radiometric calibrations have not been reconciled.
