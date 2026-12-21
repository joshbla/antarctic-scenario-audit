# Which Antarctic latitude would have counted as a hit?

**Decision:** Keep the younger observations reserved. The magnetic test cannot yet identify the best motion model. In particular, the only direct development cluster favours a decaying velocity at 40 Myr **only after averaging**. Scored separately, two studies favour holding position and the third favours constant velocity. This happens under all three circuits.

Sources for all calculations: [pinned inputs](../../data/SOURCES.md), [development design](../models/magnetic-hindcast.md) and [`magnetic.py`](../../src/antarctic_drift/magnetic.py). Run the [README commands](../../README.md#reproduce-the-magnetic-hindcasts) for each origin, leave-one-out ranges, mean ages and study counts. All errors are absolute latitude differences in degrees at the point now at 80°S, 90°E. P holds the latest estimate, V continues constant pole velocity, D lets velocity decay over 20 Myr. No targets younger than 100 Ma entered the analysis.

## The direct check

Only [one cluster](coverage.md) on plate 802 qualifies. For the forecast issued at 220 Ma for 180 Ma using the Vaes circuit, P predicts 58.94°S, V 37.66°S and D 51.23°S. A post hoc check substituting each study for the mean gives:

| Table S2 target | Marker latitude | P error | V error | D error |
|---|---:|---:|---:|---:|
| 384, Northern Victoria Land | 63.14°S | 4.20 | 25.48 | 11.91 |
| 385, Gair Mesa | 58.79°S | 0.15 | 21.13 | 7.56 |
| 397, Northern Prince Albert Mountains | 40.27°S | 18.67 | 2.61 | 10.97 |
| Mean pole | 54.27°S | 4.67 | 16.61 | 3.03 |

Averaging the three individual absolute errors instead gives **P 7.67°, V 16.41°, D 10.14°**. Merdith gives 8.74°, 21.44°, 10.05° and Matthews gives 8.74°, 20.97°, 9.98°. The order of averaging and scoring changes the winner. The two scores answer different questions: predicting the pooled pole's latitude or predicting a study's estimate. The experiment cannot settle which represents the actual motion better.

The three origins 200, 220 and 260 Ma all predict this same cluster at different leads. Against its mean the Vaes errors (P, V, D) at 20 Myr are (5.20, 22.00, 13.76) and at 80 Myr (18.33, 20.27, 9.67). These are three uses of one target. The separate rows also share age assignments. The individual check diagnoses sensitivity; individual studies may undersample field variability.

The split is plausible in the source data. [Lanza and Zanella, abstract](https://doi.org/10.1111/j.1365-246X.1993.tb06983.x) report a 15-site cluster near 48°S, 226°E, consistent with the **pole** in row 397, and seven displaced site poles which they interpret as possibly transitional. The [lineage audit](transfer-lineage.md) describes a different interpretation of Jurassic pole groups and an unresolved Gair Mesa longitude difference. Using the abstract's 227.7°E instead of 222.7°E in row 385 moves its marker latitude to 58.32°S (`marker_latitude(unit_vector(-66.4, 227.7))`). That change alone leaves P closest. The experiment uses the archived pole coordinates throughout.

## How much does transfer matter?

For studies overlapping 179–187 Ma, the 14 other-plate study labels put the marker at 46.65°S using Vaes rotations, **7.62° north** of the direct mean. The two archived alternatives each give 48.07°S, 6.20° north. All exceed the 5° tolerance before any omissions. Removing the eight studies on 701 reduces the gap to 3.47° (Vaes) or 0.97° (either alternative). Omitting one direct study at a time instead gives 2.89–14.45° with Vaes. Neither set of estimates establishes which is closer to the truth.

A post hoc comparison using just the two Australian studies gives 53.35°S, 0.92° from the direct mean, with a pole separation of 4.18°. All circuits use the same Australia–Antarctica fit here (Table S1 rows 351–352 and both `.rot` files, plate 801). The circuit count adds no independent evidence. This check bypasses the African fit. Its apparent precision depends on averaging the discordant Antarctic studies.

## Development forecasts against other plates

The matched comparison uses 146 of 152 filtered development records before windowing. Six rows on plate 707 were omitted because the geographic labels conflict (Table S1 row 300 and the 707 sequences in both `.rot` files). The scoring windows use strict containment, unlike the overlap diagnostic above. Example: at nominal 180 Ma the proxy mean age is 182.08 Ma and its Vaes latitude is 47.20°S. The script prints errors for every usable origin; the 280 Ma origin lacks two older training studies. Excluding training studies also leaves too few targets for 240→220 Ma.

| Horizon | Origins | Vaes MAE P / V / D | Merdith | Matthews |
|---|---:|---:|---:|---:|
|20|5|10.11 / 12.16 / 7.89|10.81 / 12.32 / 9.69|10.76 / 12.27 / 9.72|
|40|6|17.15 / 17.85 / 14.01|16.88 / 23.00 / 14.71|16.76 / 22.70 / 14.62|
|80|4|17.43 / 38.46 / 18.46|15.78 / 38.49 / 17.60|15.60 / 38.63 / 17.35|

- **20 Myr:** Removing one origin can put P ahead of D by 0.82° in Merdith. Changing only the target circuit for Vaes forecasts to Merdith changes P vs D to 9.60 vs 9.64°, effectively a tie. On the restricted eight plates V wins under all circuits, with only four origins.
- **40 Myr:** D passes the initial matched comparison, including deleting any one origin. Its smallest remaining advantage over P is 0.47° (Merdith). On the restricted set a deletion can erase the gain (Merdith: D loses by up to 0.57°). A further post hoc check drops 290 and 291 from the matched set: Table S1 rows 127 and 133 name Colorado and Patagonia, whereas both archives name Salado and Rawson. With these ambiguous assignments removed (`aligned` output), D beats P by only 0.56–0.73° across the circuits, below the original 1° criterion. The original matched comparison may mix different block definitions.
- **80 Myr:** P wins on average. In Vaes the constant velocity error reaches 73.47° at origin 200 Ma and 48.85° at 220 Ma. Both origins use the 220–240 Ma training bin. The relative success of decay over constant velocity could reflect noisy velocity estimates alone.

The relative rotations provide a way to score geographically separate studies without using an absolute polar wander path. [Lineage checks](transfer-lineage.md) leave shared rotation fits, retrospective selection and possible reused sites. The time split guards only the magnetic observations and study labels. No measured decay time, calibrated probability or forecast horizon follows from these scores.
