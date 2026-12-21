# Local spreading forecasts depend on which surveys supply the velocity

**Decision.** Four-stage averaging failed the [development criterion](../models/surveys.md). On the Somali side of the Southwest Indian Ridge, switching which surveys supplied past positions reversed the mean gain on both measures. Keep the window length open. This record alone cannot support a choice for forecasting Antarctic position.

## Observations

Reproduce with the [four commands](../../README.md#reproduce-the-split-survey-test) and [pinned inputs](../../data/SOURCES.md). Results below come from `surveys` (geometry) and `spreading` (forecasts and controls). See the [source audit](demets.md) and [age and correction check](demets-ages.md). The [protocol](../models/surveys.md) defines the groups A and B by cruise prefix. Of 922 A and 1288 B Somali picks, 67 B points lie within 1 km of a same-age A point. For Lwandle those counts are 689, 717 and 13. Neither series includes a Cande-labelled pick in this interval. The nearest [older SWIR](ridge.md) pick is over 130 km away in both cases. The split establishes different identifiers; physical track independence remains uncertain.

### Unrestricted rotation fits

Only C6no met the split agreement threshold (5.95 km average difference at Antarctic picks). That is 1/21 dates against the required 17. C5D and C5E lacked sufficient residual degrees of freedom in B and C4n.1 had a single section in A. At four dates (C3n.4, C4A, C5n.1, C5n.2), even the pooled fit differed from the inverse of Table 8 by more than 8000 km. This comparison includes the roughly 2 km outward correction in Table 8. The [solver](../models/hellinger.md) checks numerical convergence. Its great-circle lines extend all the way around Earth: two conjugate sections can align well on opposite sides of the globe. Such results rule out using the unrestricted fits as position estimates here. Constraining the search to plausible displacements could change the result.

### Local displacement forecasts

Somalia has 20 eligible local estimates in A and 19 in B. Lwandle has 19 and 21. The tests cover leads of 3.059–15.201 Myr at 13 issue dates per pair. Entries are **mean absolute displacement error in km / mean weighted cross-track residual per degree of freedom**. Lower is better. Average first across targets, then directions, then issue dates. A→B uses A for inputs. Dates with coverage in only one direction still count as one issue. The different samples explain why the overall result differs from the mean of the two direction rows.

| Somalia–Antarctica | Cases | Last stage | Four stages |
|---|---:|---:|---:|
| All | 153 | 11.10 / 44.92 | 7.27 / 27.39 |
| A→B | 89 | 12.81 / 52.10 | 6.40 / 22.39 |
| B→A | 64 | 6.93 / 27.41 | 7.73 / 30.55 |
| Lead <10 Myr | 128 | 9.85 / 41.33 | 6.34 / 22.63 |
| Lead ≥10 Myr | 25 | 23.14 / 94.61 | 13.41 / 59.51 |
| Issue <10 Ma | 65 | 7.49 / 28.37 | 6.63 / 23.76 |
| Issue ≥10 Ma | 88 | 16.87 / 71.40 | 8.29 / 33.19 |
| GTS12 | 153 | 11.05 / 44.80 | 6.21 / 22.23 |
| 1 km exclusion | 153 | 11.28 / 46.30 | 7.31 / 27.80 |
| N10°W | 153 | 21.34 / 54.46 | 10.23 / 37.74 |
| N10°E | 153 | 12.18 / 43.66 | 10.40 / 37.81 |

Four stages won 10/13 issues on each metric. Two stages scored 7.99 / 30.31 and holding position scored 82.96 / 147.69. **After inspection** I restricted both surveys to dates eligible on both sides, including for the velocity history. At the same 59 cases in each direction, A→B improved from 10.05 / 40.17 to 6.74 / 24.73, while B→A worsened from 6.85 / 26.91 to 7.86 / 31.10. Different schedules alone cannot explain the reversal.

Lwandle improved from 17.78 / 73.23 to 10.36 / 60.73 (168 cases, 7 and 8 issue wins). Both directions improved overall. But younger issues worsened from 9.94 / 74.30 to 10.42 / 84.11, and the cross-track score worsened at short leads (52.68 to 54.14). A 10° clockwise change cut coverage to 40 cases, with both means worse for four stages. The two pairs share the same worst split discrepancy in estimated distance: C5Cn.1, 8.27 km in Somalia and 13.27 km in Lwandle. The common age does not establish the cause: the distance fits themselves use no age values.

### Measurement-error controls

The [simulations](../models/surveys.md#what-could-explain-a-gain) use 4000 draws per setting. Estimated per-group scatter is 2.35 km for Somalia and 2.76 km for Lwandle. Entries show observed values or central 95% ranges for mean km saved, four-stage km error, and mean cross-product of rate departures in (mm/yr)².

| Somalia | Gain | Error | Product |
|---|---:|---:|---:|
| Observed | 3.83 | 7.27 | 2.80 |
| Independent error | 6.52 to 18.65 | 3.99 to 7.88 | −8.78 to 8.65 |
| Serial error | 1.73 to 7.65 | 3.13 to 7.98 | −1.71 to 1.74 |
| Additional shared error | 8.69 to 27.10 | 5.43 to 11.30 | −1.21 to 35.10 |

**Inference.** Independent errors of this size would usually give a larger benefit from averaging. Serial error can produce the observed gain with steady motion, but the observed stage agreement exceeds that model's interval. Lwandle has a similar pattern (7.42 km saved against 2.22–8.74 with serial error; product 2.46 against −2.31 to 2.35), with greater four-stage error than in that control (10.36 against 3.85–9.17 km). Neither comparison separates true common changes from common age errors, interpreted magnetic boundaries, imperfect assumed directions or time-dependent survey coverage. The intervals describe hypothetical noise processes. Shared targets and overlapping windows preclude counting these cases as independent replications.
