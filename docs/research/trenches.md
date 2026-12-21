# A nearby trench gives little warning of where another might form

**Decision.** Leave the Antarctic scenarios unweighted. A proposed 1,500 km limit comes from distances at subduction onset. Ten million years earlier, that radius covers 92–100% of the length labelled transform in the reconstruction at the eight central dates tested. Selecting strike-slip segments by their motion changes coverage to 42–54%. Only two events even match a ridge or transform under one choice of parent plate at their central dates. Neither match survives both choices of parent. The data cannot establish a preference after accounting for exposure.

## What was actually measured?

**Source evidence.** [Crameri et al., Box 1, Figs. 3–6 and Methods](https://doi.org/10.1038/s41467-020-17522-9) count downward motion that leads to a new, self-sustaining slab. Failed attempts, simple propagation and splitting an existing arc are excluded. Puysegur was considered too young to classify. The [database](../../data/SOURCES.md#subduction-initiation) UserGuide defines `dSub` as distance to the nearest pre-existing **active** subduction zone during initiation. All 13 event workbooks have `Msub = 1` and central `dSub` below 1,500 km, eight below 500. Halmahera is 1,300 ± 500 km. Aleutian `dSub` is zero while its `Msub` comment describes about 300 km between trenches. Anatolia's near end is about 500 km away and the southeast end over 2,000 km. These interpretations can describe parts of long arcs. They provide no hard cutoff on point locations.

[Table 1](https://www.nature.com/articles/s41467-020-17522-9/tables/1) gives seven system labels, six events in the West Pacific alone. Four polarity reversals and five episodes of renewed subduction account for nine events. Of the four newly destructive cases only Izu–Bonin–Mariana (IBM) has a transform setting. South Sandwich is classed as intact plate, Anatolia and Oman unclear. No entry has a divergent former setting. The second transform case, Halmahera, is a restart. Its `formerSetting` and `PBtype` comments place the transform across its southern end. See the [separate case audit](initiation-cases.md) for the limits on expanding the sample.

The separate `AnalysisTools/SZI_reconstruction_analyses_v2.xlsx` compares the entire model trench at appearance and one Myr before. Each of its nine event sheets reports some other subduction within 250 km just before appearance (row 10). Initial trenches range from 722 to 5,092 km (row 8). The paper's Methods explain why these long lines may overstate initial failure length. Anatomy of the sample also matters: Cascadia, Oman and Ryukyu lack model implementation (`IE`), and Anatolia's `tApp` comment identifies a back-arc proxy.

## What the earlier map could flag

**Calculation on one reconstruction.** [Protocol](../models/trenches.md), [code](../../src/antarctic_drift/trenches.py), [commands](../../README.md#reproduce-the-trench-and-plate-overlap-tests). Age and uncertainty are workbook interpretations as in Table 1. Use these even where a figure depicts a different age (e.g. South Sandwich, 40 Ma in Fig. 4). The origin is 10 Myr earlier than the central estimate. Last two columns give the global percentage of comparable length within 1,500 km at that origin, by feature label.

| Event | Age ±, Ma | Model appearance, Ma | Origin, Ma | Ridge % | Transform % |
|---|---:|---:|---:|---:|---:|
| Aleutian | 53 ± 2 | 55 | 63 | 37.9 | 95.0 |
| IBM | 52 ± 0.5 | 52 | 62 | 36.8 | 92.0 |
| Sunda–Java | 50 ± 10 | 65 | 60 | 37.9 | 91.9 |
| Tonga–Kermadec | 50 ± 5 | 44 | 60 | 37.9 | 91.9 |
| Lesser Antilles | 49 ± 10 | 53 | 59 | 37.7 | 92.2 |
| South Sandwich | 34 ± 5 | 30 | 44 | 36.8 | 99.7 |
| Halmahera | 15 ± 4 | 14 | 25 | 32.5 | 97.2 |
| New Hebrides–New Britain | 10 ± 2 | 12 | 20 | 32.6 | 100.0 |
| Philippine | 9 ± 3 | 14 | 19 | 32.5 | 100.0 |

At 500 km the corresponding ranges are 10–17% and 45–56%. Omitted boundary lengths range from 349 to 12,759 km at these origins, sometimes counting both sides of gaps. The Sunda origin already includes the model event. No event date was adjusted to secure a match.

* **IBM:** The Pacific plate carries the model point back to 1,713 km from a trench. Its nearest boundary is a transform **241 km** from the point. Projecting onto that transform reduces the trench distance to **1,478 km**. This counts as a hit under the specified 250 km assignment tolerance. Already 81.9% of Pacific transform length qualifies. The other parent (609) gives a 334 km offset and fails assignment. At the age endpoints the Pacific match lies 1,458–1,497 km from a trench. The workbook's `t` cites early forearc basalts, a useful geological clock. The position remains model-dependent. The `tApp` comment even describes subduction there before IBM at 55–53 Ma.
* **Aleutian:** Pacific transport places the matched ridge site 872 km from a trench (33.3% of Pacific ridge length qualifies). Kula transport misses the assignment cutoff at 283 km. The workbook `t` discusses arc-rock ages near 46 Ma. The interpreted 53 Ma reversal requires additional inference. Neither this nor IBM furnishes a robust 500 km hit.
* **Remaining cases:** None passes at the central date. South Sandwich just misses the ridge at 270 km. Its older endpoint admits a match on the Antarctic–South American ridge, but the model's lower plate at onset is South America (`SPrec`). The workbook `dSub` also depends on whether the Endurance Collision Zone was active. New Hebrides–New Britain admits an Australian transform match at the younger endpoint where all of that plate's transform length qualifies. Neither result supplies independent support for Antarctic slab formation.

**Sensitivity added after inspection.** Motion along either ridge or transform features identifies a different population. Selecting predominantly strike-slip arcs gives 42.5–54.1% coverage globally at 1,500 km and 46.7% on the Pacific plate at the IBM origin. The maps group large offsets with ridges. Feature labels make nearby trenches look almost universal along transforms. The physical comparison remains open. The [minimum of three stable systems](../models/trenches.md) fails even before an independence check. No fit, held-out score or hazard estimate follows.

## Which trenches concern Antarctica today?

**Model geometry at zero.** The two-sided boundary of plate 802 includes 33,586 km labelled ridge, 3,554 km transform, 1,024 km terrane boundary and 698 km trench. The last is southern Chile: polarity puts 802 underneath 201, consistent with the [geological evidence](verification.md). At South Sandwich the main 864 km section puts South America (201) under Sandwich (815). Antarctica meets Sandwich and Scotia (818) along transforms. The model generalises this region, with no separate South Shetland trench on 802. An absent label cannot resolve [residual Phoenix subduction](verification.md).

Within 1,500 km of a model trench lie 12.8% of Antarctic ridge length and 90.3% of its transforms (28.0% of motion-selected strike-slip length). The ridge contributions are 2,169 km facing Nazca, 2,005 facing South America and 114 facing Nubia. In the model the whole 8,878 km Australian contact lies outside the radius. Its minimum distance is 2,167 km. But this map labels part of the Australia–Pacific boundary as unclassified despite [underthrusting near Puysegur](https://doi.org/10.1029/2000TC900008). Counting just the part of that feature north of 48°S as trench puts 4.2% of the contact inside the radius. Extending that assumption to 50°S gives 21.4%. These are sensitivity choices, with neither endpoint asserted as the true limit.

**Implication.** Regional proximity, initiation on the shared boundary, and a slab attached to Antarctica are three different conditions. None of the counts connects them to a future velocity. The [seafloor overlap test](closure.md) constrains how much of the present plate geometry can be retained in Novopangea. It allows mechanisms outside the catalogue.
