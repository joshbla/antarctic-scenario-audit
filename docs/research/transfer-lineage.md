# Lineage of transferring Vaes Table S2 poles to East Antarctica (802)

Scope: whether rotating the paleomagnetic poles in Vaes et al. Table S2 into the 802 frame is independent of the poles it would be tested against. In particular, whether the relative rotations or the choice of poles drew on the same observations or on later polar wander paths. Only Jurassic records and metadata were inspected. No magnetic values younger than 100 Ma were read. Numeric comparisons belong to the lead.

Sources: Vaes et al. 2023, [Earth-Science Reviews 104547](https://doi.org/10.1016/j.earscirev.2023.104547) (full text read through the publisher page), referred to below as "Vaes"; Tables S1 and S2, `Euler_poles_plate_circuit.csv`, `Global_APWP.ipynb`, `merdith.rot` and `matthews.rot` (see [inputs](../../data/SOURCES.md)). Only abstracts were available for Mueller and Jokat (2019) and Lemna et al. (2016).

## Bottom line

- **Relative rotations: independent of paleomagnetism as far as can be checked, with one unverified link.** In Vaes Table 1, 802 moves relative to South Africa from 0 to 51.724 Ma using DeMets et al. (2021). From 51.724 to 182 Ma it moves relative to Somalia using Cande and Patriat (2015) and Mueller and Jokat (2019), and is "Fixed to Somalia from 182 to 330 Ma". Somalia is "Fixed to South Africa from ∼20 to 330 Ma" (observed, Vaes Table 1). Vaes describes these poles as "mostly derived from marine magnetic anomaly identifications and fracture zone data" (§4). It also states a policy of including regions only while their motion is "determined independently of paleomagnetism" (abstract/§1). It explicitly drops Adria because selecting those data "would thus introduce circular reasoning" (observed). For the Jurassic fit, the Mueller and Jokat [abstract](https://doi.org/10.1016/j.tecto.2018.11.008) cites magnetic isochrons, fracture zones traced with synthetic flow lines, and onshore aeromagnetic and tectonic continuations. It does not mention paleomagnetism (observed). Its full text was not accessible, so the absence of paleomagnetic input in the 182 Ma fit is **inferred, not verified**.
- **The transfer does not use a later polar wander path.** The notebook rotates each site to South Africa with a per-plate Euler pole for each Myr, interpolated between published total reconstruction poles (Vaes §3; notebook cell "Store Euler poles of plate circuit"). No absolute frame enters a relative transfer (observed). The Vaes APWP is built *from* these poles, so it is not an independent check on them.
- **Pole selection: mostly rule-based, but not provably blind to paths.** Vaes applies fixed criteria (Deenen envelope, N ≥ 5, age range ≤ 20 Myr, modern demagnetization). It also excludes data "for which evidence was reported that it does not represent a reliable estimate of the time-averaged field … as concluded by the original authors or by others" (§5.2, observed). That second criterion could carry judgements made against earlier paths. In the inspected 179–187 Ma Antarctic records, every reason given is an age, N or demagnetization problem (table below). None cites a mismatch with a path (observed).
- **Comparisons to absolute reconstructions risk shared input.** In `matthews.rot`, the absolute rotation of 701 (Africa) at 150–200 Ma cites the Torsvik et al. (2012) paleomagnetic frame. Table S2 marks several of the 179–187 Ma poles below as `DB = T12`, meaning they come from that compilation. In `merdith.rot` the 701 sequence is labelled "AFR-070 (GAPWAP) Merdith et al. (this study)". Its input poles were not checked. The [magnetic hindcast](../models/magnetic-hindcast.md) uses only relative rotations. The absolute rotations above enter the [earlier pilot](latitude-results.md).

## The 179–187 Ma cluster for 802 and its transfer rotation

Table S2 records for plate 802 with mean ages from 160 to 200 Ma (observed):

| Record | Age range (Ma) | N | Included? | Database | Note in Table S2 |
| --- | --- | --- | --- | --- | --- |
| Kirkpatrick Basalts, N. Victoria Land, Rolf and Henjes-Kunst (2003) | 179.5–182.5 | 8 | yes | this study | "Age not specified in paper; assumed same age … as in Lemna et al. … 2016" |
| Gair Mesa, Kirkpatrick basalts, Lemna et al. (2016) | 179.5–182.5 | 22 | yes | this study | age from radiometric ages and polarity |
| Ferrar dolerites, N. Prince Albert Mts, Lanza and Zanella (1993) | 179–187 | 15 | yes | T12 (refno 2721) | generic 183 ± 4 Ma Karoo-Ferrar age |
| Ferrar dolerites, Funaki (1983, 1984); Kellogg (1988) | none given | 1–4 | no (R) | T12 | duplicate, single demag step, single dyke |
| Vestfjella, Løvlie (1979, 1988) | 152–176; 160–230 | 29–32 | no (R) | T12 | age range too large |
| Storm Peak Lavas, Ostrander (1971) | 174.7–201.4 | — | no (R) | — | — |

Observed in `Euler_poles_plate_circuit.csv`: the 802 rotation is identical at every integer age from 182 to 190 Ma. Its angle changes by about 0.04° per Myr from 179 to 182 Ma. Somalia (709) is constant across 178–186 Ma. Table S1 rows 425–428 cite Mueller and Jokat (2019) for the 177 and 182 Ma fits; neither has a named chron in the table. The 182 Ma rotation repeats at 330 Ma. Transfers through Africa share this nearly fixed link near 182 Ma. Direct observations on 802 require no transfer. Vaes does "not explicitly incorporate the uncertainties with the Euler rotation poles" (§3).

An alternative fit is available locally. Both `merdith.rot` and `matthews.rot` give 802 relative to 701 at 177 Ma from Eagles and König (2008) ("FITRECON") (observed). That is a different authored fit, so comparing the two would test sensitivity to the fit. Speculation, unverified: the two probably share marine magnetic data from the Riiser-Larsen Sea and Mozambique Basin, so they are not fully independent.

## Other contemporaneous studies (≈177–191 Ma, included in Vaes)

These come from neighbouring Gondwana plates and reach the Antarctic frame through the same 701 hub (observed in Table S2):

- **South Africa (701), rotation identity:** Moulin et al. (2011, 2017) Naude's Nek and Oxbow-Moteng (this study); Prévot et al. (2003) Lesotho (this study); Kosterov and Perrin (1996) Stormberg; McElhinny and Jones (1965); McElhinny et al. (1968); Brock (1968) Marangudzi (all T12).
- **Australia (801), fixed to Antarctica before ∼136 Ma:** Schmidt and McDougall (1977) Tasmanian dolerite; Schmidt (1976) Garrawilla (T12); Thomas et al. (2000) Gingenbullen (this study, 167–177 Ma). Transferring them to 802 uses only the Australia–Antarctica fit. That makes them the closest independent test of a direct 802 pole that does not depend on the African fit. They still share Vaes's choice of fit and its age assignments.
- **South America / Patagonia (290, 291):** Iglesia Llanos et al. (2003) and Vizán (1998). Both are in Table S2 and depend on additional links of the plate circuit.
- **Northwest Africa (714), Eurasia (301) and North America (101):** Liberia, Hank/Hodh, Scania, Kerforne, Freetown and others. These pass through longer circuits, and Table S2 notes that Kent and Irving (2010) reinterpret several of them as Central Atlantic Magmatic Province (CAMP) rocks of about 201 Ma.

The age assignments are shared. Many 701, 801 and 802 entries carry the same generic "183 ± 4 Ma age for Karroo-Ferrar LIP magmatism" note, and Rolf and Henjes-Kunst's age is borrowed from Lemna et al. Their age agreement is therefore partly assigned rather than measured independently (observed metadata; inference about the consequence).

## Caveats that matter for a numeric test

1. **The Antarctic cluster is internally bimodal.** The [Lemna et al. (2016) abstract](https://doi.org/10.1016/j.gr.2015.01.002) reports that Transantarctic Jurassic poles form "two well defined but significantly different groups" at intermediate (A) and high (B) latitudes. Gair Mesa belongs to group B, and the authors argue that both groups record primary magnetization within less than 3 Myr (observed claim of the original authors; their interpretation is contested). Agreement or disagreement between transferred poles and direct 802 poles may depend on which group dominates. This is a property of the direct observations, not of the transfer.
2. **A possible transcription difference in the Vaes entry for Lemna.** Table S2 gives the Gair Mesa pole longitude as 222.7°. The Lemna abstract gives 227.7°E (same latitude, 66.4°S). Its statistics also differ (abstract α95 6.2, k 25.7; Table S2 A95 7.0, K 22.9). This is observed, but the cause is unverified: it could be a recalculation from site data or a typographical error. Check the full text before relying on this entry.
3. **Independence is only at the compilation level.** Assuming that Torsvik et al. (2012) used a given T12-flagged pole in its 180 Ma mean is inference. Torsvik's per-window pole selections were not checked.

## Effort bound

This audit lacks the full texts of Mueller and Jokat (2019), Lemna et al. (2016), Rolf and Henjes-Kunst (2003) and Lanza and Zanella (1993), and the input list of Merdith's African paleomagnetic path.
