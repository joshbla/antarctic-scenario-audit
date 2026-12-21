# Can DeMets et al. (2021) supply independent or longer SWIR forecast targets?

**Inference.** The published rotation tables are unsuitable as causal inputs for past forecast origins within the series. As targets, the tables pose a separate problem: they pool information across the split, and smoothing may favour persistence. The public raw picks support a test of chron-by-chron fits for Nubia, Lwandle and Somalia relative to Antarctica. Whether those fits are sufficiently constrained remains open. Many older picks share ancestry with the [Cande and Patriat](marine-lineage.md) record (84–43 Ma), particularly at C20o–C23o. No model was fitted in this audit.

Sources: [paper, DOI](https://doi.org/10.1093/gji/ggab107) (read in the [HAL deposit](https://hal.science/hal-03551495v1/file/DeMets_etal_2021_SWIR_GJI.pdf), which is the publisher PDF) and the [MGDS data set, DOI 10.26022/IEDA/330177](https://doi.org/10.26022/IEDA/330177). Section references below are to the paper.

## What is public

- **Raw observations (observed).** MGDS holds three ASCII files, `Nb_An_Data_2021.txt`, `Lw_An_Data_2021.txt` and `Sm_An_Data_2021.txt`, under CC BY-NC-SA 3.0 US. The paper's acknowledgements state that these files hold all the data used for its rotations. Each row gives the data type (MagRev, FrZone, FZSeed, TrfFlt), plate, conjugate segment code, latitude, longitude, nominal 1σ (km) and a cruise identifier, with the chron label for reversal picks. In these files, reversal picks number 1829 (Nubia), 2244 (Lwandle) and 2863 (Somalia). Table 1 and §4 report 1830, 2244 and 2863. Per-chron Nubia counts match Table 1 except the C17n pick: the file labels it `17n.2` and has 6 picks, while the paper labels it 17n.1 with 7. The files hold 2659, 2774 and 5247 fracture-zone points, against the paper's 2588, 2678 and 5219. That gap is unresolved; it may come from trace or seed handling. Discovery II, which §2.2 says was omitted, is absent. Fracture-zone points carry no ages, consistent with Table 1's note. Some trace names carry an age suffix (for example `Gallieni_C21-23`, `AtlII_C21-23`).
- **Rotations (observed).** Best-fitting finite rotations and covariances are in Tables 2, 5 and 8. REDBACK noise-reduced rotations are in Tables 3, 6 and 9, and stage angular velocities in Tables 4, 7 and 10. All use 44 chrons, C1n–C23n.2o (0.773–51.724 Ma, GTS20), and are corrected for outward displacement. The journal supplement holds Table S1 (Nubia–Somalia rotations) and Figures S1–S21 (maps and fits), according to the paper's supporting-information list. The OUP supplement link returned HTTP 403 to a direct request. It does not hold raw picks, so it is not needed.

## Leakage

- **Noise-reduced rotations: two-sided smoothing (observed method, inferred leakage).** REDBACK processes the whole sequence of best-fitting rotations to find a less noisy sequence "consistent with the original rotations within their estimated uncertainties" (§3.2). Each value therefore depends on younger and older rotations. The smoothing also builds in a preference for steady motion, which is the hypothesis under test. These rotations should never be used as forecast-time inputs or as scoring targets for persistence tests.
- **Best-fitting rotations: joint inversion (observed method, inferred leakage).** "All the data for a given plate pair were inverted simultaneously to find the sequence of finite rotations" (§3.1). Each fracture-zone crossing "contributes information to the finite rotation estimates for all ages" (Table 1 note). The tabulated values are means of 1000 bootstrap sequences resampled by segment (§3.1). A rotation at an old chron is therefore partly constrained by flow-line geometry on younger crust, through the shared synthetic flow lines. Magnetic picks enter only their own chron's rotation. A causal refit would use reversal picks, plus fracture-zone points restricted to crust older than the forecast origin. Assigning those ages needs a rule, because fracture-zone points carry no ages.
- **Timescale.** Ages are GTS20; C15–C19 come from Westerhold et al. (2014) astronomical tuning (§5.6). The authors flag a likely GTS20 error at C17n.1 that causes implausible stage rates around 35–38 Ma (§4.5). They report that GTS12 and MQSD20 do not change their interpretations. **Inference:** avoid MQSD20 for persistence tests. Its title says it "steadies spreading rates on multiple mid-ocean ridge flanks", so a steadiness assumption is built into the ages. Whether SWIR flanks were among its calibration data was not checked.
- **Downstream circularity (observed in [transfer lineage](transfer-lineage.md)).** Vaes et al. use DeMets et al. (2021) for 802 relative to South Africa back to 51.724 Ma. Any score comparing a Vaes-derived forecast against DeMets data is not independent.

## Overlap with Cande and Patriat (observed, reproducible)

- **Copied picks.** The cruise identifiers label 163 reversal picks as Cande-derived: `CANDE`, `CNDEPATRT15` and `CNDEETAL2010`. Per file, as Cande-derived/total: Nubia C23o 7/7, C22o 7/7, C21o 9/9, C21y 6/9, C20o 2/10, C13o 4/9; Lwandle C23o 10/28, C22o 12/27, C21o 13/33, C21y 16/36, C20o 12/52, C18o 13/42, C13o 7/39; Somalia C23o 6/8, C22o 7/7, C21o 6/18, C21y 7/17, C20o 11/36, C18o 7/36, C13o 1/25. The oldest Nubia picks are entirely Cande's.
- **Coordinate test.** Each Cande and Patriat `SWIR_Tbl2` pick (section codes 1–N, as in the [marine audit](marine-lineage.md)) was matched to its nearest point among all DeMets records. Results by chron:

| Chron | C&P picks | Within 10 m of a DeMets point | Within 1 km | Within 3 km |
| --- | --- | --- | --- | --- |
| C20o | 75 | 25 | 31 | 46 |
| C21o | 95 | 28 | 29 | 44 |
| C22o | 69 | 26 | 33 | 41 |
| C23o | 63 | 23 | 27 | 36 |

  All matches within 10 m have Cande-derived labels. Older chrons have no matches within 1 km except two points at C24o. Location alone cannot establish which data are independent.
- **Shared tracks.** DeMets describes its identifications as "consistent with but more numerous" than those of Cande et al. (2010) and Cande and Patriat (§2.1). The compilations may interpret the same public profiles differently. DeMets gives cruise identifiers of variable quality (file header, column 8), while Cande and Patriat lack a systematic cruise field. Actual track overlap remains unresolved.
- **Cande et al. (2010) at younger chrons.** Cande-labelled picks at C18o and C13o probably come from Cande et al. (2010), not from Cande and Patriat Table 2, which has no chrons younger than C20o. That source may also feed the Cande and Patriat `IOTJ_Tbl4` fits.

## Value as a forecast test

- **Longer record.** Cande and Patriat cover C34y–C20o; DeMets covers C23o–C1n. Together they give an 84 Ma pick record, but the two halves differ. The older half treats Africa as one plate. The younger half splits it into Nubia, Lwandle and Somalia, and the authors infer 189 ± 34 km of Nubia–Somalia divergence since 40 Ma (§5.4). The two halves also use different chron sets and timescales. A forecast from a Cande and Patriat origin, scored on DeMets picks, would need the target pair chosen in advance. Somalia–Antarctic is the best surveyed (§4.3). Its picks at C19c and younger include Cande-derived picks only at C18o (7/36) and C13o (1/25), which can be excluded.
- **Leads.** From an origin near 43–52 Ma, DeMets targets support leads up to about 40–50 Myr, in roughly 1 Myr steps, for chron-specific refits. Target density is thin at old chrons: 6–10 reversal picks per Nubia chron older than C6 (Table 1), so the authors call pre-C6 Nubia rotations less robust (§5.4). Within DeMets alone, short leads (3–20 Myr) are dense after about 20 Ma.
- **Known events that could act as controls.** These are the authors' findings from smoothed and best-fitting rotations, so they are not blind controls: a slowdown and recovery at 43–37 Ma, a ~50% slowdown at 31–18 Ma, an 8–6 Ma slowdown (§4.5, §6), and an abyssal-hill check of slip directions (§4.4). A forecast scored across 43–37 Ma would test the very interval in which persistence fails most sharply.

## Next useful actions (proposals)

1. Refit DeMets chrons independently from the raw picks, using magnetic picks only and the same segment codes, then compare with Table 8. This checks how far joint fracture-zone fitting moves each rotation before it is used as a target.
2. Define the target set before scoring: exclude Cande-labelled picks and any pick within 1 km of a Cande and Patriat pick, choose the plate pair, and fix the timescale (GTS20 or GTS12; not MQSD20).
3. Transcribe Tables 2, 5 and 8 from the PDF only as comparators, never as forecast inputs.

## Reproduction

Fetch the [pinned MGDS files and SWIR archive](../../data/SOURCES.md), then run `uv run --locked python -m antarctic_drift.marine_overlap`. The script counts cruise labels and matches positions against all DeMets records (nearest unit vector, converted to arc length with R = 6371 km). It imposes no chron, flank or feature-type constraints in this proximity screen.
