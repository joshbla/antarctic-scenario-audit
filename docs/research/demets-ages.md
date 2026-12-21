# Reversal ages and Table 8 rotations for the DeMets et al. (2021) picks

`src/antarctic_drift/demets_ages.py` maps each MGDS chron string (field `p[9]` of a split `MagRev` row) to a reversal age, and gives the Somalia–Antarctic best-fitting rotations from Table 8 for 0–20 Ma. Sources: [DeMets, Merkouriev and Sauter (2021)](https://doi.org/10.1093/gji/ggab107), read in the pinned HAL PDF, and the [MGDS picks](https://doi.org/10.26022/IEDA/330177) (see [`data/SOURCES.md`](../../data/SOURCES.md) and the [audit](demets.md)).

## Ages

- **GTS20, all 44 chrons (observed).** Ages are Table 1 of the paper, which states they come from GTS20 (Ogg 2020, in Geologic Time Scale 2020, ch. 5, per the paper's references). `TABLE1` keeps the paper's designator next to each MGDS key.
- **GTS12, 21 chrons (observed in a secondary source).** The values were transcribed from the GTS12 boundary list in [PmagPy](../../data/SOURCES.md) `pmag.get_ts('gts12')`. PmagPy labels the list only `gts12`; the paper's GTS12 reference is Ogg (2012, The Geologic Time Scale 2012, pp. 85–113). Checks: the same file's GTS20 list contains all 44 Table 1 ages except 19c, a chron midpoint (41.105 Ma lies halfway between C19n's 41.03 and 41.18 Ma limits); its GTS12 list contains all 12 Cande and Patriat Table 1 GTS12 ages (C20o–C34y) already used in `ridge.py`. Ogg (2012) itself was not consulted, so the young GTS12 values rest on one transcription checked only indirectly. Older chrons were not transcribed in GTS12.
- **Differences (observed).** Between 0 and 20 Ma, GTS12 and GTS20 agree except at C1no (+0.008 Myr in GTS12), C2ny (+0.003), C2An.1y (−0.014), C3An.1y (+0.010), C3An.2o (+0.006), C4n.1y (−0.009), C4n.2o (−0.017), C5Ey (+0.049), C6ny (+0.112) and C6no (+0.187).

## Label ambiguity

The MGDS header refers to "the publication for more specifics"; Table 1 is the only place that resolves the edge. Its footnote: a trailing `y` or `o` marks the young or old edge. The MGDS file omits the edge on most labels. Resolution (observed in Table 1; the column 1 integer codes 1–44 in each file follow the Table 1 order, which the tests check):

- `1n` is C1n old edge (0.773 Ma; the young edge is the present).
- Labels with no suffix take Table 1's edge: `3n.1`, `3An.1`, `4n.1`, `5n.1`, `5AC`, `5Cn.1`, `5D`, `5E`, `6Bn.1`, `11n.1`, `16n.2` are young edges; `3n.4`, `3An.2`, `4n.2`, `4A`, `5n.2`, `5An.2`, `5AD`, `8n.2`, `10n.2` are old edges. `6Cn.3` and `7n.2` are `oo` in Table 1, presumably the old edge of the older subchron; this was not checked against the synthetic profile in Fig. S1.
- `18y` and `18o` are C18n.1n young and C18n.2n old; `23y` and `23o` are C23n.1n young and C23n.2n old.
- `19c` is the C19n midpoint.
- `17n.2` in the files corresponds to Table 1's `17n.1y` (36.573 Ma) by code order; the paper flags that GTS20 age as likely too young by at least 0.2 Myr (§4.5). Unresolved whether the pick really sits on C17n.1 or C17n.2.
- Table 8 writes `2n` and `2An.1` for the MGDS keys `2ny` and `2An.1y`; `TABLE8` uses the MGDS keys.

## Table 8 rotations

- **Convention (observed in the Table 8 notes; checked).** `(lat °N, lon °E 0–360, angle °)`, angle positive anticlockwise, rotating Somalia-plate points onto the Antarctic plate. Each is the mean of 1000 bootstrap solutions from a joint inversion with fracture zones (so not independent between chrons; see [audit](demets.md)). `rotation()` builds a SciPy rotation from the tuple. Covariances (Somalia-fixed, 10⁻⁹ rad²) were not transcribed; C1n and C2n covariances use Chang's method rather than the bootstrap.
- **Check (observed, reproducible).** Rotating each chron's Somalia picks with its Table 8 rotation puts them a median 0.7–3.2 km short of a great circle fitted to the same segment's Antarctic picks (median of the 21 chron medians about 1.7 km). With the angle's sign reversed, the miss is 22–516 km. This confirms the direction convention and the transcription to within pick scatter.

## Outward displacement

- **Already applied (observed).** The paper applies an a priori correction to all finite rotations: 5 km for Nubia–Antarctic and 2 km for Lwandle–Antarctic and Somalia–Antarctic (§3.1, after DeMets & Wilson 2008). Tables 2, 5 and 8 include it. The closure test supports treating the MGDS picks as uncorrected.
- **Size of the effect (inference).** The 1–3 km gap left by Table 8 on the raw picks matches a 2 km total correction across both flanks, not 2 km per flank (which would leave about 4 km). Pick scatter of 1.1–3.6 km (Table 1 WRMS) limits how firmly this distinguishes the two.
- **What cancels (observed, §3.3).** Every finite rotation for a plate pair has the same correction, so it cancels in stage rotations and stage rates between any two chrons. It does not cancel in finite rotations or in rates measured from the present: a 1 km error biases the 0–C1n rate by about 1.3 mm/yr.
- **Consequences for use (inference).** A rotation fitted to the raw picks, as in a causal refit, is uncorrected. Comparing it with Table 8 includes a systematic ~2 km offset unless the same correction is applied to the refit or removed from Table 8. For the local forecast, keep both the issue and the targets on the raw scale.

## Reproduction

`uv run python -m antarctic_drift.demets_ages` prints both ages and the closure check for each chron; `uv run pytest tests/test_demets_ages.py` checks keys, order and closure against the pinned MGDS files.
