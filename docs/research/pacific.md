# Pacific chains give conflicting forecasts of East Antarctic motion

**Decision.** The half-speed forecast failed its [predefined comparison](../models/pacific.md). The two chains disagreed in the held-out interval. Neither the apparent advantage of stopping nor the poor performance of persistence is secure against common plume drift. No defensible forecast horizon emerged. The distances below measure error at volcanic sites; they cannot be read as position errors at the Antarctic marker.

## Evidence

[Reproduce](../../README.md#reproduce-the-pacific-volcanic-chain-test) with `python -m antarctic_drift.pacific`. The following are computed RMS great-circle errors in km, with equal weight per chain. Stop freezes the source locations in Antarctic coordinates at the fitted origin. The last column fits stationary locations over the whole training interval. The difference matters: freezing a good estimate of the starting point still requires modelling earlier motion.

| Origin and subset | Hawaii / Louisville counts | Stop | Half | Persist | Stationary fit |
|---|---:|---:|---:|---:|---:|
| Development 40.1 Ma | 6 / 7 | 136 | 235 | 413 | 412 |
| Held out 20.1 Ma | 10 / 2 | 112 | 118 | 182 | 197 |
| Hawaii only, held out | 10 / 0 | 144 | 105 | 144 | 251 |
| Louisville only, held out | 0 / 2 | 65 | 129 | 213 | 120 |
| ≤10 Myr, held out | 2 / 1 | 120 | 106 | 115 | 203 |
| >10 Myr, held out | 8 / 1 | 112 | 143 | 233 | 186 |

The older fit used 11 sites per chain. Its inferred marker speed was 35.65 mm/yr, versus 10.89 in the younger fit using the 13 development targets. A coherent rotation of the sources opposite to the fitted plate velocity, with maximum surface speed of 46.29 or 12.54 mm/yr respectively, could generate exactly the same fitted observations with a stationary plate. This is a geometric equivalence. It gives no probability for such drift.

**Sensitivity.** With drift imposed only after the 20.1 Ma origin, around the inferred axis and in the same sense as plate motion, the lowest error switches to half at 5 mm/yr (156 / 106 / 128 km for stop / half / persist) and persistence at 10 (218 / 142 / 104). Opposite drift of 5 or 10 favours stop among those three. These scenarios probe scale and direction; [the Australian example](indian-chains.md) illustrates that 10 mm/yr is a published modelling assumption elsewhere. [Gaastra et al.](https://doi.org/10.1029/2021TC006772) report small *relative* Hawaii–Louisville motion at 0–48 Ma. That leaves a shared rotation unconstrained.

Moving all ages to the younger reported limit flips the held-out aggregate ranking to half (115 / 95 / 145), as does removing K/Ar (164 / 120 / 154). Neither passes the two-chain criterion. Without K/Ar the single Hawaiian target favours persistence (47 km against 109 at half), while Louisville favours stopping (65 against 129). Adding Rurutu only to development training flips the development aggregate (182 / 154 / 232), as does assuming East and West Antarctica locked throughout (221 / 101 / 279). The latter is a test of leverage. It does not establish the validity of a locked circuit. These tests change one assumption at a time.

## What the data measure

- **Observed in the [workbook](../../data/SOURCES.md).** After filtering, 29 Hawaii, 27 Louisville HK19 and 23 Rurutu rows have dated sites before the age windows are applied. The older Louisville sheet duplicates the track and was excluded, following [the archive analysis](https://github.com/Rice-Tectonics-Group/Quantification-of-PacificPlate-Hotspot-Tracks/blob/07735ea57005f468cb6df88786e629b7216a727c/src/multi_fit_all_circs.py#L128). HK19 has a 41.06 Ma row with no method; it was dropped. No undated volcano receives a fitted age. Pacific plate membership is inferred from the compilation. Coordinates can be volcano locations, with blank sample IDs, and several rows aggregate samples. Koko S. and many HK19 ages are spreadsheet midpoints; for instance HK19 row 6 averages 22.08 and 21.56 with 0.52 in the “2-sigma” column. The column therefore cannot uniformly be interpreted as twice a laboratory standard error.
- **Inference.** Individual radiometric labels do not prove independent timing of passage over a source. The sheet includes postshield volcanism, common study sources, and many closely spaced young Hawaiian sites. [Gaastra et al.](https://doi.org/10.1029/2021TC006772) report age dispersions around track fits of roughly 1–3 Myr. Calibration standards, original sample selection and magma delays were not independently reconstructed. The ±1 Myr experiment shifts ages only where the full shift stays in the assigned interval. It probes sensitivity without establishing a confidence interval.
- **Conditional validation.** All four forecasts share the same [relative circuit](pacific-circuit.md), compilation and track assignments. A date changes both the lead and the transfer rotation. The published track selection covers younger time, and the origin choices used age coverage. Only the scoring of the younger locations was held out. The single reconstruction, uncertain West Antarctic correction and common drift prevent treating this as an independent measurement of absolute plate motion. Younger paleomagnetic latitude targets remained sealed.
