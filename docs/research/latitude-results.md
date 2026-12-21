# Latitude pilot results

Development results for the test specified in `docs/models/latitude-pilot.md`, run on the two pinned rotation files in `data/SOURCES.md` (SHA-256 digests verified by the script before use). Both inputs are proxies with shared ancestry, so this is a methods check, not evidence of forecast skill. No targets younger than 100 Ma were used and nothing was tuned.

## Answer

At 20 and 40 Myr, none of the tested longitude drifts changed the full Euler mean absolute error by more than 0.48° **relative to zero drift**. Only one cell crosses the prespecified 1° flag: Matthews at 80 Myr, drift −0.25 °/Myr, where the error falls from 38.62° to 36.71° (−1.91°). No ranking reversal against either comparator met the 0.5°-each-side rule relative to zero drift.

Follow-up on that flag: at 80 Myr, Matthews still favours holding latitude fixed by 14.11° in the flagged cell. At zero drift its mean advantage is 16.02°. Removing one origin at a time leaves advantages of 11.42° to 19.70°. In contrast, Merdith's 4.08° advantage ranges from −4.13° to 8.42° under the same check: omitting the 220 Ma origin alone reverses the result. That origin accounts for a 53.30° penalty for Euler, and Euler actually wins four of the seven Merdith comparisons. These are sensitivity checks calculated from the per-origin errors below by averaging Euler minus persistence over the six retained origins. They do not estimate a universal forecast horizon.

The drift flag itself also depends on individual origins. Omitting 180 Ma from the two Matthews averages at 80 Myr gives 39.64° with −0.25°/Myr drift and 40.61° with zero drift. The difference calculated before rounding is −0.98°, below the 1° threshold.

## Other findings

1. **The ranking at 40 Myr depends on the reconstruction.** In Merdith, full Euler and great-circle beat persistence by about 1.4° at 20 and 40 Myr, then lose by about 4° at 80 Myr. In Matthews they roughly tie at 20 Myr and lose at 40 Myr (by 1.2°) and 80 Myr (by 16°). Repeating one 20 Myr stage compounds errors; several rows exceed 50°.
2. **The two reconstructions disagree on the target latitude by up to 5.14°** (at 260 Ma). This spread motivates testing sensitivity of paired differences to the reconstruction. It does not define a lower bound on detectable skill: errors in a common target can cancel in paired comparisons.
3. **The two extrapolations produce similar average errors at zero drift.** Their mean absolute errors differ by at most 0.04° after rounding. In 14 of the 16 windows the full stage angle lies within 0.6° of the pole step. The largest difference occurs in Matthews 300→280 Ma (pole step 3.1°, full stage 18.5°). These angle differences alone cannot quantify twist about the spin axis. The cause of the unusually large difference remains unresolved.
4. **The analytic twist bound can be tight.** The observed change in full Euler latitude reached over 99% of the bound (Matthews, origin 180 Ma, 40 Myr, −0.10°/Myr drift). The bound requires only the rotations at the two input ages. It applies to every point on the rigid plate.

## Checks performed

- The script refuses identity defaults. Each orientation is requested with `use_identity_for_missing_plate_ids=False` and rejected if missing or identity at a nonzero age. A test confirms that a missing plate raises an error. The circuits are 802→701→70→0 (Merdith) and 802→701→1→0 (Matthews) at every age used, so both absolute frames come from Africa's polar wander path in their respective files. The two files give different matrices at 200 and 300 Ma.
- The conversion to matrices matches pygplates' own point rotation to 1e-12.
- For every row and nonzero drift, the target and the persistence and great-circle forecasts are invariant to 1e-9. Every change in full Euler latitude is within the n-step twist bound. Every one-step full Euler forecast lies within the analytic extrema.
- Unit tests confirm known rotations are recovered: full Euler under any constant Euler rotation, great circle when the Euler pole lies on the equator, and persistence (and great circle) for pure rotation about the spin axis. They also confirm that both one-step extrema are attained over a full sweep of twists, that 50 random cases respect both bounds, and that antipodal poles are rejected.

## Deviations and limitations

- "Hold origin latitude fixed" is implemented as a persistence forecast (comparison 1 lists it alongside the two rotation methods). The spec does not name the paired differences. The grid reports full Euler minus each comparator; great circle minus persistence follows by subtraction.
- Drift is applied as a longitude correction of `rate × age` to the plate's absolute orientation at each age (including targets). Only the difference between the two window ends (δ = 20 × rate degrees, at most 5°) affects any result, as the spec predicts.
- The 23 rows per reconstruction per drift share overlapping windows and targets (each target age is reused up to three times). The means are descriptive. There is only one marker, a single point on plate 802, which says nothing about the continent's outline.
- Neither driver origins (Africa's polar wander path in each file) nor any physically supported range of drift was checked against literature. The 0.25 °/Myr scale is a test scale, not an uncertainty (see the spec's note on Müller et al.).
- The rotations inside each file may interpolate between, or be influenced by, data at younger ages. The test measures internal extrapolation only.

## Suggested next steps

- Drop the longitude-sensitivity thread at 20–40 Myr. If a model must extrapolate rotations, use the twist bound as a cheap guard rather than drift grids.
- Check whether paired rankings hold against separately derived observations.
- Compare persistence and undamped extrapolation with a damped model at 40–80 Myr. Check Matthews' 300–280 Ma rotation before interpreting that interval.

## Reproduce

From the repository root, after fetching the two files listed in `data/SOURCES.md` into `data/raw/`:

```
PYTHONPATH=src .venv/bin/python -m pytest -q -p no:cacheprovider
PYTHONPATH=src .venv/bin/python -m antarctic_drift.latitude_pilot
```

The second command exits nonzero if any check fails. Its full output follows.

## Script output

### Checks
all invariance, bound and identity checks passed

### Diagnostics
```
merdith   100 Ma: rotation    6.58°, marker lat  -78.15, circuit 802->701->70->0
merdith   120 Ma: rotation   14.44°, marker lat  -70.49, circuit 802->701->70->0
merdith   140 Ma: rotation   17.88°, marker lat  -67.91, circuit 802->701->70->0
merdith   160 Ma: rotation   22.76°, marker lat  -61.37, circuit 802->701->70->0
merdith   180 Ma: rotation   30.11°, marker lat  -52.86, circuit 802->701->70->0
merdith   200 Ma: rotation   31.41°, marker lat  -50.94, circuit 802->701->70->0
merdith   220 Ma: rotation   27.81°, marker lat  -54.50, circuit 802->701->70->0
merdith   240 Ma: rotation   15.85°, marker lat  -67.65, circuit 802->701->70->0
merdith   260 Ma: rotation   10.68°, marker lat  -75.69, circuit 802->701->70->0
merdith   280 Ma: rotation    8.04°, marker lat  -78.91, circuit 802->701->70->0
merdith   300 Ma: rotation    8.47°, marker lat  -81.47, circuit 802->701->70->0
merdith   320 Ma: rotation   12.28°, marker lat  -82.83, circuit 802->701->70->0
merdith origin 300: pole step theta 6.20°, full stage angle 6.33°, beta 171.47°
merdith origin 280: pole step theta 6.47°, full stage angle 7.02°, beta 168.91°
merdith origin 260: pole step theta 4.29°, full stage angle 4.61°, beta 165.69°
merdith origin 240: pole step theta 8.75°, full stage angle 8.78°, beta 157.65°
merdith origin 220: pole step theta 13.48°, full stage angle 13.49°, beta 144.50°
merdith origin 200: pole step theta 4.43°, full stage angle 4.49°, beta 140.94°
merdith origin 180: pole step theta 5.14°, full stage angle 5.23°, beta 142.86°
merdith origin 160: pole step theta 9.34°, full stage angle 9.39°, beta 151.37°
matthews   100 Ma: rotation    4.94°, marker lat  -77.41, circuit 802->701->1->0
matthews   120 Ma: rotation   14.26°, marker lat  -72.56, circuit 802->701->1->0
matthews   140 Ma: rotation   19.29°, marker lat  -69.21, circuit 802->701->1->0
matthews   160 Ma: rotation   23.79°, marker lat  -60.20, circuit 802->701->1->0
matthews   180 Ma: rotation   33.07°, marker lat  -50.22, circuit 802->701->1->0
matthews   200 Ma: rotation   36.28°, marker lat  -45.87, circuit 802->701->1->0
matthews   220 Ma: rotation   26.13°, marker lat  -56.22, circuit 802->701->1->0
matthews   240 Ma: rotation   17.53°, marker lat  -65.96, circuit 802->701->1->0
matthews   260 Ma: rotation   15.03°, marker lat  -70.55, circuit 802->701->1->0
matthews   280 Ma: rotation   14.73°, marker lat  -82.88, circuit 802->701->1->0
matthews   300 Ma: rotation   32.31°, marker lat  -84.48, circuit 802->701->1->0
matthews   320 Ma: rotation   39.18°, marker lat  -70.38, circuit 802->701->1->0
matthews origin 300: pole step theta 20.01°, full stage angle 20.13°, beta 174.48°
matthews origin 280: pole step theta 3.08°, full stage angle 18.53°, beta 172.88°
matthews origin 260: pole step theta 12.39°, full stage angle 13.76°, beta 160.55°
matthews origin 240: pole step theta 5.67°, full stage angle 5.74°, beta 155.96°
matthews origin 220: pole step theta 9.98°, full stage angle 9.98°, beta 146.22°
matthews origin 200: pole step theta 11.77°, full stage angle 11.83°, beta 135.87°
matthews origin 180: pole step theta 9.59°, full stage angle 9.70°, beta 140.22°
matthews origin 160: pole step theta 10.11°, full stage angle 10.11°, beta 150.20°
```

### Summary grid

| Reconstruction | Horizon (Myr) | Drift (°/Myr) | n | MAE persistence | MAE great circle | MAE full Euler | Euler − persistence | Euler − great circle | Euler MAE change vs zero drift |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| matthews | 20 | -0.25 | 8 | 7.74 | 7.63 | 7.41 | -0.33 | -0.22 | -0.22 |
| matthews | 20 | -0.10 | 8 | 7.74 | 7.63 | 7.54 | -0.20 | -0.09 | -0.08 |
| matthews | 20 | +0.00 | 8 | 7.74 | 7.63 | 7.62 | -0.12 | -0.00 | +0.00 |
| matthews | 20 | +0.10 | 8 | 7.74 | 7.63 | 7.71 | -0.04 | +0.08 | +0.08 |
| matthews | 20 | +0.25 | 8 | 7.74 | 7.63 | 7.82 | +0.08 | +0.20 | +0.20 |
| matthews | 40 | -0.25 | 8 | 14.62 | 15.84 | 15.36 | +0.74 | -0.48 | -0.48 |
| matthews | 40 | -0.10 | 8 | 14.62 | 15.84 | 15.67 | +1.06 | -0.17 | -0.17 |
| matthews | 40 | +0.00 | 8 | 14.62 | 15.84 | 15.84 | +1.22 | +0.00 | +0.00 |
| matthews | 40 | +0.10 | 8 | 14.62 | 15.84 | 15.98 | +1.36 | +0.14 | +0.14 |
| matthews | 40 | +0.25 | 8 | 14.62 | 15.84 | 16.13 | +1.51 | +0.29 | +0.29 |
| matthews | 80 | -0.25 | 7 | 22.60 | 38.58 | 36.71 | +14.11 | -1.87 | -1.91 |
| matthews | 80 | -0.10 | 7 | 22.60 | 38.58 | 37.96 | +15.36 | -0.62 | -0.66 |
| matthews | 80 | +0.00 | 7 | 22.60 | 38.58 | 38.62 | +16.02 | +0.04 | +0.00 |
| matthews | 80 | +0.10 | 7 | 22.60 | 38.58 | 39.13 | +16.53 | +0.55 | +0.51 |
| matthews | 80 | +0.25 | 7 | 22.60 | 38.58 | 39.60 | +17.00 | +1.02 | +0.98 |
| merdith | 20 | -0.25 | 8 | 5.94 | 4.57 | 4.46 | -1.47 | -0.11 | -0.08 |
| merdith | 20 | -0.10 | 8 | 5.94 | 4.57 | 4.52 | -1.42 | -0.06 | -0.03 |
| merdith | 20 | +0.00 | 8 | 5.94 | 4.57 | 4.55 | -1.39 | -0.03 | +0.00 |
| merdith | 20 | +0.10 | 8 | 5.94 | 4.57 | 4.58 | -1.36 | +0.00 | +0.03 |
| merdith | 20 | +0.25 | 8 | 5.94 | 4.57 | 4.61 | -1.32 | +0.04 | +0.07 |
| merdith | 40 | -0.25 | 8 | 11.40 | 9.94 | 10.12 | -1.28 | +0.18 | +0.15 |
| merdith | 40 | -0.10 | 8 | 11.40 | 9.94 | 10.05 | -1.35 | +0.11 | +0.07 |
| merdith | 40 | +0.00 | 8 | 11.40 | 9.94 | 9.97 | -1.43 | +0.04 | +0.00 |
| merdith | 40 | +0.10 | 8 | 11.40 | 9.94 | 9.89 | -1.51 | -0.05 | -0.09 |
| merdith | 40 | +0.25 | 8 | 11.40 | 9.94 | 9.82 | -1.58 | -0.12 | -0.16 |
| merdith | 80 | -0.25 | 7 | 20.33 | 24.38 | 24.36 | +4.03 | -0.03 | -0.05 |
| merdith | 80 | -0.10 | 7 | 20.33 | 24.38 | 24.42 | +4.09 | +0.04 | +0.02 |
| merdith | 80 | +0.00 | 7 | 20.33 | 24.38 | 24.41 | +4.08 | +0.02 | +0.00 |
| merdith | 80 | +0.10 | 7 | 20.33 | 24.38 | 24.33 | +4.00 | -0.05 | -0.07 |
| merdith | 80 | +0.25 | 7 | 20.33 | 24.38 | 24.12 | +3.79 | -0.26 | -0.28 |

### Flags

- matthews h80 drift -0.25: full Euler MAE moves -1.91°

### Per-origin absolute errors (degrees)

| Reconstruction | Origin | Horizon | Target (Ma) | Target lat | Err persistence | Err great circle | Err Euler -0.25 | Err Euler -0.10 | Err Euler +0.00 | Err Euler +0.10 | Err Euler +0.25 | Twist bound at ±0.25 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| matthews | 300 | 20 | 280 | -82.88 | 1.60 | 14.65 | 14.00 | 14.28 | 14.45 | 14.63 | 14.89 | 1.71 |
| matthews | 300 | 40 | 260 | -70.55 | 13.93 | 21.97 | 20.84 | 21.33 | 21.64 | 21.93 | 22.34 | 4.92 |
| matthews | 300 | 80 | 220 | -56.22 | 28.26 | 47.40 | 44.43 | 45.90 | 46.69 | 47.33 | 47.99 | 14.18 |
| matthews | 280 | 20 | 260 | -70.55 | 12.33 | 9.97 | 10.81 | 10.69 | 10.61 | 10.53 | 10.42 | 0.27 |
| matthews | 280 | 40 | 240 | -65.96 | 16.92 | 11.88 | 14.12 | 13.77 | 13.55 | 13.33 | 13.02 | 0.80 |
| matthews | 280 | 80 | 200 | -45.87 | 37.00 | 26.22 | 32.72 | 31.63 | 30.93 | 30.26 | 29.32 | 2.57 |
| matthews | 260 | 20 | 240 | -65.96 | 4.59 | 7.78 | 7.55 | 7.64 | 7.69 | 7.73 | 7.77 | 1.07 |
| matthews | 260 | 40 | 220 | -56.22 | 14.33 | 10.43 | 9.64 | 9.97 | 10.14 | 10.28 | 10.41 | 3.16 |
| matthews | 260 | 80 | 180 | -50.22 | 20.33 | 29.20 | 25.61 | 27.19 | 28.00 | 28.61 | 29.13 | 9.96 |
| matthews | 240 | 20 | 220 | -56.22 | 9.73 | 4.78 | 4.54 | 4.66 | 4.74 | 4.83 | 4.97 | 0.49 |
| matthews | 240 | 40 | 200 | -45.87 | 20.08 | 9.96 | 9.40 | 9.66 | 9.86 | 10.09 | 10.48 | 1.48 |
| matthews | 240 | 80 | 160 | -60.20 | 5.76 | 15.03 | 16.23 | 15.75 | 15.27 | 14.66 | 13.53 | 4.87 |
| matthews | 220 | 20 | 200 | -45.87 | 10.35 | 0.51 | 0.41 | 0.46 | 0.51 | 0.57 | 0.67 | 0.87 |
| matthews | 220 | 40 | 180 | -50.22 | 6.00 | 13.71 | 13.91 | 13.83 | 13.72 | 13.56 | 13.25 | 2.57 |
| matthews | 220 | 80 | 140 | -69.21 | 12.99 | 52.52 | 52.68 | 52.76 | 52.53 | 52.05 | 50.92 | 8.27 |
| matthews | 200 | 20 | 180 | -50.22 | 4.35 | 15.17 | 14.66 | 14.92 | 15.08 | 15.23 | 15.44 | 1.02 |
| matthews | 200 | 40 | 160 | -60.20 | 14.32 | 36.21 | 34.76 | 35.53 | 35.97 | 36.37 | 36.87 | 3.02 |
| matthews | 200 | 80 | 120 | -72.56 | 26.69 | 70.98 | 66.15 | 68.82 | 70.27 | 71.43 | 72.61 | 9.57 |
| matthews | 180 | 20 | 160 | -60.20 | 9.98 | 7.29 | 6.25 | 6.73 | 7.05 | 7.38 | 7.88 | 0.83 |
| matthews | 180 | 40 | 140 | -69.21 | 18.99 | 15.63 | 12.46 | 13.94 | 14.93 | 15.92 | 17.40 | 2.48 |
| matthews | 180 | 80 | 100 | -77.41 | 27.19 | 28.71 | 19.12 | 23.69 | 26.65 | 29.54 | 33.70 | 7.98 |
| matthews | 160 | 20 | 140 | -69.21 | 9.01 | 0.86 | 1.03 | 0.94 | 0.85 | 0.75 | 0.57 | 0.88 |
| matthews | 160 | 40 | 120 | -72.56 | 12.36 | 6.92 | 7.75 | 7.36 | 6.91 | 6.33 | 5.27 | 2.60 |
| merdith | 300 | 20 | 280 | -78.91 | 2.56 | 1.98 | 1.59 | 1.78 | 1.90 | 2.02 | 2.19 | 0.54 |
| merdith | 300 | 40 | 260 | -75.69 | 5.78 | 4.27 | 3.41 | 3.84 | 4.10 | 4.35 | 4.70 | 1.61 |
| merdith | 300 | 80 | 220 | -54.50 | 26.97 | 5.11 | 7.08 | 6.05 | 5.45 | 4.93 | 4.29 | 5.31 |
| merdith | 280 | 20 | 260 | -75.69 | 3.23 | 1.69 | 1.19 | 1.39 | 1.52 | 1.65 | 1.82 | 0.56 |
| merdith | 280 | 40 | 240 | -67.65 | 11.26 | 0.62 | 1.79 | 1.30 | 1.00 | 0.72 | 0.32 | 1.68 |
| merdith | 280 | 80 | 200 | -50.94 | 27.97 | 5.10 | 8.00 | 6.73 | 5.98 | 5.32 | 4.50 | 5.52 |
| merdith | 260 | 20 | 240 | -67.65 | 8.04 | 4.37 | 4.62 | 4.50 | 4.43 | 4.36 | 4.26 | 0.37 |
| merdith | 260 | 40 | 220 | -54.50 | 21.19 | 13.63 | 14.30 | 13.98 | 13.79 | 13.61 | 13.37 | 1.12 |
| merdith | 260 | 80 | 180 | -52.86 | 22.83 | 7.18 | 9.06 | 8.11 | 7.58 | 7.12 | 6.60 | 3.70 |
| merdith | 240 | 20 | 220 | -54.50 | 13.15 | 4.74 | 4.60 | 4.69 | 4.76 | 4.84 | 4.97 | 0.76 |
| merdith | 240 | 40 | 200 | -50.94 | 16.71 | 0.25 | 0.55 | 0.36 | 0.19 | 0.01 | 0.37 | 2.26 |
| merdith | 240 | 80 | 160 | -61.37 | 6.28 | 27.94 | 28.46 | 28.19 | 27.79 | 27.22 | 26.06 | 7.34 |
| merdith | 220 | 20 | 200 | -50.94 | 3.56 | 9.75 | 9.86 | 9.79 | 9.73 | 9.66 | 9.52 | 1.16 |
| merdith | 220 | 40 | 180 | -52.86 | 1.64 | 25.04 | 25.26 | 25.13 | 24.98 | 24.78 | 24.36 | 3.43 |
| merdith | 220 | 80 | 140 | -67.91 | 13.41 | 66.89 | 67.10 | 67.11 | 66.71 | 66.01 | 64.37 | 10.71 |
| merdith | 200 | 20 | 180 | -52.86 | 1.92 | 5.62 | 5.37 | 5.51 | 5.59 | 5.67 | 5.79 | 0.39 |
| merdith | 200 | 40 | 160 | -61.37 | 10.43 | 17.94 | 17.20 | 17.61 | 17.85 | 18.08 | 18.38 | 1.16 |
| merdith | 200 | 80 | 120 | -70.49 | 19.55 | 34.89 | 32.51 | 33.87 | 34.65 | 35.31 | 36.08 | 3.83 |
| merdith | 180 | 20 | 160 | -61.37 | 8.51 | 7.13 | 6.61 | 6.87 | 7.04 | 7.22 | 7.48 | 0.45 |
| merdith | 180 | 40 | 140 | -67.91 | 15.05 | 12.90 | 11.32 | 12.11 | 12.64 | 13.17 | 13.97 | 1.34 |
| merdith | 180 | 80 | 100 | -78.15 | 25.29 | 23.56 | 18.27 | 20.91 | 22.68 | 24.42 | 26.96 | 4.42 |
| merdith | 160 | 20 | 140 | -67.91 | 6.54 | 1.31 | 1.86 | 1.60 | 1.41 | 1.20 | 0.88 | 0.81 |
| merdith | 160 | 40 | 120 | -70.49 | 9.12 | 4.84 | 7.14 | 6.04 | 5.24 | 4.39 | 3.05 | 2.41 |
