# Pole Transfer to East Antarctica (Plate 802)

`src/antarctic_drift/transfer.py` exposes `VaesCircuit`, which loads and SHA-256-verifies the pinned Vaes et al. (2023) plate circuit (`data/raw/Euler_poles_plate_circuit.csv`) and returns active 3×3 rotation matrices mapping a source plate's Cartesian paleomagnetic pole into East Antarctica (plate `802`) coordinates at exact integer Ma.

## Source Lineage

All rotation inputs come from Vaes et al. (2023), *Earth-Science Reviews* 104547 ([doi:10.1016/j.earscirev.2023.104547](https://doi.org/10.1016/j.earscirev.2023.104547)), Zenodo archive [doi:10.5281/zenodo.10727855](https://doi.org/10.5281/zenodo.10727855) (CC BY 4.0; digests pinned in `data/SOURCES.md`):

- `data/raw/Euler_poles_plate_circuit.csv` (SHA-256 `3e5f9687c6c8e55fb05d69e62d7609f5633cc8ffe5966be3651029a8e135ff90`): 6,260 rows across 24 plate IDs with columns `plate_ID,age,EP_lat,EP_lon,EP_ang`.
- `data/raw/Global_APWP.ipynb`: Cell 5 reads and filters `Table_S2.xlsx`; Cell 7 loads `Euler_poles_plate_circuit.csv` into `EP_data`; Cell 10 rotates poles with `get_rotated_vgps(..., EP_data, output_type='rvgps')`; Cell 12 tabulates the resulting global APWP in South Africa (`701`) coordinates.
- `data/raw/APWP_functions.py`: `rotate_with_ep` (line 175) looks up `(plate_ID, round(age))` in `EP_data` and calls `pt_rot` (line 408), which applies an active right-handed Rodrigues rotation (Cox & Hart, 1986, Box 7-3) counterclockwise around the unit Euler pole `E(EP_lat, EP_lon)` by `EP_ang` degrees.
- `data/raw/Table_S2.xlsx` (Row 1 notes): defines `plat/plon` as south paleopole coordinates, `Rlat/Rlon` as paleopole coordinates in the South Africa frame, and `EP_lat/EP_lon/EP_ang` as total reconstruction parameters rotating the paleopole to South Africa coordinates.

## Reference Frame and Rotation Composition

Observed in `Euler_poles_plate_circuit.csv`, plate `701` (South Africa) has `(0, 0, 0)` for all 331 integer ages (`0–330 Ma`), and every plate has `EP_ang = 0` at `0 Ma`. Each row `(P, t)` therefore specifies the finite relative rotation $R_{P \to 701}(t) \in SO(3)$ taking a Cartesian paleopole vector $v_P$ from present-day coordinates of plate $P$ into present-day coordinates of plate `701`.

If $M_P(t)$ is the active finite rotation moving plate $P$ from its present position to its paleogeographic position at age $t$, then an apparent pole satisfies $v_P = M_P(t)^T s$ (where $s$ is the spin axis) and $R_{P \to 701}(t) = M_{701}(t)^T M_P(t)$. Composing through `701` into East Antarctica (`802`) gives:

$$R_{P \to 802}(t) = R_{802 \to 701}(t)^T R_{P \to 701}(t) = M_{802}(t)^T M_P(t).$$

Key properties:

- **Frame independence:** Any global rotation $Q(t)$ left-multiplying all $M_P(t)$ (including arbitrary absolute longitude shifts) cancels in $M_{802}(t)^T M_P(t)$. The transfer depends solely on the relative plate circuit between $P$ and `802`.
- **Identity boundaries:** $R_{802 \to 802}(t) = I$ for all covered ages `0–330 Ma`, $R_{P \to 802}(0) = I$ for all 24 plates, and $R_{701 \to 802}(t) = R_{802 \to 701}(t)^T$.

## Polarity Convention

`Table_S2.xlsx` (Row 1 notes) specifies **south paleomagnetic poles**. All 152 filtered development rows with `min_age >= 100 Ma` have `plat < 0`.

Because $R_{P \to 802}(t)$ is linear ($R(-v) = -Rv$), `VaesCircuit.matrix(plate, age)` preserves polarity:

- A Cartesian **south** pole $p_S$ on `plate` maps to a **south** pole $p_{S,802} = R_{P \to 802}(t)\,p_S$ in plate `802` coordinates.
- A Cartesian **north** pole $p_N = -p_S$ maps to the corresponding **north** pole $p_{N,802} = -p_{S,802}$.
- **Paleolatitude sign:** For a site unit vector $x$ fixed to plate `802`, paleolatitude is $\lambda = \arcsin(x \cdot p_{N,802}) = \arcsin(-x \cdot p_{S,802}) = \angle(p_{S,802}, x) - 90^\circ$. Passing a south pole into a north-pole formula (`arcsin(x · p)`) flips the hemisphere sign.

## Assumptions and Limitations

- **Exact integer Ma only:** `VaesCircuit.matrix(plate, age)` requires exact integer `plate` and `age` (rejecting floats, booleans, `None`, and missing/non-finite CSV entries with `TypeError`/`ValueError`). Unlike `APWP_functions.py:rotate_with_ep`, it does not silently round fractional ages and does not interpolate between 1 Myr rows; callers control age rounding or discretization explicitly.
- **Incomplete plate age coverage:** 17 plates (including `701` and `802`) cover `0–330 Ma`, while 7 plates end earlier (`803`: `0–140 Ma`; `601`, `602`: `0–130 Ma`; `304`, `901`: `0–83 Ma`; `2007`: `0–38 Ma`; `911`: `0–22 Ma`). Requests outside a plate's table range raise `ValueError`.
- **Fixed Gondwana fit before 182 Ma:** In the CSV, plate `802` relative to `701` is constant at `(-8.609°, -33.756°, 57.421°)` across `182–330 Ma`.
- **Circuit dependence (validation caveat):** Transferring observations from $P \neq 802$ into plate `802` injects relative-motion reconstruction assumptions and circuit uncertainty. In hindcasting, transferred poles are proxy/circuit-dependent evidence rather than direct plate-`802` measurements (see `docs/research/coverage.md`).
- **CSV vs. Table S2 columns:** `Global_APWP.ipynb` rotates exclusively with `Euler_poles_plate_circuit.csv`, not the `EP_*` columns printed in `Table_S2.xlsx`. On development rows (`min_age >= 100 Ma`), exact-integer-age rows agree with `Table_S2.xlsx` `Rlat/Rlon` within `< 0.05°`; fractional-age rows can differ slightly due to integer rounding in the CSV, and one fractional-age row (plate `202` at `157.6 Ma`) has a different Euler pole between the spreadsheet and the CSV (`2.62°` shift).

## Verification

Implemented in `tests/test_transfer.py` and run with `.venv/bin/pytest -q` (all tests use synthetic rotations or development-age magnetic observations with `min_age >= 100 Ma` only; ages `< 100 Ma` remain untouched):

1. **Known rotations and frame invariance:** `euler_matrix` reproduces analytic 90° cardinal rotations to machine precision (`1e-15`). On a synthetic three-plate circuit (`701`, `101`, `802`) built via `pygplates.FiniteRotation`, `VaesCircuit.matrix(101, 150)` recovers the exact apparent south pole on `802`, preserves north/south polarity, matches the site paleolatitude sign, and is invariant under an arbitrary global rotation $Q$ (`1e-12`).
2. **Source-code parity:** The test executes the original `rotate_with_ep` and `pt_rot` functions from the pinned `data/raw/APWP_functions.py`, supplying local spherical conversions in place of PmagPy. Results match `VaesCircuit.to_reference` and round-trip `to_reference(802, age) @ matrix(plate, age)` to `1e-12` across tested plates and ages. A separate test matches `pygplates.FiniteRotation` composition (`rot_802.get_inverse() * rot_p`) to `1e-12`.
3. **Independent rotation-sense and development-data checks (`>= 100 Ma`):**
   - Against `data/raw/merdith.rot` anchored at `802`, `VaesCircuit.matrix(801, age)` agrees to `< 0.01°` at 180, 200, 250 and 300 Ma, and `VaesCircuit.matrix(701, age)` agrees within `< 1.5°` at 100, 150, 180, 200 and 300 Ma (inverting the sense produces `> 50°` error).
   - Across the 175–190 Ma development cluster in `Table_S2.xlsx`, transferring the 15 non-`802` poles into `802` clusters around the 3 direct plate-`802` Kirkpatrick/Ferrar poles (median separation `10.2°`, max `20.2°`), whereas the inverted sense (`R_802 @ R_p`) lands `> 100°` away (median `108.4°`).
4. **Input validation:** Verified rejection of tampered CSV SHA-256, malformed/missing/NaN/duplicate CSV entries, non-integer `plate`/`age` arguments (`float`, `bool`, `None`, `str`), and missing `(plate, age)` or `(802, age)` pairs.
