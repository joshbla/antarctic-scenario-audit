# Two-Plate Hellinger Fits for the Southwest Indian Ridge (SWIR)

`src/antarctic_drift/hellinger.py` loads the pinned Cande & Patriat (2015) Table 2 SWIR magnetic-anomaly and fracture-zone picks (`data/raw/swir.zip`), fits two-plate finite rotations directly from picks without importing reference rotations, and evaluates unscaled weighted Hellinger residuals and left-perturbation covariances.

## Source Archive and Lineage

Inputs come from the pinned GSFML archive `data/raw/swir.zip` (SHA-256 `4d90cdb21d73d920b61586dc1f3a361dca272c471d0c0155632811285b69930f`, recorded in `data/SOURCES.md`), corresponding to Table 2 of Cande & Patriat (2015), *Geophysical Journal International* 200, 227–243 ([doi:10.1093/gji/ggu392](https://doi.org/10.1093/gji/ggu392)):

- Directory inside archive: `Cande+Patriat_2015_GJI/SWIR_Tbl2/`.
- Twelve chron pairs (`ANT-AFR.<chron>.SWIR_Tbl2.data.Cande+Patriat_2015_GJI.pick` and `*.model.*.txt`): `C34y`, `C33o`, `C33y`, `C32y`, `C31y`, `C28y`, `C26y`, `C24o`, `C23o`, `C22o`, `C21o`, `C20o`.
- **Chron label note:** Archive key `C32y` corresponds to Table 2 row `32Ay` (GTS12 age 71.449 Ma in Table 1, distinct from `32y` at 71.939 Ma). `load()` preserves the archive filename key `'C32y'`.
- **Flank assignment** (observed in `description.Cande+Patriat_2015_GJI.pdf`, pick coordinates, and pick comments):
  - `flank == 1`: Antarctic plate (`ANT`, latitudes roughly −61° to −36°).
  - `flank == 2`: African plate (`AFR`, latitudes roughly −49° to −27°).

## Public API

- `load() -> dict[str, np.ndarray]`: verifies the SHA-256 digest of `data/raw/swir.zip` and returns a dictionary keyed `'C34y'`, `'C33o'`, ..., `'C20o'`. Each value is an `n × 5` `float64` array with columns `[flank, segment, lat, lon, sigma]` (`lat`, `lon` in degrees; `sigma` in km) containing only active picks (`1 <= segment <= N`, where `N` is the pick file's header section count).
- `loss(rows, rotation) -> float`: returns the unscaled summed weighted squared great-circle residual $r(R)$ for an active `scipy.spatial.transform.Rotation`.
- `fit(rows) -> tuple[Rotation, np.ndarray]`: fits `rows` directly from pick-derived initialization (without reading any archived model) and returns `(rotation, cov_left)`, where `cov_left` is the `3 × 3` $\hat{\kappa}$-scaled covariance matrix in $\text{rad}^2$ for left perturbations.
- `fit_details(rows, *, grad_tol=DEFAULT_GRAD_TOL) -> FitResult`: runs the same checked fit and returns full diagnostics:
  - **Fit outputs:** `rotation`, `loss`, `df`, `kappahat`, `n_points`, `n_segments`, `h112_left`, `h112_right`, `cov_left_unscaled`, `cov_right_unscaled`, `cov_left`, `cov_right`, `grad_norm`.
  - **Optimizer check diagnostics:** `grad_norm_normalized` ($\|\nabla_{\text{left}} r(\hat{R})\|_2 / \sum_i w_i$, dimensionless and invariant to $\sigma$ scale, $R_E$, and $n$), `optimizer_status` (`0` or `2`), `optimizer_message`, `optimizer_nit`, `optimizer_precision_limited` (`optimizer_status == 2`).
  - **Identifiability and local-minima diagnostics (separate from optimizer validity):** `h112_cond` (condition number of $H_{11.2}$), `n_starts`, `n_converged_starts`, `n_distinct_minima` (converged starts clustered within $10^{-3}\,\text{rad} \approx 0.057^\circ$), `second_best_loss` (unscaled loss of the best converged start in a distinct basin, or `None`), `centroid_gap_deg` (rotation angle in degrees from the primary Kabsch centroid start).
- **Exceptions:**
  - `OptimizationError` (subclass of `RuntimeError`): optimizer numerical validity failed—abnormal termination (`status not in (0, 2)`, such as exceeding `maxiter` or NaN status), non-finite iterates or final outputs, final `grad_norm_normalized > grad_tol`, or an unconverged start achieving a strictly lower loss than the best converged start.
  - `SingularInformationError` (subclass of `ValueError`): raised after optimizer checks pass if $H_{11.2}$ is non-finite, non-positive-definite, or numerically singular (invalid or non-positive-definite inverse / non-finite covariance).
  - `ValueError`: invalid input arrays, overflowed/underflowed $\sigma$ weights, invalid `grad_tol`, insufficient `df <= 0`, segments with fewer than 2 picks, no two-flank segments, or degenerate collinear segments with no unique great circle.

## Rotation Direction

All rotations are active right-handed rotations (`scipy.spatial.transform.Rotation`, acting on Cartesian column vectors via `rot.apply(v) = rot.as_matrix() @ v`) mapping **flank 1 (Antarctica) onto flank 2 (Africa)**:

$$x_{\text{flank 2}} \approx R \, x_{\text{flank 1}}.$$

Evidence establishing this direction:

1. Evaluating `loss` at the archived `ahat` matrices from `SWIR_Tbl2/*.model` gives $r(\hat{A}) \in [21.8, 209.1]$ when `ahat` acts on flank 1, versus $> 1000$ for the inverse direction.
2. `ahat` agrees with `euler_to_rotation(alat, along, +rho)` and Table 2's `(Lat, Long, +Angle)` up to tabulation precision. The rotation sense corresponds to reconstructing 802 relative to 701 (Africa fixed).
3. Although GSFML `file_format.txt` states that `<plates>` begins with the fixed plate, Cande & Patriat's `ANT-AFR` files follow the moving–fixed convention (`hellinger1.f` plate 1 moving, plate 2 fixed), consistent with Cande & Patriat's Figure 9 caption ("African plate is fixed") and Table 5 composition ($A_{\text{AFR}\to\text{CAP}} = A_{\text{ANT}\to\text{CAP}} A_{\text{ANT}\to\text{AFR}}^T$).

**Converting to Antarctica fixed (`flank 2 -> flank 1`):** Invert the rotation, $R_{\text{ANT}} = R^{-1}$ (`rot.inv()`). Its left-perturbation covariance in Antarctica (flank 1) coordinates is $\Sigma_{\text{left}}(R_{\text{ANT}}) = R^T \Sigma_{\text{left}}(R) R$ (see below).

## Objective Function and Earth Radius Scaling

Following Hellinger (1981) and Chang (1987, 1988), each pick $i$ in segment $j \in \{1, \dots, s\}$ is converted to a unit vector $u_i \in S^2$ with weight $w_i = R_E^2 / \sigma_i^2$. Given $R \in SO(3)$, set $x_i = R u_i$ for flank 1 and $x_i = u_i$ for flank 2. Minimizing the weighted squared distance to segment great-circle unit normals $\eta_j \in S^2$ has the exact closed-form profile objective:

$$r(R) = \sum_{j=1}^{s} \min_{\|\eta_j\|=1} \sum_{i \in j} w_i (\eta_j^T x_i)^2 = \sum_{j=1}^{s} \lambda_{\min}\!\left( M_j(R) \right), \qquad M_j(R) = \sum_{i \in j} w_i x_i x_i^T.$$

In code, $\lambda_{\min}(M_j)$ is evaluated as $\sum_{i \in j} w_i (\eta_j^T x_i)^2$ using the smallest eigenvector $\eta_j$ of $M_j$, avoiding the ~7 digits of floating-point cancellation incurred by `eigvalsh(M_j)[0]` when $\lambda_{\max}(M_j) \sim 5 \times 10^7 \gg \lambda_{\min}(M_j) \sim 1$.

**Earth radius inferred from the archive:** The SWIR model values of `df / kappahat` and `H11.2` are consistent with

$$R_E^2 = 40528473.0\;\text{km}^2 \quad \left(R_E = \sqrt{40528473} \approx 6366.197687788214\;\text{km}\right),$$

which is $(20000 / \pi)^2 = 40528473.457\;\text{km}^2$ ($1^\circ = 111.\overline{1}\;\text{km}$) truncated to 8 digits. Using exact $20000/\pi$ changes unscaled `loss` and `H11.2` by $1.1 \times 10^{-8}$; using mean Earth radius $6371.0\;\text{km}$ changes them by $+0.151\%$. Because $R_E^2$ is an overall positive factor on $r(R)$, the fitted rotation $\hat{R}$ and the $\hat{\kappa}$-scaled covariance $\hat{\Sigma}$ are **completely invariant** to $R_E$ (and to multiplying all $\sigma_i$ by any positive constant).

## Covariance Conventions

Following Chang (1987, 1988), Royer & Chang (1991), and Kirkwood et al. (1999), the asymptotic information matrix is the Schur complement $H_{11.2}$ of the Gauss-Newton normal equations after eliminating the $2s$ great-circle normal perturbations.

For **left perturbations** of $\hat{R}$ in the fixed-plate (flank 2 / Africa) frame,

$$R_{\text{true}} = \exp([u]_\times) \hat{R}, \qquad u \in \mathbb{R}^3 \text{ (rad)},$$

each segment $j$ with eigenpairs $(\lambda_0, \eta_j)$ and $(\lambda_1, \xi_{j,1}), (\lambda_2, \xi_{j,2})$ of $M_j(\hat{R})$ (where $\Xi_j = [\xi_{j,1}, \xi_{j,2}]$) contributes

$$H_{11.2,\text{left}} = \sum_{j=1}^{s} \left( H_{11,j} - H_{12,j} \operatorname{diag}(\lambda_1, \lambda_2)^{-1} H_{12,j}^T \right),$$

where over flank-1 (moving) points $i \in j$ with $\tilde{x}_i = \hat{R} u_i$, $J_{1,i} = \tilde{x}_i \times \eta_j$, $J_{2,i} = \Xi_j^T \tilde{x}_i$, $H_{11,j} = \sum w_i J_{1,i} J_{1,i}^T$, and $H_{12,j} = \sum w_i J_{1,i} J_{2,i}^T$.

Let $\text{df} = n - 2s - 3$ and $\hat{\kappa} = \text{df} / r(\hat{R})$. Then:

| Quantity | Formula | Frame / Perturbation | Notes |
| --- | --- | --- | --- |
| `fit(rows)[1]` (`cov_left`) | $\hat{\kappa}^{-1} H_{11.2,\text{left}}^{-1}$ | Flank 2 (AFR), left: $\exp([u]_\times)\hat{R}$ | $\hat{\kappa}$-scaled; invariant to overall $\sigma$ scale |
| Archived `*.model` `H11.2` | $H_{11.2,\text{right}} = \hat{R}^T H_{11.2,\text{left}} \hat{R}$ | Flank 1 (ANT), right: $\hat{R}\exp([v]_\times)$ | Unscaled ($\kappa = 1$) |
| Archived `*.model` `covariance matrix` & Table 2 `(a..f)` | $H_{11.2,\text{right}}^{-1}$ | Flank 1 (ANT), right: $\hat{R}\exp([v]_\times)$ | Unscaled; Table 2 footnote multiplies by $1/\hat{\kappa}$ |
| Antarctica-fixed left covariance (`R_ant = R.inv()`) | $\hat{R}^T \text{cov\_left}\, \hat{R} = \hat{\kappa}^{-1} H_{11.2,\text{right}}^{-1}$ | Flank 1 (ANT), left: $\exp([w]_\times)\hat{R}^{-1}$ | Equals Table 2 scaled covariance directly |

The archived `H11.2 matrix` agrees with the Gauss-Newton Schur complement. This approximation can differ from the exact second derivative $\frac{1}{2}\nabla^2 r(\hat{R})$ when a segment has large residual relative to $\lambda_1$.

## Pick Filtering, C23o Resolution, and Archive Quirks

Active picks are defined by `1 <= segment <= N`, where `N` is the integer on line 1 of each `.pick` file. This rule matches the archived model's point and section counts on 11 of 12 chrons and resolves the `C23o` discrepancy noted in `docs/research/marine-lineage.md`:

- **C23o (`63` active picks vs archived `66`):** The `C23o` pick file has header `9`, `63` conjugate picks in segments `1..9`, and `3` trailing rows in segment `10` (lines 65–67, all on flank 2 with no flank-1 counterpart). The archived output is consistent with counting the three trailing rows in `n_points` (`df = 66 - 18 - 3 = 45`) while fitting only segments `1..9`. Evidence:
  - At `ahat`, `loss` on segments `1..9` (`n = 63`) is `54.329523584`, matching archived `45 / kappahat = 54.329523573` to $2.0 \times 10^{-10}$, whereas adding segment `10` increases `loss` by `+0.004448` ($8.2 \times 10^{-5}$ relative mismatch).
  - `H11.2` on segments `1..9` matches archived `H11.2` to $2.7 \times 10^{-11}$.
  - `load()` retains only the 63 active picks. Using `df = 63 - 18 - 3 = 42` gives a precision estimate of 0.7731 versus the archived 0.8283. At the same rotation the correction multiplies covariance by `45 / 42 = 15 / 14` (+7.14%) relative to scaling by the unrounded archived precision.
- **C33y malformed inactive lines:** Lines 84–91 of `C33y` have a space after the minus sign (`2 99 -  36.38...`); all 8 belong to inactive `segment == 99` and are skipped before parsing coordinates, while malformed active rows raise `ValueError`.
- **C21o lower-precision archived model:** `ANT-AFR.C21o.SWIR_Tbl2.model.*.txt` has fewer significant digits. The discrepancy in `df / kappahat` is about $4 \times 10^{-7}$ relative (`+2.3e-5` absolute).
- **Shared C23o/C24o fracture-zone coordinates:** As documented in the [marine audit](../research/marine-lineage.md), `C23o` and `C24o` share 27 exact coordinates across both flanks. `load()` retains all active picks to reproduce Table 2; downstream hindcasts filter shared observations.

## Optimization Without Reference Rotations

Great-circle fitting on $SO(3)$ is non-convex. `fit` and `fit_details` initialize from the input picks using Kabsch/Wahba SVD on the unit centroids of conjugate segments, adding deterministic twists around the mean axis (plus the identity) if centroids are collinear or near-collinear.

Each starting rotation runs tangent-chart BFGS (`exp([v]_x) @ A` with the Hellmann-Feynman gradient and $SO(3)$ left Jacobian; up to 3 re-centerings, `gtol=1e-11`, `maxiter=200`), followed by BFGS in coordinates whitened using the eigendecomposition of $2 H_{11.2,\text{left}}$ (up to 2 re-centerings, `gtol=1e-12`, `maxiter=100`, with eigenvalue floor $\max(10^{-12}, 10^{-10}\lambda_{\max})$ to prevent step blowup on near-singular iterates). Every trial step is guarded against non-finite values and accepted only when it does not increase the objective. If all initial starts fail or the best initial solution lies more than $1^\circ$ from the primary centroid estimate and there are at least three sections, additional starts omit one section at a time from initialization while minimizing the same all-section objective. This heuristic was added after inspecting the [hindcasts](../research/ridge.md); it cannot guarantee global optimality.

### Optimizer Checks vs. Identifiability and Local Minima

`fit_details` separates numerical validity of the optimization from physical identifiability and multi-modality so weak geometries are diagnosed accurately:

1. **Optimizer checks (enforced before forming $H_{11.2}$; failures raise `OptimizationError`):**
   - **Termination:** The winning start's final accepted stage must end with SciPy BFGS `status in (0, 2)` (rejecting `status == 1` max-iteration exhaustion, `status == 3` NaN, and any other abnormal exit). On nonzero-residual fits, float64 rounding in $x_i$ limits objective decreases near the minimum to $\delta f \sim \sqrt{n f}\,\epsilon_{\text{mach}}$, so BFGS line search can legitimately report `status == 2` (precision loss) even at a float64-converged stationary point (observed on SWIR `C33y` and `C28y` at normalized gradients $5.1 \times 10^{-14}$ and $1.0 \times 10^{-12}$); `status == 2` is accepted only when the independent gradient check passes and is flagged via `optimizer_precision_limited=True`.
   - **Finite results:** Iterates, final rotation matrix, unscaled loss ($\ge 0$), and final gradient must all be finite. (Exact zero-residual fits have `kappahat = inf` and exact zero scaled covariances.)
   - **Final gradient:** Re-evaluated independently on the re-orthogonalized `rotation` using the original weights `w2`: `grad_norm_normalized = ||g_left||_2 / sum(w_i)` must satisfy `<= grad_tol` (default `DEFAULT_GRAD_TOL = 1e-8`). This threshold is invariant to overall $\sigma$ scaling, $R_E$, and point duplication, and is independent of $H_{11.2}$ curvature.
   - **Multi-start consistency:** Failed decoy starts at higher loss do not invalidate a lower-loss converged start (reflected in `n_converged_starts < n_starts`), but an unconverged start reaching a strictly lower finite loss than the best converged start raises `OptimizationError`.
2. **Identifiability and local minima (evaluated separately):**
   - A single section leaves along-strike motion free. Reject it and any $H_{11.2}$ with minimum eigenvalue at most $10^{-12}$ times the largest. This relative cutoff allows for cancellation when forming the matrix. These cases, non-finite matrices and invalid or non-positive-definite inverses raise `SingularInformationError` (a `ValueError` subclass).
   - Weakly identifiable but finite positive-definite fits succeed and expose `h112_cond`, `n_starts`, `n_converged_starts`, `n_distinct_minima`, `second_best_loss`, and `centroid_gap_deg` on `FitResult` for downstream physical assessment.

## Verification

Run `.venv/bin/pytest tests/test_hellinger.py -q`. Summary of reproduction across all 12 SWIR Table 2 chrons from `load()` picks alone (no reference rotation imported):

| Chron | Active $n$ (arch.) | $s$ | $\Delta$rot (°) | $L_{\text{fit}}$ | $L_{\text{fit}} - L_{\text{arch}}$ | Rel. err $H_{11.2}^{-1}$ | $\hat{\kappa}_{\text{fit}}$ (arch.) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `C34y` | 122 | 10 | $2.3 \times 10^{-5}$ | 198.11790 | $-1.3 \times 10^{-7}$ | $2.9 \times 10^{-6}$ | 0.4997 (0.4997) |
| `C33o` | 91 | 9 | $3.6 \times 10^{-6}$ | 61.48786 | $-1.4 \times 10^{-8}$ | $4.7 \times 10^{-7}$ | 1.1384 (1.1384) |
| `C33y` | 67 | 9 | $6.8 \times 10^{-6}$ | 48.85293 | $-2.1 \times 10^{-8}$ | $4.6 \times 10^{-7}$ | 0.9416 (0.9416) |
| `C32y` | 83 | 11 | $2.9 \times 10^{-6}$ | 49.96457 | $-2.4 \times 10^{-8}$ | $8.2 \times 10^{-7}$ | 1.1608 (1.1608) |
| `C31y` | 95 | 12 | $1.1 \times 10^{-5}$ | 209.09396 | $-1.3 \times 10^{-7}$ | $5.3 \times 10^{-6}$ | 0.3252 (0.3252) |
| `C28y` | 61 | 8 | $2.8 \times 10^{-6}$ | 69.60728 | $-2.2 \times 10^{-8}$ | $1.1 \times 10^{-6}$ | 0.6034 (0.6034) |
| `C26y` | 46 | 5 | $1.6 \times 10^{-5}$ | 21.84768 | $-1.4 \times 10^{-8}$ | $2.7 \times 10^{-5}$ | 1.5105 (1.5105) |
| `C24o` | 104 | 15 | $2.9 \times 10^{-6}$ | 130.87575 | $-3.0 \times 10^{-8}$ | $1.7 \times 10^{-6}$ | 0.5425 (0.5425) |
| `C23o` | 63 (66) | 9 | $1.1 \times 10^{-5}$ | 54.32952 | $-2.1 \times 10^{-8}$ | $1.3 \times 10^{-5}$ | 0.7731 (0.8283) |
| `C22o` | 69 | 9 | $1.8 \times 10^{-6}$ | 37.16445 | $-2.4 \times 10^{-8}$ | $7.6 \times 10^{-7}$ | 1.2916 (1.2916) |
| `C21o` | 95 | 12 | $5.5 \times 10^{-6}$ | 57.78483 | $+2.3 \times 10^{-5}$ | $2.3 \times 10^{-6}$ | 1.1768 (1.1768) |
| `C20o` | 75 | 9 | $7.7 \times 10^{-6}$ | 61.71793 | $-1.3 \times 10^{-8}$ | $2.1 \times 10^{-6}$ | 0.8749 (0.8749) |

On all 11 double-precision archived models, `fit` achieves a slightly lower loss than `hellinger1.f`'s Nelder-Mead solution (by $10^{-8}$–$10^{-7}$); evaluating `loss` and `H11.2` at the archived `ahat` matches `df / kappahat` and `H11.2` to $10^{-10}$–$10^{-12}$. Additional independent tests in `tests/test_hellinger.py` verify finite-difference gradient parity, exact recovery on noiseless $65^\circ$ synthetic data, $SO(3)$ frame equivariance, flank-swap inversion identity, Monte Carlo calibration of the left-perturbation covariance at $60^\circ$, non-contiguous segment subsets, strict rejection of tampered archives or malformed inputs, and separate enforcement of optimizer termination, finiteness, and scale-invariant final gradient checks (`OptimizationError`) versus identifiability (`SingularInformationError` / `h112_cond`) and competing local minima (`n_distinct_minima`, `second_best_loss`, `centroid_gap_deg`).
