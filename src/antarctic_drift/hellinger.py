"""Two-plate Hellinger finite-rotation fits for the Southwest Indian Ridge (SWIR).

Implements docs/models/hellinger.md following Hellinger (1981), Chang (1987, 1988),
Royer & Chang (1991), and Kirkwood et al. (1999), verified against the pinned
Cande & Patriat (2015) Table 2 SWIR archive (data/raw/swir.zip).

Conventions
-----------
Rotation direction:
    Active right-handed rotation R (scipy.spatial.transform.Rotation) mapping
    flank 1 (Antarctica, ANT) onto flank 2 (Africa, AFR):

        x_flank2 ≈ R.apply(x_flank1) = R.as_matrix() @ x_flank1.

    This matches `ahat` and `(Lat, Long, +Angle)` in Cande & Patriat (2015)
    Table 2 and `SWIR_Tbl2/*.model` (Antarctica moving relative to Africa fixed),
    and GPlates `802 -> 701` (`anchor_plate_id=701`). For Antarctica fixed
    (Africa moving onto Antarctica), invert `R_ant = R.inv()`.

Objective (`loss(rows, rotation)`):
    Unscaled summed weighted squared great-circle residual:

        r(R) = sum_{j=1..s} lambda_min(M_j(R)),

    where M_j(R) = sum_{i in j} (EARTH_RADIUS_KM_SQ / sigma_i**2) * x_i x_i^T,
    with x_i = R u_i for flank 1 and x_i = u_i for flank 2, and
    `EARTH_RADIUS_KM_SQ = 40528473.0` (matching Chang's `hellinger1.f` scaling,
    approximating (20000 / pi)^2).

Covariance (`fit(rows)`):
    Returns `(rotation, cov_left)` where `cov_left` is the 3x3 kappa-hat-scaled
    asymptotic covariance matrix in rad^2 for left perturbations:

        R_true = Rotation.from_rotvec(u) * R_hat,   u ~ N(0, cov_left),

    where `u` is expressed in the fixed plate (flank 2 / Africa) frame:

        cov_left = (r(R_hat) / df) * H112_left^{-1}
                 = (1 / kappahat) * (R_hat @ H112_right^{-1} @ R_hat.T),

    with `df = n - 2*s - 3`. In Cande & Patriat Table 2 and `*.model`, the
    printed `covariance matrix` is the unscaled right-perturbation matrix
    `H112_right^{-1}` in the moving plate (flank 1 / Antarctica) frame, and
    Table 2's footnote reconstructs `(1 / kappahat) * H112_right^{-1}`. For the
    Antarctica-fixed inverse rotation `R_ant = R_hat.inv()`, left perturbations
    in Antarctica coordinates have covariance
    `cov_ant_left = R_hat.inv().as_matrix() @ cov_left @ R_hat.as_matrix()
                  = (1 / kappahat) * H112_right^{-1}`.

Optimizer checks vs. identifiability (`fit_details(rows)`):
    `fit_details` enforces optimizer numerical validity—clean or precision-limited
    BFGS termination (`status in (0, 2)`), finite iterates and outputs, and
    scale-invariant stationarity (`grad_norm_normalized = ||g_left||_2 / sum(w_i)
    <= grad_tol`, default `1e-8`)—raising `OptimizationError(RuntimeError)` on
    failure. Identifiability (`H11.2` singularity/conditioning) and multi-start
    local minima are evaluated separately: singular or non-positive-definite
    `H11.2` raises `SingularInformationError(ValueError)`, while valid positive-
    definite fits report `h112_cond`, `n_starts`, `n_converged_starts`,
    `n_distinct_minima`, `second_best_loss`, and `centroid_gap_deg` on `FitResult`.
"""

from __future__ import annotations

import hashlib
import math
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"

ARCHIVE_FILENAME = "swir.zip"
ARCHIVE_PATH = RAW / ARCHIVE_FILENAME
ARCHIVE_SHA256 = "4d90cdb21d73d920b61586dc1f3a361dca272c471d0c0155632811285b69930f"
SWIR_PREFIX = "Cande+Patriat_2015_GJI/SWIR_Tbl2/"

# Ordered oldest to youngest. Note: archive key 'C32y' corresponds to Table 2 row '32Ay'.
CHRONS: tuple[str, ...] = (
    "C34y",
    "C33o",
    "C33y",
    "C32y",
    "C31y",
    "C28y",
    "C26y",
    "C24o",
    "C23o",
    "C22o",
    "C21o",
    "C20o",
)

# Exact squared Earth radius (km^2) used by hellinger1.f to convert km sigmas to radians:
# (20000 / pi)^2 = 40528473.4569..., truncated to 40528473.0 (R_E ≈ 6366.197687788214 km).
# Changing R_E scales `loss` and `H11.2` by a constant factor but leaves the fitted rotation
# and the kappa-hat-scaled covariance completely invariant.
EARTH_RADIUS_KM_SQ = 40528473.0
EARTH_RADIUS_KM = math.sqrt(EARTH_RADIUS_KM_SQ)

# Default stationarity threshold on the dimensionless weight-normalized gradient norm
# ||g_left||_2 / sum(w_i) (invariant to overall sigma scale, Earth radius, and point count).
DEFAULT_GRAD_TOL = 1e-8
_MINIMA_CLUSTER_RAD = 1e-3  # ~0.057 deg; separates distinct converged basins from float jitter
_STAGE1_MAXITER = 200
_STAGE2_MAXITER = 100


class OptimizationError(RuntimeError):
    """Raised when Hellinger optimization fails numerical validity checks.

    Covers abnormal optimizer termination (such as exceeding `maxiter` or NaN
    status), non-finite optimization outputs, final normalized gradient exceeding
    `grad_tol`, or an unconverged multi-start candidate achieving a strictly lower
    loss than the best converged candidate. Kept separate from identifiability /
    covariance singularity (`SingularInformationError`).
    """


class SingularInformationError(ValueError):
    """Raised when H11.2 is non-finite, non-positive-definite, or numerically singular.

    Subclasses `ValueError` for compatibility while separating identifiability /
    covariance invertibility failures from optimizer failures (`OptimizationError`).
    """


@dataclass(frozen=True)
class FitResult:
    """Full output of a two-plate Hellinger fit (rotation maps flank 1 -> flank 2)."""

    rotation: Rotation
    loss: float
    df: int
    kappahat: float
    n_points: int
    n_segments: int
    h112_left: np.ndarray
    h112_right: np.ndarray
    cov_left_unscaled: np.ndarray
    cov_right_unscaled: np.ndarray
    cov_left: np.ndarray
    cov_right: np.ndarray
    grad_norm: float
    # Optimizer numerical checks (verified before returning; failures raise OptimizationError)
    grad_norm_normalized: float
    optimizer_status: int
    optimizer_message: str
    optimizer_nit: int
    optimizer_precision_limited: bool
    # Identifiability and multi-start local-minima diagnostics (separate from optimizer checks)
    h112_cond: float
    n_starts: int
    n_converged_starts: int
    n_distinct_minima: int
    second_best_loss: float | None
    centroid_gap_deg: float


@dataclass(frozen=True)
class ArchivedModel:
    """Parsed contents of a `SWIR_Tbl2/*.model` output file from hellinger1."""

    chron: str
    lat_deg: float
    lon_deg: float
    angle_deg: float
    kappahat: float
    df: int
    xchi: float
    n_points: int
    n_segments: int
    ahat: np.ndarray
    cov_unscaled: np.ndarray
    h112: np.ndarray

    @property
    def rotation(self) -> Rotation:
        return Rotation.from_matrix(self.ahat)

    @property
    def unscaled_loss(self) -> float:
        return self.df / self.kappahat


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_archive(
    path: Path | str = ARCHIVE_PATH,
    expected_sha256: str = ARCHIVE_SHA256,
) -> Path:
    archive_path = Path(path)
    actual = file_sha256(archive_path)
    if actual != expected_sha256:
        raise ValueError(f"{archive_path} has SHA-256 {actual}, expected {expected_sha256}")
    return archive_path


def euler_to_rotation(lat_deg: float, lon_deg: float, angle_deg: float) -> Rotation:
    """Build an active right-handed Rotation from Euler pole (lat, lon, angle) in degrees."""
    lat_r = math.radians(float(lat_deg))
    lon_r = math.radians(float(lon_deg))
    ang_r = math.radians(float(angle_deg))
    axis = np.array(
        [
            math.cos(lat_r) * math.cos(lon_r),
            math.cos(lat_r) * math.sin(lon_r),
            math.sin(lat_r),
        ],
        dtype=float,
    )
    return Rotation.from_rotvec(axis * ang_r)


def rotation_to_euler(rotation: Rotation) -> tuple[float, float, float]:
    """Convert a Rotation to (lat_deg, lon_deg, angle_deg) with angle_deg >= 0 and lon in (-180, 180]."""
    if not isinstance(rotation, Rotation):
        raise TypeError(f"rotation must be a scipy Rotation, got {type(rotation).__name__}")
    rotvec = rotation.as_rotvec()
    ang_rad = float(np.linalg.norm(rotvec))
    if ang_rad == 0.0:
        return 0.0, 0.0, 0.0
    pole = rotvec / ang_rad
    lat = math.degrees(math.asin(float(np.clip(pole[2], -1.0, 1.0))))
    lon = math.degrees(math.atan2(float(pole[1]), float(pole[0])))
    return lat, lon, math.degrees(ang_rad)


def _latlon_to_xyz(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    lat_r = np.radians(lat_deg)
    lon_r = np.radians(lon_deg)
    cos_lat = np.cos(lat_r)
    return np.column_stack((cos_lat * np.cos(lon_r), cos_lat * np.sin(lon_r), np.sin(lat_r)))


def _parse_pick_text(text: str, *, source: str = "<picks>") -> np.ndarray:
    lines = [(lineno, raw.strip()) for lineno, raw in enumerate(text.splitlines(), start=1) if raw.strip()]
    if not lines:
        raise ValueError(f"{source}: pick file is empty")
    first_lineno, header = lines[0]
    try:
        n_sections = int(header.split()[0])
    except (IndexError, ValueError) as exc:
        raise ValueError(f"{source}:{first_lineno}: invalid section count header {header!r}") from exc
    if n_sections <= 0:
        raise ValueError(f"{source}:{first_lineno}: section count must be positive, got {n_sections}")

    active_rows: list[list[float]] = []
    for lineno, line in lines[1:]:
        parts = line.split()
        if len(parts) < 2:
            raise ValueError(f"{source}:{lineno}: expected at least flank and segment fields, got {line!r}")
        try:
            flank = int(parts[0])
            segment = int(parts[1])
        except ValueError as exc:
            raise ValueError(f"{source}:{lineno}: non-integer flank/segment in {line!r}") from exc
        # Hellinger1 loops only over segments 1..n_sections; segment 99 marks excluded picks
        # (and C23o has 3 one-sided flank-2 rows in segment 10 > header 9 that are excluded from the objective).
        if not 1 <= segment <= n_sections:
            continue
        if len(parts) < 5:
            raise ValueError(f"{source}:{lineno}: active pick has fewer than 5 fields: {line!r}")
        if flank not in (1, 2):
            raise ValueError(f"{source}:{lineno}: flank must be 1 or 2, got {flank}")
        try:
            lat = float(parts[2])
            lon = float(parts[3])
            sigma = float(parts[4])
        except ValueError as exc:
            raise ValueError(f"{source}:{lineno}: non-numeric lat/lon/sigma in active pick {line!r}") from exc
        if not (math.isfinite(lat) and math.isfinite(lon) and math.isfinite(sigma)):
            raise ValueError(f"{source}:{lineno}: non-finite value in active pick {line!r}")
        if not -90.0 <= lat <= 90.0:
            raise ValueError(f"{source}:{lineno}: latitude out of [-90, 90]: {lat}")
        if sigma <= 0.0:
            raise ValueError(f"{source}:{lineno}: sigma must be positive, got {sigma}")
        active_rows.append([float(flank), float(segment), lat, lon, sigma])

    if not active_rows:
        raise ValueError(f"{source}: no active picks found in segments 1..{n_sections}")
    arr = np.asarray(active_rows, dtype=np.float64)
    present_segs = {int(s) for s in np.unique(arr[:, 1])}
    expected_segs = set(range(1, n_sections + 1))
    if present_segs != expected_segs:
        missing = sorted(expected_segs - present_segs)
        raise ValueError(f"{source}: missing active segments {missing} out of 1..{n_sections}")
    for seg in range(1, n_sections + 1):
        seg_flanks = arr[arr[:, 1] == seg, 0]
        if not (np.any(seg_flanks == 1.0) and np.any(seg_flanks == 2.0)):
            raise ValueError(f"{source}: active segment {seg} is missing a conjugate flank")
        if len(seg_flanks) < 3:
            raise ValueError(f"{source}: active segment {seg} has only {len(seg_flanks)} picks (< 3)")
    return arr


def load(
    path: Path | str = ARCHIVE_PATH,
    *,
    expected_sha256: str | None = ARCHIVE_SHA256,
) -> dict[str, np.ndarray]:
    """Load active SWIR Table 2 picks from the pinned Cande & Patriat (2015) archive.

    Returns a dict keyed by archive chron name ('C34y', 'C33o', ..., 'C20o'), where each
    value is an (n, 5) float64 array with columns `[flank, segment, lat, lon, sigma]`:
        - flank: 1 (Antarctica) or 2 (Africa)
        - segment: active great-circle segment ID in 1..N (N from pick file header)
        - lat, lon: geographic coordinates in degrees
        - sigma: nominal pick position uncertainty in km

    Inactive rows (`segment == 99` across chrons and the 3 one-sided `segment == 10`
    flank-2 rows in `C23o` where header `N = 9`) are excluded.
    """
    archive_path = Path(path)
    if expected_sha256 is not None:
        verify_archive(archive_path, expected_sha256)

    result: dict[str, np.ndarray] = {}
    with zipfile.ZipFile(archive_path, "r") as zf:
        for chron in CHRONS:
            member = f"{SWIR_PREFIX}ANT-AFR.{chron}.SWIR_Tbl2.data.Cande+Patriat_2015_GJI.pick"
            text = zf.read(member).decode("utf-8")
            result[chron] = _parse_pick_text(text, source=member)
    return result


def _parse_model_text(chron: str, text: str) -> ArchivedModel:
    norm = text.replace("D-", "E-").replace("D+", "E+").replace("d-", "e-").replace("d+", "e+")
    lines = [line.strip() for line in norm.splitlines() if line.strip()]
    rot: list[float] | None = None
    kappahat = df_val = xchi = None
    n_pts = n_sec = None
    ahat = cov = h112 = None
    for i, line in enumerate(lines):
        if line.startswith("Fitted rotation"):
            rot = [float(x) for x in lines[i + 1].split()]
        elif line.startswith("kappahat"):
            vals = [float(x) for x in lines[i + 1].split()]
            kappahat, df_val, xchi = vals[0], vals[1], vals[2]
        elif line.startswith("Number of points"):
            vals = [int(x) for x in lines[i + 1].split()]
            n_pts, n_sec = vals[0], vals[1]
        elif line.startswith("ahat:"):
            ahat = np.array([[float(x) for x in lines[i + k].split()] for k in (1, 2, 3)], dtype=float)
        elif line.startswith("covariance matrix"):
            cov = np.array([[float(x) for x in lines[i + k].split()] for k in (1, 2, 3)], dtype=float)
        elif line.startswith("H11.2 matrix"):
            h112 = np.array([[float(x) for x in lines[i + k].split()] for k in (1, 2, 3)], dtype=float)
    if any(v is None for v in (rot, kappahat, df_val, xchi, n_pts, n_sec, ahat, cov, h112)):
        raise ValueError(f"{chron}: incomplete archived Hellinger1 model file")
    assert rot is not None and df_val is not None and kappahat is not None and xchi is not None
    assert n_pts is not None and n_sec is not None and ahat is not None and cov is not None and h112 is not None
    return ArchivedModel(
        chron=chron,
        lat_deg=rot[0],
        lon_deg=rot[1],
        angle_deg=rot[2],
        kappahat=kappahat,
        df=int(round(df_val)),
        xchi=xchi,
        n_points=n_pts,
        n_segments=n_sec,
        ahat=ahat,
        cov_unscaled=cov,
        h112=h112,
    )


def load_archived_models(
    path: Path | str = ARCHIVE_PATH,
    *,
    expected_sha256: str | None = ARCHIVE_SHA256,
) -> dict[str, ArchivedModel]:
    """Load the archived Hellinger1 model outputs for verification only (never used by `fit`)."""
    archive_path = Path(path)
    if expected_sha256 is not None:
        verify_archive(archive_path, expected_sha256)

    models: dict[str, ArchivedModel] = {}
    with zipfile.ZipFile(archive_path, "r") as zf:
        for chron in CHRONS:
            member = f"{SWIR_PREFIX}ANT-AFR.{chron}.SWIR_Tbl2.model.Cande+Patriat_2015_GJI.txt"
            models[chron] = _parse_model_text(chron, zf.read(member).decode("utf-8"))
    return models


def _prepare_rows(rows: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[np.ndarray]]:
    arr = np.asarray(rows, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != 5:
        raise ValueError(f"rows must have shape (n, 5), got {arr.shape}")
    if arr.shape[0] == 0:
        raise ValueError("rows must be non-empty")
    if not np.all(np.isfinite(arr)):
        raise ValueError("rows must contain only finite numbers")

    flanks = arr[:, 0]
    if not np.all((flanks == 1.0) | (flanks == 2.0)):
        raise ValueError("flank column (col 0) must contain only 1 or 2")

    segments = arr[:, 1]
    if not np.all((segments >= 1.0) & (segments == np.floor(segments))):
        raise ValueError("segment column (col 1) must contain positive integers")

    lats = arr[:, 2]
    if np.any((lats < -90.0) | (lats > 90.0)):
        raise ValueError("latitude column (col 2) must be within [-90, 90]")

    sigmas = arr[:, 4]
    if np.any(sigmas <= 0.0):
        raise ValueError("sigma column (col 4) must be strictly positive")

    xyz = _latlon_to_xyz(lats, arr[:, 3])
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        w2 = EARTH_RADIUS_KM_SQ / (sigmas * sigmas)
    if not np.all(np.isfinite(w2)) or np.any(w2 <= 0.0):
        raise ValueError("sigma column (col 4) produces non-finite or underflowed weights")
    w2_sum = float(np.sum(w2))
    if not (math.isfinite(w2_sum) and w2_sum > 0.0):
        raise ValueError("sigma column (col 4) produces non-finite weight sum")
    is_f1 = flanks == 1.0
    seg_indices = [np.flatnonzero(segments == s) for s in np.unique(segments)]
    return xyz, w2, is_f1, seg_indices


def _loss_grad_h_left(
    xyz: np.ndarray,
    w2: np.ndarray,
    is_f1: np.ndarray,
    seg_indices: list[np.ndarray],
    matrix: np.ndarray,
    *,
    need_grad: bool = False,
    need_h: bool = False,
) -> tuple[float, np.ndarray | None, np.ndarray | None]:
    if not np.all(np.isfinite(matrix)):
        nan_vec = np.full(3, math.nan, dtype=np.float64) if need_grad else None
        nan_mat = np.full((3, 3), math.nan, dtype=np.float64) if need_h else None
        return math.nan, nan_vec, nan_mat

    x = xyz.copy()
    x[is_f1] = xyz[is_f1] @ matrix.T

    total = 0.0
    g_left = np.zeros(3, dtype=np.float64) if need_grad else None
    h_left = np.zeros((3, 3), dtype=np.float64) if need_h else None

    for idx in seg_indices:
        xs = x[idx]
        ws = w2[idx]
        m = (xs.T * ws) @ xs
        if not np.all(np.isfinite(m)):
            nan_vec = np.full(3, math.nan, dtype=np.float64) if need_grad else None
            nan_mat = np.full((3, 3), math.nan, dtype=np.float64) if need_h else None
            return math.nan, nan_vec, nan_mat
        eigvals, eigvecs = np.linalg.eigh(m)
        eta = eigvecs[:, 0]
        # Direct weighted sum avoids catastrophic cancellation in eigvalsh(m)[0]
        # when lambda_max (~1e7) >> lambda_min (~1), achieving full float64 precision.
        residuals = xs @ eta
        total += float(np.dot(ws, residuals * residuals))

        if not (need_grad or need_h):
            continue

        f1 = is_f1[idx]
        if not np.any(f1):
            continue
        xm = xs[f1]
        wm = ws[f1]
        j1 = np.cross(xm, eta)  # d(eta^T exp([v]_x) x_m) / dv at v=0

        if g_left is not None:
            g_left += 2.0 * (wm * residuals[f1]) @ j1

        if h_left is not None:
            lam12 = eigvals[1:3]
            if not (np.all(np.isfinite(lam12)) and lam12[1] > 0.0 and lam12[0] > 1e-14 * lam12[1]):
                raise ValueError("degenerate segment: points do not span a unique great circle")
            xi = eigvecs[:, 1:3]
            j2m = xm @ xi
            h12 = (j1.T * wm) @ j2m
            h_left += (j1.T * wm) @ j1 - (h12 / lam12) @ h12.T

    if h_left is not None:
        h_left = 0.5 * (h_left + h_left.T)
    return total, g_left, h_left


def loss(rows: np.ndarray, rotation: Rotation) -> float:
    """Compute the unscaled Hellinger summed weighted squared residual for `rotation`.

    `rotation` is an active scipy Rotation mapping flank 1 (ANT) onto flank 2 (AFR).
    """
    if not isinstance(rotation, Rotation):
        raise TypeError(f"rotation must be a scipy Rotation, got {type(rotation).__name__}")
    xyz, w2, is_f1, seg_indices = _prepare_rows(rows)
    total, _, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, rotation.as_matrix())
    return float(total)


def _skew(v: np.ndarray) -> np.ndarray:
    return np.array(
        [
            [0.0, -v[2], v[1]],
            [v[2], 0.0, -v[0]],
            [-v[1], v[0], 0.0],
        ],
        dtype=np.float64,
    )


def _left_jacobian_transpose(v: np.ndarray) -> np.ndarray:
    """Transpose of the SO(3) left Jacobian J_l(v), mapping left-tangent gradient to d/dv."""
    theta = float(np.linalg.norm(v))
    if theta < 1e-8:
        k = _skew(v)
        return np.eye(3) - (0.5 - theta * theta / 24.0) * k + (1.0 / 6.0 - theta * theta / 120.0) * (k @ k)
    k = _skew(v)
    return (
        np.eye(3)
        - ((1.0 - math.cos(theta)) / (theta * theta)) * k
        + ((theta - math.sin(theta)) / (theta**3)) * (k @ k)
    )


def _initial_candidates(
    xyz: np.ndarray,
    is_f1: np.ndarray,
    seg_indices: list[np.ndarray],
) -> list[np.ndarray]:
    """Build pick-only starting rotation(s) mapping flank 1 -> flank 2 without external references."""
    c1_list: list[np.ndarray] = []
    c2_list: list[np.ndarray] = []
    for idx in seg_indices:
        idx1 = idx[is_f1[idx]]
        idx2 = idx[~is_f1[idx]]
        if len(idx1) > 0 and len(idx2) > 0:
            v1 = xyz[idx1].mean(axis=0)
            v2 = xyz[idx2].mean(axis=0)
            n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
            if n1 > 1e-12 and n2 > 1e-12:
                c1_list.append(v1 / n1)
                c2_list.append(v2 / n2)

    if not c1_list:
        raise ValueError("picks must contain at least one segment with observations on both flanks")

    p1 = np.asarray(c1_list, dtype=np.float64)
    p2 = np.asarray(c2_list, dtype=np.float64)
    u, svals, vt = np.linalg.svd(p2.T @ p1)
    det = 1.0 if np.linalg.det(u @ vt) >= 0.0 else -1.0
    a0 = u @ np.diag([1.0, 1.0, det]) @ vt
    candidates = [a0]

    # When conjugate segment centroids are collinear or nearly collinear, the twist about
    # the centroid axis is weakly determined by centroids alone; add deterministic twists.
    if len(c1_list) < 2 or svals[1] < 0.05 * svals[0]:
        axis = p2.mean(axis=0)
        norm = float(np.linalg.norm(axis))
        if norm > 1e-12:
            axis = axis / norm
            for deg in (90.0, 180.0, 270.0):
                candidates.append(Rotation.from_rotvec(math.radians(deg) * axis).as_matrix() @ a0)
        candidates.append(np.eye(3, dtype=np.float64))
    return candidates


@dataclass(frozen=True)
class _TrialResult:
    rotation: Rotation | None
    matrix: np.ndarray | None
    loss_norm: float
    grad_norm_normalized: float
    status: int
    message: str
    nit: int
    converged: bool
    failure_reason: str | None


def _optimize_from(
    xyz: np.ndarray,
    w2: np.ndarray,
    is_f1: np.ndarray,
    seg_indices: list[np.ndarray],
    a_start: np.ndarray,
    *,
    grad_tol: float = DEFAULT_GRAD_TOL,
    stage1_maxiter: int | None = None,
    stage2_maxiter: int | None = None,
) -> _TrialResult:
    if stage1_maxiter is None:
        stage1_maxiter = _STAGE1_MAXITER
    if stage2_maxiter is None:
        stage2_maxiter = _STAGE2_MAXITER
    w2_sum = float(np.sum(w2))
    a = a_start.copy()
    val, g_init, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a, need_grad=True)
    if not (math.isfinite(val) and g_init is not None and np.all(np.isfinite(g_init))):
        return _TrialResult(
            rotation=None,
            matrix=None,
            loss_norm=math.nan,
            grad_norm_normalized=math.nan,
            status=3,
            message="non-finite objective or gradient at starting rotation",
            nit=0,
            converged=False,
            failure_reason="non-finite objective or gradient at starting rotation",
        )

    best_status: int | None = None
    best_message = ""
    total_nit = 0

    # Stage 1: unpreconditioned BFGS on tangent chart exp([v]_x) @ A
    for _ in range(3):
        def fun(v: np.ndarray) -> tuple[float, np.ndarray]:
            if not np.all(np.isfinite(v)):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            theta = float(np.linalg.norm(v))
            if not math.isfinite(theta) or theta > 1e8:
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            r_mat = Rotation.from_rotvec(v).as_matrix() @ a
            val_v, g_left_v, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, r_mat, need_grad=True)
            assert g_left_v is not None
            if not (math.isfinite(val_v) and np.all(np.isfinite(g_left_v))):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            jac = _left_jacobian_transpose(v) @ g_left_v
            if not np.all(np.isfinite(jac)):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            return val_v, jac

        res = minimize(
            fun,
            np.zeros(3),
            method="BFGS",
            jac=True,
            options={"gtol": 1e-11, "maxiter": stage1_maxiter},
        )
        total_nit += int(res.nit)
        status_s1 = int(res.status)
        msg_s1 = str(res.message)
        if not (np.all(np.isfinite(res.x)) and math.isfinite(float(res.fun)) and np.all(np.isfinite(res.jac))):
            return _TrialResult(
                rotation=None,
                matrix=None,
                loss_norm=math.nan,
                grad_norm_normalized=math.nan,
                status=status_s1,
                message=msg_s1,
                nit=total_nit,
                converged=False,
                failure_reason=f"non-finite Stage 1 BFGS result (status={status_s1}: {msg_s1})",
            )

        step_norm = float(np.linalg.norm(res.x))
        a_next = Rotation.from_rotvec(res.x).as_matrix() @ a
        val_next, g_next, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a_next, need_grad=True)
        if not (math.isfinite(val_next) and g_next is not None and np.all(np.isfinite(g_next))):
            return _TrialResult(
                rotation=None,
                matrix=None,
                loss_norm=math.nan,
                grad_norm_normalized=math.nan,
                status=status_s1,
                message=msg_s1,
                nit=total_nit,
                converged=False,
                failure_reason=f"non-finite objective or gradient after Stage 1 step (status={status_s1}: {msg_s1})",
            )

        if val_next <= val:
            improved = val_next < val
            a = a_next
            val = val_next
            if best_status is None or status_s1 == 0 or improved:
                best_status = status_s1
                best_message = msg_s1
        else:
            if best_status is None:
                best_status = status_s1 if status_s1 != 0 else 2
                best_message = f"{msg_s1} (step rejected: objective increased)"
            break

        if step_norm < 1e-10:
            break

    # Stage 2: whitened BFGS using 2 * H11.2 to overcome extreme curvature anisotropy
    for _ in range(2):
        try:
            val, g_left, h_left = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a, need_grad=True, need_h=True)
        except ValueError:
            # Degenerate segment at this iterate: skip whitening polish; final evaluation handles it.
            break
        assert g_left is not None and h_left is not None
        if not (math.isfinite(val) and np.all(np.isfinite(g_left)) and np.all(np.isfinite(h_left))):
            break
        if float(np.linalg.norm(g_left)) < 1e-13:
            break
        ev, vec = np.linalg.eigh(2.0 * h_left)
        if not (np.all(np.isfinite(ev)) and np.all(np.isfinite(vec))) or ev[-1] <= 0.0:
            break
        ev_floor = max(1e-12, 1e-10 * float(ev[-1]))
        ev_pos = np.maximum(ev, ev_floor)
        scale = vec / np.sqrt(ev_pos)

        def fun_whitened(z: np.ndarray) -> tuple[float, np.ndarray]:
            if not np.all(np.isfinite(z)):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            v = scale @ z
            if not np.all(np.isfinite(v)):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            theta = float(np.linalg.norm(v))
            if not math.isfinite(theta) or theta > 1e8:
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            r_mat = Rotation.from_rotvec(v).as_matrix() @ a
            val_w, g_w, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, r_mat, need_grad=True)
            assert g_w is not None
            if not (math.isfinite(val_w) and np.all(np.isfinite(g_w))):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            jac_w = scale.T @ (_left_jacobian_transpose(v) @ g_w)
            if not np.all(np.isfinite(jac_w)):
                return math.inf, np.full(3, math.nan, dtype=np.float64)
            return val_w, jac_w

        res = minimize(
            fun_whitened,
            np.zeros(3),
            method="BFGS",
            jac=True,
            options={"gtol": 1e-12, "maxiter": stage2_maxiter},
        )
        total_nit += int(res.nit)
        status_s2 = int(res.status)
        msg_s2 = str(res.message)
        if not (np.all(np.isfinite(res.x)) and math.isfinite(float(res.fun)) and np.all(np.isfinite(res.jac))):
            return _TrialResult(None, None, math.nan, math.nan, status_s2, msg_s2, total_nit,
                                False, 'non-finite Stage 2 BFGS result')
        step = scale @ res.x
        if not np.all(np.isfinite(step)):
            break
        step_norm = float(np.linalg.norm(step))
        a_next = Rotation.from_rotvec(step).as_matrix() @ a
        val_next, g_next, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a_next, need_grad=True)
        if not (math.isfinite(val_next) and g_next is not None and np.all(np.isfinite(g_next))):
            break
        if val_next <= val:
            improved = val_next < val
            a = a_next
            val = val_next
            if status_s2 == 0 or improved or best_status is None:
                best_status = status_s2
                best_message = msg_s2
        else:
            break
        if step_norm < 1e-13 or (status_s2 == 2 and not improved):
            break

    # Re-orthogonalize via a single Rotation round-trip so loss(rows, rotation) matches bit-for-bit
    if not np.all(np.isfinite(a)):
        status_final = 3 if best_status is None else best_status
        return _TrialResult(
            rotation=None,
            matrix=None,
            loss_norm=math.nan,
            grad_norm_normalized=math.nan,
            status=status_final,
            message=best_message,
            nit=total_nit,
            converged=False,
            failure_reason="non-finite rotation matrix after optimization",
        )
    rot = Rotation.from_matrix(a)
    a = rot.as_matrix()
    val, g_left, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a, need_grad=True)
    status_final = 0 if best_status is None else best_status
    if not (
        np.all(np.isfinite(a))
        and math.isfinite(val)
        and val >= 0.0
        and g_left is not None
        and np.all(np.isfinite(g_left))
    ):
        return _TrialResult(
            rotation=None,
            matrix=None,
            loss_norm=math.nan,
            grad_norm_normalized=math.nan,
            status=status_final,
            message=best_message,
            nit=total_nit,
            converged=False,
            failure_reason="non-finite final objective or gradient",
        )

    g_norm_normalized = float(np.linalg.norm(g_left)) / w2_sum
    if not math.isfinite(g_norm_normalized):
        return _TrialResult(
            rotation=None,
            matrix=None,
            loss_norm=math.nan,
            grad_norm_normalized=math.nan,
            status=status_final,
            message=best_message,
            nit=total_nit,
            converged=False,
            failure_reason="non-finite final gradient norm",
        )

    if status_final not in (0, 2):
        return _TrialResult(
            rotation=rot,
            matrix=a,
            loss_norm=float(val),
            grad_norm_normalized=g_norm_normalized,
            status=status_final,
            message=best_message,
            nit=total_nit,
            converged=False,
            failure_reason=f"optimizer did not terminate cleanly (status={status_final}: {best_message})",
        )

    if g_norm_normalized > grad_tol:
        return _TrialResult(
            rotation=rot,
            matrix=a,
            loss_norm=float(val),
            grad_norm_normalized=g_norm_normalized,
            status=status_final,
            message=best_message,
            nit=total_nit,
            converged=False,
            failure_reason=(
                f"final normalized gradient {g_norm_normalized:.3e} exceeds grad_tol {grad_tol:.3e} "
                f"(status={status_final}: {best_message})"
            ),
        )

    return _TrialResult(
        rotation=rot,
        matrix=a,
        loss_norm=float(val),
        grad_norm_normalized=g_norm_normalized,
        status=status_final,
        message=best_message,
        nit=total_nit,
        converged=True,
        failure_reason=None,
    )


def fit_details(
    rows: np.ndarray, *, grad_tol: float = DEFAULT_GRAD_TOL, local_limit_deg: float | None = None
) -> FitResult:
    """Fit a two-plate Hellinger rotation from picks and return full diagnostics.

    Fits directly from `rows` using a pick-derived Kabsch initialization without
    importing any reference rotation. Returned `rotation` maps flank 1 -> flank 2.

    With local_limit_deg, try only the centroid and identity starts and retain
    stationary solutions within that angle of identity (no boundary fitting).

    Checks optimizer numerical validity (termination status, finite outputs, and
    scale-invariant final gradient `||g_left||_2 / sum(w_i) <= grad_tol`) before
    and separately from identifiability/covariance invertibility (`H11.2`) and
    multi-start local-minima diagnostics:
        - Raises `OptimizationError` (subclass of `RuntimeError`) if optimizer
          termination, finiteness, or final gradient checks fail.
        - Raises `SingularInformationError` (subclass of `ValueError`) if `H11.2`
          is non-finite, non-positive-definite, or produces an invalid inverse.
        - Raises `ValueError` for invalid inputs, insufficient degrees of freedom,
          or degenerate segments.
    """
    if not (math.isfinite(grad_tol) and grad_tol > 0.0):
        raise ValueError(f"grad_tol must be finite and positive, got {grad_tol}")

    xyz, w2, is_f1, seg_indices = _prepare_rows(rows)
    n_points = int(xyz.shape[0])
    n_segments = len(seg_indices)
    df = n_points - 2 * n_segments - 3
    if df <= 0:
        raise ValueError(
            f"insufficient degrees of freedom: n={n_points}, s={n_segments}, df=n-2s-3={df} <= 0"
        )
    for idx in seg_indices:
        if len(idx) < 2:
            raise ValueError("each segment must contain at least 2 picks")

    # Normalize weights during optimization so stopping criteria are invariant to overall sigma scale.
    w2_mean = float(np.mean(w2))
    w2_sum = float(np.sum(w2))
    w2_norm = w2 / w2_mean
    candidates = _initial_candidates(xyz, is_f1, seg_indices)
    if local_limit_deg is not None:
        if not 0 < local_limit_deg <= 180:
            raise ValueError('local_limit_deg must be in (0, 180]')
        candidates = [candidates[0], np.eye(3)]
    trials: list[_TrialResult] = [
        _optimize_from(xyz, w2_norm, is_f1, seg_indices, a0, grad_tol=grad_tol) for a0 in candidates
    ]

    converged = [t for t in trials if t.converged]
    best_initial = min(converged, key=lambda t: t.loss_norm) if converged else None

    # A short section can rotate its normal to absorb a large translation.
    # A solution far from the centroid fit (or failed initial starts) warrants
    # alternative starting points: drop each segment for initialization only;
    # every loss uses all the data.
    need_loo = best_initial is None
    if best_initial is not None and best_initial.matrix is not None:
        gap = Rotation.from_matrix(best_initial.matrix @ candidates[0].T).magnitude()
        need_loo = gap > math.radians(1.0)
    if local_limit_deg is None and need_loo and n_segments >= 3:
        for j in range(n_segments):
            subset = seg_indices[:j] + seg_indices[j + 1 :]
            if not any(is_f1[idx].any() and (~is_f1[idx]).any() for idx in subset):
                continue
            try:
                start = _initial_candidates(xyz, is_f1, subset)[0]
            except ValueError:
                continue
            trials.append(_optimize_from(xyz, w2_norm, is_f1, seg_indices, start, grad_tol=grad_tol))

    converged = [t for t in trials if t.converged]
    if local_limit_deg is not None:
        converged = [t for t in converged if t.rotation.magnitude() <= math.radians(local_limit_deg)]
        if not converged:
            raise OptimizationError('no converged rotation within local limit')
    failed = [t for t in trials if not t.converged]
    if not converged:
        finite_failed = [t for t in failed if math.isfinite(t.loss_norm)]
        rep = min(finite_failed, key=lambda t: t.loss_norm) if finite_failed else failed[0]
        raise OptimizationError(
            f"all {len(trials)} optimization start(s) failed: {rep.failure_reason}"
        )

    best = min(converged, key=lambda t: t.loss_norm)
    # Fail if an unconverged start reached a strictly deeper basin than the best converged start.
    deeper_failed = [
        t
        for t in failed
        if math.isfinite(t.loss_norm) and t.loss_norm < best.loss_norm - 1e-12 * best.loss_norm
    ]
    if deeper_failed:
        deepest = min(deeper_failed, key=lambda t: t.loss_norm)
        raise OptimizationError(
            f"an unconverged start achieved lower normalized loss ({deepest.loss_norm:.6e} < "
            f"{best.loss_norm:.6e}): {deepest.failure_reason}"
        )

    assert best.rotation is not None and best.matrix is not None
    rot_hat = best.rotation
    a_hat = best.matrix

    # Independent final evaluation on original weights: verify finiteness and stationarity
    # before computing identifiability/covariance diagnostics.
    loss_val, g_left, _ = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a_hat, need_grad=True, need_h=False)
    if not (
        np.all(np.isfinite(a_hat))
        and math.isfinite(loss_val)
        and loss_val >= 0.0
        and g_left is not None
        and np.all(np.isfinite(g_left))
    ):
        raise OptimizationError("non-finite final rotation, loss, or gradient")

    grad_norm = float(np.linalg.norm(g_left))
    grad_norm_normalized = grad_norm / w2_sum
    if not (math.isfinite(grad_norm) and math.isfinite(grad_norm_normalized)):
        raise OptimizationError("non-finite final gradient norm")
    if best.status not in (0, 2):
        raise OptimizationError(
            f"optimizer did not terminate cleanly (status={best.status}: {best.message})"
        )
    if grad_norm_normalized > grad_tol:
        raise OptimizationError(
            f"final normalized gradient {grad_norm_normalized:.3e} exceeds grad_tol {grad_tol:.3e} "
            f"(status={best.status}: {best.message})"
        )

    # Local-minima diagnostics across converged starts (separate from optimizer validity).
    clusters: list[_TrialResult] = []
    for t in sorted(converged, key=lambda item: item.loss_norm):
        assert t.matrix is not None
        if not any(
            Rotation.from_matrix(t.matrix @ c.matrix.T).magnitude() <= _MINIMA_CLUSTER_RAD
            for c in clusters
            if c.matrix is not None
        ):
            clusters.append(t)
    second_best_loss = float(clusters[1].loss_norm * w2_mean) if len(clusters) > 1 else None
    centroid_gap_deg = math.degrees(Rotation.from_matrix(a_hat @ candidates[0].T).magnitude())

    # Identifiability and covariance checks (separate from optimizer validity).
    _, _, h_left = _loss_grad_h_left(xyz, w2, is_f1, seg_indices, a_hat, need_grad=False, need_h=True)
    assert h_left is not None
    if not np.all(np.isfinite(h_left)):
        raise SingularInformationError("non-finite information matrix H11.2")

    eigs_h = np.linalg.eigvalsh(h_left)
    # A single conjugate great circle permits arbitrary along-strike motion.
    # Roundoff can give its null direction a small positive eigenvalue.
    # Several sections can share that same null direction. Use a relative
    # numerical rank cutoff with headroom for the Schur complement subtraction.
    if n_segments == 1 or not (np.all(np.isfinite(eigs_h)) and eigs_h[0] > 1e-12 * eigs_h[-1]):
        raise SingularInformationError(
            f"singular information matrix H11.2 (min eigenvalue {eigs_h[0]:.3e})"
        )
    h112_cond = float(eigs_h[-1] / eigs_h[0])
    if not math.isfinite(h112_cond):
        raise SingularInformationError(
            f"ill-conditioned information matrix H11.2 (min eigenvalue {eigs_h[0]:.3e}, max {eigs_h[-1]:.3e})"
        )

    try:
        cov_left_unscaled = np.linalg.inv(h_left)
    except np.linalg.LinAlgError as exc:
        raise SingularInformationError(f"failed to invert information matrix H11.2: {exc}") from exc
    cov_left_unscaled = 0.5 * (cov_left_unscaled + cov_left_unscaled.T)
    if not np.all(np.isfinite(cov_left_unscaled)):
        raise SingularInformationError("non-finite inverse of information matrix H11.2")
    eigs_cov_u = np.linalg.eigvalsh(cov_left_unscaled)
    if not (np.all(np.isfinite(eigs_cov_u)) and eigs_cov_u[0] > 0.0):
        raise SingularInformationError(
            f"numerically singular information matrix H11.2 (inverse min eigenvalue {eigs_cov_u[0]:.3e})"
        )

    h_right = a_hat.T @ h_left @ a_hat
    h_right = 0.5 * (h_right + h_right.T)
    cov_right_unscaled = a_hat.T @ cov_left_unscaled @ a_hat
    cov_right_unscaled = 0.5 * (cov_right_unscaled + cov_right_unscaled.T)

    if loss_val == 0.0:
        kappahat = math.inf
        scale = 0.0
    else:
        kappahat = df / loss_val
        scale = loss_val / df

    cov_left = scale * cov_left_unscaled
    cov_right = scale * cov_right_unscaled
    if not (
        math.isfinite(scale)
        and (math.isfinite(kappahat) or loss_val == 0.0)
        and np.all(np.isfinite(h_right))
        and np.all(np.isfinite(cov_right_unscaled))
        and np.all(np.isfinite(cov_left))
        and np.all(np.isfinite(cov_right))
    ):
        raise SingularInformationError("non-finite covariance matrix derived from H11.2")

    return FitResult(
        rotation=rot_hat,
        loss=float(loss_val),
        df=df,
        kappahat=float(kappahat),
        n_points=n_points,
        n_segments=n_segments,
        h112_left=h_left,
        h112_right=h_right,
        cov_left_unscaled=cov_left_unscaled,
        cov_right_unscaled=cov_right_unscaled,
        cov_left=cov_left,
        cov_right=cov_right,
        grad_norm=grad_norm,
        grad_norm_normalized=grad_norm_normalized,
        optimizer_status=best.status,
        optimizer_message=best.message,
        optimizer_nit=best.nit,
        optimizer_precision_limited=(best.status == 2),
        h112_cond=h112_cond,
        n_starts=len(trials),
        n_converged_starts=len(converged),
        n_distinct_minima=len(clusters),
        second_best_loss=second_best_loss,
        centroid_gap_deg=centroid_gap_deg,
    )


def fit(rows: np.ndarray) -> tuple[Rotation, np.ndarray]:
    """Fit a two-plate Hellinger rotation from picks.

    Returns `(rotation, cov_left)` where:
        - `rotation`: scipy Rotation mapping flank 1 (ANT) onto flank 2 (AFR).
        - `cov_left`: 3x3 kappa-hat-scaled covariance matrix in rad^2 for left
          perturbations `Rotation.from_rotvec(u) * rotation` (flank 2 frame).
    """
    result = fit_details(rows)
    return result.rotation, result.cov_left
