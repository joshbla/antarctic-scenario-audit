"""Latitude pilot: does an unconstrained longitude history change a latitude forecast contest?

Implements docs/models/latitude-pilot.md. Rotations are active, acting on column vectors.
"""

import hashlib
import math
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pygplates

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"

SOURCES = {
    "merdith": ("merdith.rot", "ffee2bcffb99b5fe8600a8b96635b01a8e8cf243e188b49a9f32cd42134e25da"),
    "matthews": ("matthews.rot", "fd28f7f413da390538cc3bb62770328af3ea929123670cac938c20122138f2ed"),
}

PLATE = 802
MARKER_LAT, MARKER_LON = -80.0, 90.0
WINDOW = 20.0
STEP = 20.0
HORIZONS = (20, 40, 80)
ORIGINS = tuple(range(300, 159, -20))
MIN_TARGET_AGE = 100.0
DRIFTS = (-0.25, -0.10, 0.0, 0.10, 0.25)
MODELS = ("persistence", "great_circle", "full_euler")
Z = np.array([0.0, 0.0, 1.0])
ANTIPODE_TOL = 1e-9
COINCIDENT_TOL = 1e-12


def unit_vector(lat_deg: float, lon_deg: float) -> np.ndarray:
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    return np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])


def latitude(v: np.ndarray) -> float:
    return math.degrees(math.asin(float(np.clip(v[2] / np.linalg.norm(v), -1.0, 1.0))))


def angle(u: np.ndarray, v: np.ndarray) -> float:
    """Angle in radians between unit vectors, stable at small and large angles."""
    return math.atan2(float(np.linalg.norm(np.cross(u, v))), float(np.dot(u, v)))


def axis_rotation(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    k = axis / np.linalg.norm(axis)
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(angle_rad) * K + (1.0 - math.cos(angle_rad)) * (K @ K)


def z_rotation(deg: float) -> np.ndarray:
    return axis_rotation(Z, math.radians(deg))


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs() -> dict[str, Path]:
    paths = {}
    for name, (filename, digest) in SOURCES.items():
        path = RAW / filename
        actual = file_sha256(path)
        if actual != digest:
            raise ValueError(f"{path} has SHA-256 {actual}, expected {digest}")
        paths[name] = path
    return paths


def rotation_matrix(rotation: pygplates.FiniteRotation) -> np.ndarray:
    """Images of the basis are columns; no quaternion accessor required in pyGPlates 1.1."""
    return np.array([(rotation * pygplates.PointOnSphere(tuple(e))).to_xyz() for e in np.eye(3)]).T


class Reconstruction:
    """Absolute orientations of one plate from a rotation file, refusing silent identity defaults."""

    def __init__(self, path: Path, plate: int = PLATE):
        self.model = pygplates.RotationModel(str(path))
        self.plate = plate
        self.cache: dict[float, np.ndarray] = {}

    def matrix(self, age: float) -> np.ndarray:
        if age not in self.cache:
            rotation = self.model.get_rotation(float(age), self.plate, anchor_plate_id=0, use_identity_for_missing_plate_ids=False)
            if rotation is None:
                raise ValueError(f"plate {self.plate} has no circuit to the anchor at {age} Ma")
            if age > 0 and rotation.represents_identity_rotation():
                raise ValueError(f"plate {self.plate} rotation is identity at {age} Ma")
            self.cache[age] = rotation_matrix(rotation)
        return self.cache[age]

    def circuit(self, age: float) -> list[int]:
        tree = self.model.get_reconstruction_tree(float(age))
        chain = [self.plate]
        edge = tree.get_edge(self.plate)
        while edge is not None:
            chain.append(edge.get_fixed_plate_id())
            edge = tree.get_edge(edge.get_fixed_plate_id())
        return chain


def drifted(R: np.ndarray, age: float, drift: float) -> np.ndarray:
    """Premultiply an orientation by a longitude correction of drift (deg/Myr) times age."""
    return z_rotation(drift * age) @ R


def minimum_rotation(q: np.ndarray, p: np.ndarray) -> np.ndarray:
    theta = angle(q, p)
    if theta < COINCIDENT_TOL:
        return np.eye(3)
    if math.pi - theta < ANTIPODE_TOL:
        raise ValueError("antipodal poles: great-circle direction is ambiguous")
    return axis_rotation(np.cross(q, p), theta)


def forecasts(A: np.ndarray, B: np.ndarray, x: np.ndarray, steps: int) -> dict[str, float]:
    """Forecast latitudes after `steps` window lengths from origin orientation A and older orientation B."""
    p = A.T @ Z
    q = B.T @ Z
    D = A.T @ B
    return {
        "persistence": latitude(A @ x),
        "great_circle": math.degrees(math.asin(float(np.clip(x @ (np.linalg.matrix_power(minimum_rotation(q, p), steps) @ p), -1, 1)))),
        "full_euler": math.degrees(math.asin(float(np.clip(x @ (np.linalg.matrix_power(D, steps) @ p), -1, 1)))),
    }


def one_step_bounds(A: np.ndarray, B: np.ndarray, x: np.ndarray) -> tuple[float, float]:
    """Latitude extrema (degrees) of the one-step full Euler forecast over all longitude twists."""
    p, q = A.T @ Z, B.T @ Z
    beta, theta = math.degrees(angle(x, p)), math.degrees(angle(q, p))
    return 90.0 - min(beta + theta, 360.0 - beta - theta), 90.0 - abs(beta - theta)


def twist_bound(A: np.ndarray, B: np.ndarray, steps: int, delta_rad: float) -> float:
    """Upper bound (degrees) on the latitude change of an n-step full Euler forecast for twist delta."""
    p = A.T @ Z
    D = A.T @ B
    s = 0.0
    w = p
    for _ in range(steps):
        w = D @ w
        s += 2.0 * math.asin(min(1.0, math.sin(angle(p, w)) * abs(math.sin(delta_rad / 2.0))))
    return math.degrees(min(s, math.pi))


@dataclass
class Row:
    reconstruction: str
    drift: float
    origin: int
    horizon: int
    target_age: int
    target_lat: float
    predictions: dict[str, float]
    bound: float

    def error(self, model: str) -> float:
        return abs(self.predictions[model] - self.target_lat)


def design() -> list[tuple[int, int, int]]:
    return [(o, h, o - h) for o in ORIGINS for h in HORIZONS if o - h >= MIN_TARGET_AGE]


def run(recon_name: str, recon: Reconstruction, x: np.ndarray) -> tuple[list[Row], list[str]]:
    rows, checks = [], []
    baseline: dict[tuple[int, int], Row] = {}
    for drift in sorted(DRIFTS, key=lambda d: d != 0.0):
        for origin, horizon, target_age in design():
            older = origin + WINDOW
            A = drifted(recon.matrix(origin), origin, drift)
            B = drifted(recon.matrix(older), older, drift)
            T = drifted(recon.matrix(target_age), target_age, drift)
            steps = int(horizon // STEP)
            pred = forecasts(A, B, x, steps)
            A0, B0 = recon.matrix(origin), recon.matrix(older)
            delta = math.radians(drift * WINDOW)
            row = Row(recon_name, drift, origin, horizon, target_age, latitude(T @ x), pred, twist_bound(A0, B0, steps, delta))
            rows.append(row)
            if drift == 0.0:
                baseline[(origin, horizon)] = row
                continue
            base = baseline[(origin, horizon)]
            tag = f"{recon_name} drift {drift:+.2f} origin {origin} horizon {horizon}"
            if abs(row.target_lat - base.target_lat) > 1e-9:
                checks.append(f"FAIL target not invariant: {tag}")
            for model in ("persistence", "great_circle"):
                if abs(pred[model] - base.predictions[model]) > 1e-9:
                    checks.append(f"FAIL {model} not invariant: {tag}")
            change = abs(pred["full_euler"] - base.predictions["full_euler"])
            if change > row.bound + 1e-9:
                checks.append(f"FAIL twist bound {change:.4f} > {row.bound:.4f}: {tag}")
            if steps == 1:
                lo, hi = one_step_bounds(A, B, x)
                if not lo - 1e-9 <= pred["full_euler"] <= hi + 1e-9:
                    checks.append(f"FAIL one-step extrema: {tag}")
    return rows, checks


def mae(rows: list[Row], model: str) -> float:
    return float(np.mean([r.error(model) for r in rows]))


def summarise(rows: list[Row]) -> tuple[list[str], list[str]]:
    lines = [
        "| Reconstruction | Horizon (Myr) | Drift (°/Myr) | n | MAE persistence | MAE great circle | MAE full Euler | Euler − persistence | Euler − great circle | Euler MAE change vs zero drift |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    flags = []
    for recon in sorted({r.reconstruction for r in rows}):
        for horizon in HORIZONS:
            zero = [r for r in rows if r.reconstruction == recon and r.horizon == horizon and r.drift == 0.0]
            z_e = mae(zero, "full_euler")
            z_diff = {m: z_e - mae(zero, m) for m in ("persistence", "great_circle")}
            for drift in DRIFTS:
                sel = [r for r in rows if r.reconstruction == recon and r.horizon == horizon and r.drift == drift]
                e = mae(sel, "full_euler")
                diffs = {m: e - mae(sel, m) for m in ("persistence", "great_circle")}
                lines.append(
                    f"| {recon} | {horizon} | {drift:+.2f} | {len(sel)} | {mae(sel, 'persistence'):.2f} | {mae(sel, 'great_circle'):.2f} "
                    f"| {e:.2f} | {diffs['persistence']:+.2f} | {diffs['great_circle']:+.2f} | {e - z_e:+.2f} |"
                )
                if abs(e - z_e) >= 1.0:
                    flags.append(f"{recon} h{horizon} drift {drift:+.2f}: full Euler MAE moves {e - z_e:+.2f}°")
                for m in diffs:
                    if (z_diff[m] <= -0.5 and diffs[m] >= 0.5) or (z_diff[m] >= 0.5 and diffs[m] <= -0.5):
                        flags.append(f"{recon} h{horizon} drift {drift:+.2f}: ranking vs {m} reverses ({z_diff[m]:+.2f} -> {diffs[m]:+.2f})")
    return lines, flags


def per_origin_table(rows: list[Row]) -> list[str]:
    head = "| Reconstruction | Origin | Horizon | Target (Ma) | Target lat | Err persistence | Err great circle | " + " | ".join(
        f"Err Euler {d:+.2f}" for d in DRIFTS
    ) + " | Twist bound at ±0.25 |"
    lines = [head, "|" + " --- |" * (8 + len(DRIFTS))]
    keyed = {(r.reconstruction, r.drift, r.origin, r.horizon): r for r in rows}
    for recon in sorted({r.reconstruction for r in rows}):
        for origin, horizon, target_age in design():
            base = keyed[(recon, 0.0, origin, horizon)]
            euler = " | ".join(f"{keyed[(recon, d, origin, horizon)].error('full_euler'):.2f}" for d in DRIFTS)
            lines.append(
                f"| {recon} | {origin} | {horizon} | {target_age} | {base.target_lat:.2f} | {base.error('persistence'):.2f} "
                f"| {base.error('great_circle'):.2f} | {euler} | {keyed[(recon, 0.25, origin, horizon)].bound:.2f} |"
            )
    return lines


def diagnostics(name: str, recon: Reconstruction, x: np.ndarray) -> list[str]:
    ages = sorted({a for o, h, t in design() for a in (o, o + WINDOW, t)})
    out = []
    for age in ages:
        A = recon.matrix(age)
        rot_deg = math.degrees(math.acos(float(np.clip((np.trace(A) - 1) / 2, -1, 1))))
        out.append(f"{name} {age:>5.0f} Ma: rotation {rot_deg:7.2f}°, marker lat {latitude(A @ x):7.2f}, circuit {'->'.join(map(str, recon.circuit(age)))}")
    for origin in ORIGINS:
        A, B = recon.matrix(origin), recon.matrix(origin + WINDOW)
        p, q = A.T @ Z, B.T @ Z
        stage = math.degrees(math.acos(float(np.clip((np.trace(A @ B.T) - 1) / 2, -1, 1))))
        out.append(f"{name} origin {origin}: pole step theta {math.degrees(angle(q, p)):.2f}°, full stage angle {stage:.2f}°, beta {math.degrees(angle(x, p)):.2f}°")
    return out


def main() -> int:
    paths = verify_inputs()
    x = unit_vector(MARKER_LAT, MARKER_LON)
    all_rows, all_checks, diag = [], [], []
    recons = {name: Reconstruction(path) for name, path in paths.items()}
    for name, recon in recons.items():
        rows, checks = run(name, recon, x)
        all_rows += rows
        all_checks += checks
        diag += diagnostics(name, recon, x)
    for age in (200.0, 300.0):
        if np.allclose(recons["merdith"].matrix(age), recons["matthews"].matrix(age), atol=1e-9):
            all_checks.append(f"FAIL reconstructions identical at {age} Ma")
    summary, flags = summarise(all_rows)
    print("## Checks")
    print("\n".join(all_checks) if all_checks else "all invariance, bound and identity checks passed")
    print("\n## Diagnostics\n```")
    print("\n".join(diag))
    print("```\n\n## Summary grid\n")
    print("\n".join(summary))
    print("\n## Flags\n")
    print("\n".join(f"- {f}" for f in flags) if flags else "none")
    print("\n## Per-origin absolute errors (degrees)\n")
    print("\n".join(per_origin_table(all_rows)))
    return 1 if all_checks else 0


if __name__ == "__main__":
    sys.exit(main())
