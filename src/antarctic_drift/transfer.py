"""Transfer paleomagnetic poles into East Antarctica (plate 802) via the Vaes plate circuit.

Implements docs/models/transfer.md. All rotations are active right-handed (counterclockwise
looking down the Euler pole) 3x3 matrices acting on Cartesian column vectors, matching
Cox & Hart (1986, Box 7-3) and APWP_functions.py (pt_rot).

Each row of Euler_poles_plate_circuit.csv gives R_{plate -> 701}(age), the total
reconstruction rotation taking a pole from `plate` into South Africa (plate 701)
coordinates at exact integer Ma. Transferring a pole from `plate` into East Antarctica
(plate 802) composes:

    R_{plate -> 802}(age) = R_{802 -> 701}(age).T @ R_{plate -> 701}(age).

Because R is linear (R(-v) = -R v), polarity is preserved: Vaes Table S2 south poles
map to south poles in plate 802 coordinates (negate before computing paleolatitude with
north-pole formulas such as arcsin(x . p_N)).
"""

from __future__ import annotations

import csv
import hashlib
import math
from numbers import Integral
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"

CIRCUIT_FILENAME = "Euler_poles_plate_circuit.csv"
CIRCUIT_PATH = RAW / CIRCUIT_FILENAME
CIRCUIT_SHA256 = "3e5f9687c6c8e55fb05d69e62d7609f5633cc8ffe5966be3651029a8e135ff90"

REFERENCE_PLATE = 701
TARGET_PLATE = 802
EXPECTED_COLUMNS = ("plate_ID", "age", "EP_lat", "EP_lon", "EP_ang")


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_circuit_file(
    path: Path = CIRCUIT_PATH,
    expected_sha256: str = CIRCUIT_SHA256,
) -> Path:
    actual = file_sha256(path)
    if actual != expected_sha256:
        raise ValueError(f"{path} has SHA-256 {actual}, expected {expected_sha256}")
    return path


def _require_int(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise TypeError(f"{name} must be an exact integer, got {type(value).__name__}: {value!r}")
    return int(value)


def _require_finite_float(value: float, name: str) -> float:
    val = float(value)
    if not math.isfinite(val):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return val


def unit_vector(lat_deg: float, lon_deg: float) -> np.ndarray:
    """Convert geographic (latitude, longitude) in degrees to a unit Cartesian 3-vector."""
    lat = _require_finite_float(lat_deg, "lat_deg")
    lon = _require_finite_float(lon_deg, "lon_deg")
    if not -90.0 <= lat <= 90.0:
        raise ValueError(f"lat_deg must be in [-90, 90], got {lat_deg!r}")
    lat_r = math.radians(lat)
    lon_r = math.radians(lon)
    return np.array(
        [
            math.cos(lat_r) * math.cos(lon_r),
            math.cos(lat_r) * math.sin(lon_r),
            math.sin(lat_r),
        ],
        dtype=float,
    )


def vector_to_latlon(vec: np.ndarray) -> tuple[float, float]:
    """Convert a non-zero Cartesian 3-vector to (lat_deg, lon_deg) with lon in [0, 360)."""
    arr = np.asarray(vec, dtype=float)
    if arr.shape != (3,):
        raise ValueError(f"vec must have shape (3,), got {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"vec must contain only finite entries, got {vec!r}")
    norm = float(np.linalg.norm(arr))
    if norm == 0.0:
        raise ValueError("vec must be non-zero")
    lat = math.degrees(math.asin(float(np.clip(arr[2] / norm, -1.0, 1.0))))
    lon = math.degrees(math.atan2(float(arr[1]), float(arr[0]))) % 360.0
    return lat, lon


def euler_matrix(lat_deg: float, lon_deg: float, angle_deg: float) -> np.ndarray:
    """Active right-handed 3x3 rotation matrix for an Euler pole (lat, lon, angle) in degrees."""
    e = unit_vector(lat_deg, lon_deg)
    ang = _require_finite_float(angle_deg, "angle_deg")
    if ang == 0.0:
        return np.eye(3, dtype=float)
    w = math.radians(ang)
    k = np.array(
        [
            [0.0, -e[2], e[1]],
            [e[2], 0.0, -e[0]],
            [-e[1], e[0], 0.0],
        ],
        dtype=float,
    )
    return np.eye(3, dtype=float) + math.sin(w) * k + (1.0 - math.cos(w)) * (k @ k)


def _parse_csv_int(raw: str, field: str, line_no: int) -> int:
    text = raw.strip()
    if not text:
        raise ValueError(f"line {line_no}: missing value for {field}")
    try:
        return int(text)
    except ValueError as exc:
        raise ValueError(f"line {line_no}: {field} must be an integer, got {raw!r}") from exc


def _parse_csv_float(raw: str, field: str, line_no: int) -> float:
    text = raw.strip()
    if not text:
        raise ValueError(f"line {line_no}: missing value for {field}")
    try:
        val = float(text)
    except ValueError as exc:
        raise ValueError(f"line {line_no}: {field} must be a finite float, got {raw!r}") from exc
    if not math.isfinite(val):
        raise ValueError(f"line {line_no}: {field} must be finite, got {raw!r}")
    return val


def _load_circuit_csv(path: Path) -> dict[tuple[int, int], tuple[float, float, float]]:
    poles: dict[tuple[int, int], tuple[float, float, float]] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        try:
            header = tuple(col.strip() for col in next(reader))
        except StopIteration as exc:
            raise ValueError(f"{path} is empty") from exc
        if header != EXPECTED_COLUMNS:
            raise ValueError(f"{path} header {header!r} does not match expected {EXPECTED_COLUMNS!r}")

        for line_no, row in enumerate(reader, start=2):
            if len(row) != 5:
                raise ValueError(f"line {line_no}: expected 5 fields, got {len(row)}: {row!r}")
            plate = _parse_csv_int(row[0], "plate_ID", line_no)
            age = _parse_csv_int(row[1], "age", line_no)
            if age < 0:
                raise ValueError(f"line {line_no}: age must be non-negative, got {age}")
            lat = _parse_csv_float(row[2], "EP_lat", line_no)
            if not -90.0 <= lat <= 90.0:
                raise ValueError(f"line {line_no}: EP_lat must be in [-90, 90], got {lat}")
            lon = _parse_csv_float(row[3], "EP_lon", line_no)
            ang = _parse_csv_float(row[4], "EP_ang", line_no)

            key = (plate, age)
            if key in poles:
                raise ValueError(f"line {line_no}: duplicate entry for plate {plate} at {age} Ma")
            poles[key] = (lat, lon, ang)

    if not poles:
        raise ValueError(f"{path} contains no rotation rows")
    return poles


class VaesCircuit:
    """Vaes et al. (2023) plate circuit transferring Cartesian poles into East Antarctica (802)."""

    def __init__(
        self,
        path: Path | str | None = None,
        *,
        expected_sha256: str | None = CIRCUIT_SHA256,
        target_plate: int = TARGET_PLATE,
    ) -> None:
        self.target_plate = _require_int(target_plate, "target_plate")
        self.path = CIRCUIT_PATH if path is None else Path(path)
        if expected_sha256 is not None:
            verify_circuit_file(self.path, expected_sha256)
        self._poles = _load_circuit_csv(self.path)
        self._plates = frozenset(plate for plate, _ in self._poles)
        if self.target_plate not in self._plates:
            raise ValueError(f"target plate {self.target_plate} is absent from {self.path}")
        self._ref_cache: dict[tuple[int, int], np.ndarray] = {}
        self._target_cache: dict[tuple[int, int], np.ndarray] = {}

    @property
    def plates(self) -> frozenset[int]:
        return self._plates

    def ages(self, plate: int) -> tuple[int, ...]:
        plate_id = _require_int(plate, "plate")
        available = sorted(age for p, age in self._poles if p == plate_id)
        if not available:
            raise ValueError(f"plate {plate_id} is absent from {self.path}")
        return tuple(available)

    def euler_pole(self, plate: int, age: int) -> tuple[float, float, float]:
        """Return (EP_lat, EP_lon, EP_ang) in degrees for rotating `plate` to plate 701."""
        plate_id = _require_int(plate, "plate")
        age_ma = _require_int(age, "age")
        key = (plate_id, age_ma)
        if key not in self._poles:
            raise ValueError(f"no Euler pole for plate {plate_id} at {age_ma} Ma in {self.path}")
        return self._poles[key]

    def to_reference(self, plate: int, age: int) -> np.ndarray:
        """Return 3x3 rotation mapping a source Cartesian pole on `plate` into plate 701."""
        plate_id = _require_int(plate, "plate")
        age_ma = _require_int(age, "age")
        key = (plate_id, age_ma)
        if key not in self._ref_cache:
            lat, lon, ang = self.euler_pole(plate_id, age_ma)
            self._ref_cache[key] = euler_matrix(lat, lon, ang)
        return self._ref_cache[key].copy()

    def matrix(self, plate: int, age: int) -> np.ndarray:
        """Return 3x3 rotation mapping a source Cartesian pole on `plate` into `target_plate` (802)."""
        plate_id = _require_int(plate, "plate")
        age_ma = _require_int(age, "age")
        key = (plate_id, age_ma)
        if key not in self._target_cache:
            r_source = self.to_reference(plate_id, age_ma)
            r_target = self.to_reference(self.target_plate, age_ma)
            if plate_id == self.target_plate:
                self._target_cache[key] = np.eye(3, dtype=float)
            else:
                self._target_cache[key] = r_target.T @ r_source
        return self._target_cache[key].copy()
