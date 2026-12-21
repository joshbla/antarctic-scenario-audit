import ast
import hashlib
import math
from pathlib import Path

import numpy as np
import openpyxl
import pygplates
import pytest

from antarctic_drift import latitude_pilot as lp
from antarctic_drift import transfer as tr

RAW = tr.RAW


def _load_vaes_source_functions():
    """Load exact `rotate_with_ep` and `pt_rot` AST from data/raw/APWP_functions.py."""
    source = (RAW / "APWP_functions.py").read_bytes()
    if hashlib.sha256(source).hexdigest() != '4e15010cc8c667868d1e53fb3090fd1747455fda77042027a5571c0a14a7d9cd':
        raise ValueError('Unexpected APWP_functions.py digest; refusing to load')
    tree = ast.parse(source)
    wanted = {"rotate_with_ep", "pt_rot"}
    selected = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in wanted]
    assert {node.name for node in selected} == wanted

    class _PmagShim:
        @staticmethod
        def dir2cart(d):
            lon, lat, r = math.radians(d[0]), math.radians(d[1]), float(d[2])
            return [r * math.cos(lat) * math.cos(lon), r * math.cos(lat) * math.sin(lon), r * math.sin(lat)]

        @staticmethod
        def cart2dir(v):
            lat, lon = tr.vector_to_latlon(np.asarray(v, dtype=float))
            return [lon, lat, float(np.linalg.norm(v))]

    ns = {"np": np, "pmag": _PmagShim()}
    exec(compile(ast.Module(body=selected, type_ignores=[]), "APWP_functions.py", "exec"), ns)
    return ns["rotate_with_ep"], ns["pt_rot"]


def _finite_rotation_matrix(rot: pygplates.FiniteRotation) -> np.ndarray:
    """Convert a pygplates FiniteRotation to an active 3x3 matrix on column vectors."""
    return np.array([(rot * pygplates.PointOnSphere(tuple(e))).to_xyz() for e in np.eye(3)]).T


def _write_csv(path: Path, header: str, rows: list[str]) -> Path:
    path.write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


def test_default_loads_and_verifies_pinned_csv():
    circuit = tr.VaesCircuit()
    assert circuit.path == tr.CIRCUIT_PATH
    assert tr.REFERENCE_PLATE in circuit.plates
    assert tr.TARGET_PLATE in circuit.plates
    assert len(circuit.plates) == 24
    assert circuit.ages(802) == tuple(range(331))


def test_tampered_csv_fails_sha256(tmp_path):
    bad = tmp_path / "Euler_poles_plate_circuit.csv"
    bad.write_bytes(tr.CIRCUIT_PATH.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="SHA-256"):
        tr.VaesCircuit(bad)


def test_known_cardinal_rotations():
    # +90 deg counterclockwise around North Pole maps (0, 0) -> (0, 90)
    r_z = tr.euler_matrix(90.0, 0.0, 90.0)
    assert r_z @ np.array([1.0, 0.0, 0.0]) == pytest.approx([0.0, 1.0, 0.0], abs=1e-15)
    assert r_z @ np.array([0.0, 1.0, 0.0]) == pytest.approx([-1.0, 0.0, 0.0], abs=1e-15)
    assert r_z @ np.array([0.0, 0.0, 1.0]) == pytest.approx([0.0, 0.0, 1.0], abs=1e-15)

    # +90 deg counterclockwise around +x (lat=0, lon=0) maps +y -> +z
    r_x = tr.euler_matrix(0.0, 0.0, 90.0)
    assert r_x @ np.array([0.0, 1.0, 0.0]) == pytest.approx([0.0, 0.0, 1.0], abs=1e-15)
    assert r_x @ np.array([0.0, 0.0, 1.0]) == pytest.approx([0.0, -1.0, 0.0], abs=1e-15)


def test_known_synthetic_circuit_recovers_exact_pole_and_is_frame_invariant(tmp_path):
    """Build synthetic absolute plate histories, derive 701-relative Euler poles, recover 802 pole."""
    rot_701 = pygplates.FiniteRotation((15.0, -40.0), math.radians(28.0))
    rot_101 = pygplates.FiniteRotation((52.0, 110.0), math.radians(-43.0))
    rot_802 = pygplates.FiniteRotation((-25.0, 15.0), math.radians(61.0))

    m_701 = _finite_rotation_matrix(rot_701)
    m_101 = _finite_rotation_matrix(rot_101)
    m_802 = _finite_rotation_matrix(rot_802)

    rel_101_701 = rot_701.get_inverse() * rot_101
    rel_802_701 = rot_701.get_inverse() * rot_802
    lat_101, lon_101, ang_101 = rel_101_701.get_lat_lon_euler_pole_and_angle_degrees()
    lat_802, lon_802, ang_802 = rel_802_701.get_lat_lon_euler_pole_and_angle_degrees()

    csv_path = _write_csv(
        tmp_path / "synth.csv",
        "plate_ID,age,EP_lat,EP_lon,EP_ang",
        [
            "701,150,0,0,0",
            f"101,150,{lat_101:.15f},{lon_101:.15f},{ang_101:.15f}",
            f"802,150,{lat_802:.15f},{lon_802:.15f},{ang_802:.15f}",
        ],
    )
    circuit = tr.VaesCircuit(csv_path, expected_sha256=None)
    r_transfer = circuit.matrix(101, 150)

    # South spin axis in paleogeographic frame: apparent south poles in each plate's frame
    south_spin = np.array([0.0, 0.0, -1.0])
    p_101_south = m_101.T @ south_spin
    p_802_south = m_802.T @ south_spin
    assert r_transfer @ p_101_south == pytest.approx(p_802_south, abs=1e-12)

    # Linearity / polarity preservation: north pole maps to north pole
    assert r_transfer @ (-p_101_south) == pytest.approx(-p_802_south, abs=1e-12)

    # Paleolatitude sign check on marker x on plate 802
    x = tr.unit_vector(-80.0, 90.0)
    true_lat = math.degrees(math.asin(float((m_802 @ x)[2])))
    lat_from_south = math.degrees(math.asin(-float(np.dot(x, r_transfer @ p_101_south))))
    assert lat_from_south == pytest.approx(true_lat, abs=1e-12)

    # Invariance under arbitrary absolute-frame / longitude rotation Q applied to all plates
    q_frame = tr.euler_matrix(90.0, 0.0, 37.5) @ tr.euler_matrix(20.0, -60.0, 14.0)
    r_101_701_q = (q_frame @ m_701).T @ (q_frame @ m_101)
    r_802_701_q = (q_frame @ m_701).T @ (q_frame @ m_802)
    assert r_802_701_q.T @ r_101_701_q == pytest.approx(r_transfer, abs=1e-12)


def test_source_parity_with_apwp_functions():
    rotate_with_ep, _ = _load_vaes_source_functions()
    ep_data = np.genfromtxt(tr.CIRCUIT_PATH, skip_header=1, delimiter=",")
    circuit = tr.VaesCircuit()

    rng = np.random.default_rng(42)
    cases = [
        (101, 100),
        (201, 130),
        (301, 180),
        (501, 200),
        (701, 150),
        (801, 250),
        (802, 181),
        (802, 300),
    ]
    for plate, age in cases:
        plat = float(rng.uniform(-85.0, -10.0))
        plon = float(rng.uniform(0.0, 360.0))
        src_lon, src_lat = rotate_with_ep(plon, plat, age, plate, ep_data, output_type="rvgps")
        src_vec = tr.unit_vector(src_lat, src_lon)

        ref_vec = circuit.to_reference(plate, age) @ tr.unit_vector(plat, plon)
        assert ref_vec == pytest.approx(src_vec, abs=1e-12)

        # Applying R_{802->701} after transfer to 802 must recover Vaes's 701-frame vector
        vec_802 = circuit.matrix(plate, age) @ tr.unit_vector(plat, plon)
        roundtrip_701 = circuit.to_reference(802, age) @ vec_802
        assert roundtrip_701 == pytest.approx(src_vec, abs=1e-12)


def test_parity_with_pygplates_finite_rotation():
    circuit = tr.VaesCircuit()
    for plate in (101, 201, 301, 501, 701, 801, 802):
        for age in (0, 100, 180, 250, 320):
            lat_p, lon_p, ang_p = circuit.euler_pole(plate, age)
            lat_a, lon_a, ang_a = circuit.euler_pole(802, age)
            rot_p = pygplates.FiniteRotation((lat_p, lon_p), math.radians(ang_p))
            rot_a = pygplates.FiniteRotation((lat_a, lon_a), math.radians(ang_a))
            rot_rel = rot_a.get_inverse() * rot_p
            expected = np.array([(rot_rel * pygplates.PointOnSphere(tuple(e))).to_xyz() for e in np.eye(3)]).T
            assert circuit.matrix(plate, age) == pytest.approx(expected, abs=1e-12)


def test_group_and_frame_properties_on_real_csv():
    circuit = tr.VaesCircuit()
    # Plate 701 is the fixed reference frame (identity at every age)
    for age in range(0, 331, 10):
        assert circuit.to_reference(701, age) == pytest.approx(np.eye(3), abs=1e-15)
        assert circuit.matrix(701, age) == pytest.approx(circuit.to_reference(802, age).T, abs=1e-15)
        assert circuit.matrix(802, age) == pytest.approx(np.eye(3), abs=1e-15)

    # At 0 Ma every plate maps by identity; at >0 Ma 802->701 is non-identity
    for plate in circuit.plates:
        assert circuit.matrix(plate, 0) == pytest.approx(np.eye(3), abs=1e-15)
    assert not np.allclose(circuit.to_reference(802, 180), np.eye(3))

    # Proper orthogonality and cache immutability
    m = circuit.matrix(101, 180)
    assert m.shape == (3, 3)
    assert m.dtype == np.float64
    assert m.T @ m == pytest.approx(np.eye(3), abs=1e-14)
    assert np.linalg.det(m) == pytest.approx(1.0, abs=1e-14)
    m[:] = 0.0
    assert circuit.matrix(101, 180).T @ circuit.matrix(101, 180) == pytest.approx(np.eye(3), abs=1e-14)

    # numpy integer types are accepted as exact integers
    assert circuit.matrix(np.int64(101), np.int64(180)) == pytest.approx(circuit.matrix(101, 180), abs=0.0)

    # Transitivity across arbitrary target plate
    circuit_801 = tr.VaesCircuit(target_plate=801)
    assert circuit_801.matrix(101, 180) == pytest.approx(
        circuit.matrix(801, 180).T @ circuit.matrix(101, 180), abs=1e-14
    )


def test_direction_matches_merdith_relative_to_802_at_dev_ages():
    """Cross-check rotation sense against Merdith relative rotations anchored at 802 (>=100 Ma)."""
    circuit = tr.VaesCircuit()
    rm = pygplates.RotationModel(str(lp.verify_inputs()["merdith"]))

    # Australia (801) to East Antarctica (802) in Gondwana (180..300 Ma) matches to <0.01 deg
    for age in (180, 200, 250, 300):
        rot = rm.get_rotation(float(age), 801, anchor_plate_id=802, use_identity_for_missing_plate_ids=False)
        r_gp = np.array([(rot * pygplates.PointOnSphere(tuple(e))).to_xyz() for e in np.eye(3)]).T
        r_vaes = circuit.matrix(801, age)
        angle_deg = math.degrees(math.acos(float(np.clip((np.trace(r_gp.T @ r_vaes) - 1.0) / 2.0, -1.0, 1.0))))
        assert angle_deg < 0.01

    # Plate 701 -> 802 agrees within 1.5 deg across 100..300 Ma (inverted sense differs by >50 deg)
    for age in (100, 150, 180, 200, 300):
        rot = rm.get_rotation(float(age), 701, anchor_plate_id=802, use_identity_for_missing_plate_ids=False)
        r_gp = np.array([(rot * pygplates.PointOnSphere(tuple(e))).to_xyz() for e in np.eye(3)]).T
        r_vaes = circuit.matrix(701, age)
        ang_correct = math.degrees(math.acos(float(np.clip((np.trace(r_gp.T @ r_vaes) - 1.0) / 2.0, -1.0, 1.0))))
        ang_wrong = math.degrees(math.acos(float(np.clip((np.trace(r_gp.T @ r_vaes.T) - 1.0) / 2.0, -1.0, 1.0))))
        assert ang_correct < 1.5
        assert ang_wrong > 50.0


def test_dev_age_180ma_poles_align_with_direct_802_observations():
    """Real magnetic observations check, restricted strictly to development ages min_age >= 100 Ma."""
    circuit = tr.VaesCircuit()
    wb = openpyxl.load_workbook(RAW / "Table_S2.xlsx", data_only=True, read_only=True)
    ws = wb[wb.sheetnames[0]]
    rows = ws.iter_rows(values_only=True)
    next(rows)
    next(rows)
    headers = next(rows)
    col = {h: i for i, h in enumerate(headers) if h is not None}

    direct_802 = []
    transferred_other = []
    wrong_sense_other = []
    dev_plat_signs = []
    for row in rows:
        if row[col["name"]] is None:
            continue
        excl = row[col["excl"]]
        deenen = row[col["Deenen"]]
        age = row[col["age"]]
        min_age = row[col["min_age"]]
        max_age = row[col["max_age"]]
        if not (excl == 0 and deenen != False and (max_age - min_age) <= 20.0):
            continue
        if min_age < 100.0:
            continue  # Reserve <100 Ma observations strictly untouched

        plat = float(row[col["plat"]])
        plon = float(row[col["plon"]])
        plate = int(row[col["plateID"]])
        dev_plat_signs.append(plat < 0.0)

        # Verify Table S2 Rlat/Rlon parity on exact integer-age poles using CSV circuit
        if float(age).is_integer() and row[col["Rlat"]] is not None:
            v_ref = tr.unit_vector(float(row[col["Rlat"]]), float(row[col["Rlon"]]))
            v_calc = circuit.to_reference(plate, int(age)) @ tr.unit_vector(plat, plon)
            ang = math.degrees(math.acos(float(np.clip(np.dot(v_calc, v_ref), -1.0, 1.0))))
            assert ang < 0.05

        if 175.0 <= age <= 190.0:
            age_int = round(age)
            v = tr.unit_vector(plat, plon)
            v_802 = circuit.matrix(plate, age_int) @ v
            if plate == 802:
                direct_802.append(v_802)
            else:
                transferred_other.append(v_802)
                wrong_sense_other.append(circuit.to_reference(802, age_int) @ circuit.to_reference(plate, age_int) @ v)

    wb.close()
    # All filtered development poles in Table S2 are south poles (negative latitude)
    assert len(dev_plat_signs) == 152
    assert all(dev_plat_signs)

    # 175-190 Ma transferred poles cluster tightly around the 3 direct plate-802 Jurassic poles
    assert len(direct_802) == 3
    assert len(transferred_other) >= 10
    mean_802 = np.mean(direct_802, axis=0)
    mean_802 /= np.linalg.norm(mean_802)

    dists_correct = [math.degrees(math.acos(float(np.clip(np.dot(mean_802, v), -1.0, 1.0)))) for v in transferred_other]
    dists_wrong = [math.degrees(math.acos(float(np.clip(np.dot(mean_802, v), -1.0, 1.0)))) for v in wrong_sense_other]
    assert float(np.median(dists_correct)) < 12.0
    assert max(dists_correct) < 25.0
    assert float(np.median(dists_wrong)) > 90.0


@pytest.mark.parametrize(
    "plate,age",
    [
        (101, 180.5),
        (101, 180.0),
        (101, float("nan")),
        (101, None),
        (101, True),
        (101, "180"),
        (101.0, 180),
        (None, 180),
        (False, 180),
        ("101", 180),
    ],
)
def test_non_integer_arguments_rejected(plate, age):
    circuit = tr.VaesCircuit()
    with pytest.raises(TypeError):
        circuit.matrix(plate, age)


@pytest.mark.parametrize(
    "plate,age",
    [
        (999, 180),   # unknown plate
        (101, -1),    # negative age
        (101, 331),   # beyond 330 Ma ceiling
        (802, 331),   # same-plate lookup must still validate age exists
        (304, 100),   # plate 304 ends at 83 Ma
        (601, 150),   # plate 601 ends at 130 Ma
    ],
)
def test_missing_plate_or_age_rejected(plate, age):
    circuit = tr.VaesCircuit()
    with pytest.raises(ValueError):
        circuit.matrix(plate, age)


@pytest.mark.parametrize(
    "header,rows",
    [
        ("plate_ID,age,lat,lon,ang", ["802,0,0,0,0"]),                  # wrong header
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", []),                      # no rows
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,0,0"]),           # truncated row
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,,0,0"]),          # blank cell
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,nan,0,0"]),       # NaN
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,0,inf,0"]),       # Inf
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,10.5,0,0,0"]),      # fractional age
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,10.0,0,0,0"]),      # float-formatted age
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,-1,0,0,0"]),        # negative age
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,95.0,0,0"]),      # invalid latitude
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["802,0,0,0,0", "802,0,0,0,0"]),  # duplicate
        ("plate_ID,age,EP_lat,EP_lon,EP_ang", ["101,0,0,0,0"]),         # target plate 802 absent
    ],
)
def test_malformed_or_missing_csv_values_rejected(tmp_path, header, rows):
    path = _write_csv(tmp_path / "bad.csv", header, rows)
    with pytest.raises(ValueError):
        tr.VaesCircuit(path, expected_sha256=None)


def test_missing_target_plate_at_age_rejected(tmp_path):
    path = _write_csv(
        tmp_path / "partial.csv",
        "plate_ID,age,EP_lat,EP_lon,EP_ang",
        [
            "802,0,0,0,0",
            "101,0,0,0,0",
            "101,100,10.0,20.0,30.0",
        ],
    )
    circuit = tr.VaesCircuit(path, expected_sha256=None)
    assert circuit.matrix(101, 0) == pytest.approx(np.eye(3))
    with pytest.raises(ValueError):
        circuit.matrix(101, 100)
