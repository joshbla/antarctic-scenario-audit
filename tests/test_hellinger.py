import math
import zipfile

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import hellinger as hl

# Published Table 2 values from Cande & Patriat (2015, GJI 200, p. 233):
# chron: (lat, lon, angle, kappahat, a, b, c, d, e, f, points, segs)
TABLE2 = {
    "C20o": (12.19, -41.44, 7.90, 0.88, 5.23, 4.52, 4.72, -4.51, -4.45, 5.17, 75, 9),
    "C21o": (10.00, -40.66, 8.83, 1.18, 2.33, 1.85, 2.21, -2.59, -2.63, 4.27, 95, 12),
    "C22o": (8.02, -39.67, 9.19, 1.29, 2.22, 1.30, 1.63, -3.28, -2.78, 6.89, 69, 9),
    "C23o": (7.61, -39.30, 9.63, 0.83, 4.99, 3.12, 3.21, -5.85, -4.45, 9.56, 66, 9),
    "C24o": (7.60, -39.57, 9.98, 0.54, 1.95, 1.56, 1.77, -1.55, -1.88, 2.93, 104, 15),
    "C26y": (6.69, -42.74, 10.58, 1.51, 19.80, 19.86, 20.96, -20.79, -20.88, 25.79, 46, 5),
    "C28y": (3.81, -43.67, 11.17, 0.60, 6.17, 5.74, 6.42, -9.86, -9.61, 18.52, 61, 8),
    "C31y": (0.64, -43.29, 11.98, 0.33, 4.04, 2.61, 2.29, -5.82, -3.96, 10.15, 95, 12),
    "C32y": (-3.27, -41.14, 12.83, 1.16, 7.44, 3.15, 1.82, -10.99, -4.82, 18.58, 83, 11),
    "C33y": (-5.38, -39.54, 13.91, 0.94, 12.38, 5.22, 3.21, -19.64, -9.15, 33.90, 67, 9),
    "C33o": (-3.27, -39.79, 15.98, 1.14, 7.99, 3.68, 2.21, -13.28, -6.41, 23.63, 91, 9),
    "C34y": (-1.35, -39.52, 17.82, 0.50, 5.97, 3.19, 2.08, -10.07, -5.63, 18.21, 122, 10),
}


def _xyz_to_latlon(v: np.ndarray) -> tuple[float, float]:
    v = v / np.linalg.norm(v)
    return math.degrees(math.asin(float(np.clip(v[2], -1.0, 1.0)))), math.degrees(math.atan2(float(v[1]), float(v[0])))


def _synthetic_picks(
    rot_true: Rotation,
    *,
    sigma_km: float = 5.0,
    noise_km: float = 0.0,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Create 6 conjugate ridge/FZ segments where flank 2 = rot_true(flank 1) (+ optional noise)."""
    r_mat = rot_true.as_matrix()
    noise_rad = noise_km / hl.EARTH_RADIUS_KM
    rows: list[list[float]] = []
    for seg in range(1, 7):
        lat0 = -56.0 + 3.5 * seg
        lon0 = 8.0 + 9.0 * seg
        p0 = np.array(
            [
                math.cos(math.radians(lat0)) * math.cos(math.radians(lon0)),
                math.cos(math.radians(lat0)) * math.sin(math.radians(lon0)),
                math.sin(math.radians(lat0)),
            ],
            dtype=float,
        )
        ref = np.array([0.0, 0.0, 1.0]) if seg % 2 == 0 else np.array([1.0, 0.0, 0.0])
        tangent = np.cross(p0, ref)
        tangent /= np.linalg.norm(tangent)
        gc_axis = np.cross(p0, tangent)

        for flank, offsets in ((1, np.linspace(-2.0, 2.0, 5)), (2, np.linspace(-1.7, 1.7, 5))):
            for deg in offsets:
                v = Rotation.from_rotvec(math.radians(float(deg)) * gc_axis).apply(p0)
                if flank == 2:
                    v = r_mat @ v
                if noise_rad > 0.0:
                    assert rng is not None
                    basis_ref = np.array([1.0, 0.0, 0.0]) if abs(v[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                    e1 = np.cross(v, basis_ref)
                    e1 /= np.linalg.norm(e1)
                    e2 = np.cross(v, e1)
                    d = rng.normal(0.0, noise_rad, size=2)
                    v = v + d[0] * e1 + d[1] * e2
                    v /= np.linalg.norm(v)
                lat, lon = _xyz_to_latlon(v)
                rows.append([float(flank), float(seg), lat, lon, sigma_km])
    return np.asarray(rows, dtype=np.float64)


def test_load_verifies_pinned_archive_and_shapes():
    picks = hl.load()
    assert tuple(picks.keys()) == hl.CHRONS
    assert len(picks) == 12
    for chron, rows in picks.items():
        assert isinstance(rows, np.ndarray)
        assert rows.dtype == np.float64
        assert rows.ndim == 2 and rows.shape[1] == 5
        assert np.all(np.isfinite(rows))
        assert set(rows[:, 0]).issubset({1.0, 2.0})
        exp_n = 63 if chron == "C23o" else TABLE2[chron][10]
        exp_s = TABLE2[chron][11]
        assert rows.shape[0] == exp_n
        assert set(rows[:, 1].astype(int)) == set(range(1, exp_s + 1))


def test_tampered_archive_rejected(tmp_path):
    bad = tmp_path / "swir.zip"
    bad.write_bytes(hl.ARCHIVE_PATH.read_bytes() + b"\x00")
    with pytest.raises(ValueError, match="SHA-256"):
        hl.load(bad)


def test_parse_pick_skips_inactive_and_rejects_malformed_active():
    text = "\n".join(
        [
            "1",
            "1 1 -55.0 20.0 3.0",
            "1 1 -55.5 20.5 3.0",
            "2 1 -45.0 30.0 3.0",
            "2 99 -  36.382724 38.909421 5.0 1",  # C33y-style malformed inactive line
            "2 2 -29.27 56.52 5.0 1",  # segment > header count (C23o-style)
        ]
    )
    arr = hl._parse_pick_text(text)
    assert arr.shape == (3, 5)

    bad_active = "\n".join(
        [
            "1",
            "1 1 -  55.0 20.0 3.0",
            "1 1 -55.5 20.5 3.0",
            "2 1 -45.0 30.0 3.0",
        ]
    )
    with pytest.raises(ValueError, match="non-numeric"):
        hl._parse_pick_text(bad_active)


def test_loss_matches_archived_models_at_ahat():
    picks = hl.load()
    models = hl.load_archived_models()
    for chron in hl.CHRONS:
        rows = picks[chron]
        mod = models[chron]
        val = hl.loss(rows, mod.rotation)
        rel = abs(val - mod.unscaled_loss) / mod.unscaled_loss
        tol = 5e-7 if chron == "C21o" else 1e-9  # C21o model file was saved in single precision
        assert rel < tol, f"{chron}: loss={val}, archived={mod.unscaled_loss}, rel={rel:.2e}"

        # Wrong direction (inverting the rotation) must have dramatically larger loss
        wrong_val = hl.loss(rows, mod.rotation.inv())
        assert wrong_val > 20.0 * val


def test_loss_scaling_and_permutation_invariance():
    rows = hl.load()["C24o"]
    rot = hl.load_archived_models()["C24o"].rotation
    base = hl.loss(rows, rot)

    # Halving sigma quadruples unscaled loss
    scaled = rows.copy()
    scaled[:, 4] *= 0.5
    assert hl.loss(scaled, rot) == pytest.approx(4.0 * base, rel=1e-13)

    # Row permutation and segment relabeling preserve loss exactly
    rng = np.random.default_rng(7)
    perm = rows[rng.permutation(len(rows))].copy()
    perm[:, 1] = perm[:, 1] * 3.0 + 10.0
    assert hl.loss(perm, rot) == pytest.approx(base, rel=1e-13)


def test_analytical_left_gradient_matches_finite_difference():
    rows = hl.load()["C23o"]
    xyz, w2, is_f1, seg_indices = hl._prepare_rows(rows)
    a0 = hl.euler_to_rotation(6.5, -38.5, 9.4).as_matrix()
    _, g_ana, _ = hl._loss_grad_h_left(xyz, w2, is_f1, seg_indices, a0, need_grad=True)
    assert g_ana is not None

    eps = 1e-7
    g_fd = np.zeros(3)
    for k in range(3):
        v = np.zeros(3)
        v[k] = eps
        lp = hl._loss_grad_h_left(xyz, w2, is_f1, seg_indices, Rotation.from_rotvec(v).as_matrix() @ a0)[0]
        lm = hl._loss_grad_h_left(xyz, w2, is_f1, seg_indices, Rotation.from_rotvec(-v).as_matrix() @ a0)[0]
        g_fd[k] = (lp - lm) / (2.0 * eps)
    assert g_ana == pytest.approx(g_fd, rel=1e-7, abs=1e-6)


@pytest.fixture(scope='module')
def archive_fits():
    return {k: hl.fit_details(rows) for k, rows in hl.load().items()}


def test_reproduces_all_12_swir_archived_models_from_picks(archive_fits):
    picks = hl.load()
    models = hl.load_archived_models()
    for chron in hl.CHRONS:
        rows = picks[chron]
        mod = models[chron]

        res = archive_fits[chron]
        rot, cov_left = res.rotation, res.cov_left
        assert hl.loss(rows, rot) == res.loss

        # Rotation reproduction from picks alone (no reference rotation imported)
        d_ang_deg = math.degrees((rot * mod.rotation.inv()).magnitude())
        assert d_ang_deg < 5e-5, f"{chron}: rotation mismatch {d_ang_deg:.2e} deg"
        lat, lon, ang = hl.rotation_to_euler(rot)
        assert abs(lat - mod.lat_deg) < 1e-4
        assert abs(lon - mod.lon_deg) < 1e-4
        assert abs(ang - mod.angle_deg) < 1e-5

        # Objective: our optimizer should achieve <= archived loss on all double-precision models
        if chron == "C21o":
            assert abs(res.loss - mod.unscaled_loss) / mod.unscaled_loss < 5e-7
        else:
            assert res.loss <= mod.unscaled_loss + 1e-10
            assert abs(res.loss - mod.unscaled_loss) / mod.unscaled_loss < 1e-8

        # Unscaled H11.2 and right-perturbation covariance match archived hellinger1 output
        rel_h = np.linalg.norm(res.h112_right - mod.h112) / np.linalg.norm(mod.h112)
        rel_cov_u = np.linalg.norm(res.cov_right_unscaled - mod.cov_unscaled) / np.linalg.norm(mod.cov_unscaled)
        assert rel_h < 5e-5
        assert rel_cov_u < 5e-5

        # Left-perturbation covariance convention and properties
        a_mat = rot.as_matrix()
        assert cov_left.shape == (3, 3)
        assert cov_left == pytest.approx(cov_left.T, abs=1e-18)
        assert np.all(np.linalg.eigvalsh(cov_left) > 0.0)
        expected_left = (1.0 / res.kappahat) * (a_mat @ res.cov_right_unscaled @ a_mat.T)
        assert cov_left == pytest.approx(expected_left, rel=1e-13)

        # Scaled covariance must match Table 2's (1/kappahat) * cov_unscaled on 11/12 chrons
        if chron != "C23o":
            assert res.df == mod.df
            assert res.kappahat == pytest.approx(mod.kappahat, rel=1e-5)
            expected_right_scaled = mod.cov_unscaled / mod.kappahat
            assert np.linalg.norm(res.cov_right - expected_right_scaled) / np.linalg.norm(expected_right_scaled) < 5e-5


def test_reproduces_table2_published_values(archive_fits):
    for chron, t2 in TABLE2.items():
        res = archive_fits[chron]
        lat, lon, ang = hl.rotation_to_euler(res.rotation)
        c = res.cov_right_unscaled * 1e7
        assert abs(lat - t2[0]) <= 0.006
        assert abs(lon - t2[1]) <= 0.006
        assert abs(ang - t2[2]) <= 0.006
        if chron != "C23o":
            assert abs(res.kappahat - t2[3]) <= 0.006
            assert res.n_points == t2[10]
        assert res.n_segments == t2[11]
        for actual, pub in zip((c[0, 0], c[0, 1], c[1, 1], c[0, 2], c[1, 2], c[2, 2]), t2[4:10]):
            assert abs(actual - pub) <= 0.006


def test_c23o_segment_10_discrepancy_and_kappa_ratio():
    """Verify why archived C23o reports n=66, df=45 while only 63 picks in segments 1..9 enter the fit."""
    with zipfile.ZipFile(hl.ARCHIVE_PATH, "r") as zf:
        raw_text = zf.read(
            f"{hl.SWIR_PREFIX}ANT-AFR.C23o.SWIR_Tbl2.data.Cande+Patriat_2015_GJI.pick"
        ).decode("utf-8")
    lines = [line.strip() for line in raw_text.splitlines() if line.strip()]
    assert int(lines[0]) == 9
    all_rows = np.array(
        [[int(p[0]), int(p[1]), float(p[2]), float(p[3]), float(p[4])] for p in (l.split() for l in lines[1:])],
        dtype=float,
    )
    seg10 = all_rows[all_rows[:, 1] == 10.0]
    assert seg10.shape[0] == 3
    assert np.all(seg10[:, 0] == 2.0)  # one-sided flank-2 segment

    active = hl.load()["C23o"]
    mod = hl.load_archived_models()["C23o"]
    assert active.shape[0] == 63
    assert mod.n_points == 66 and mod.n_segments == 9 and mod.df == 45

    # At archived ahat, loss on segments 1..9 matches 45 / kappahat_archived to < 1e-9,
    # whereas including segment 10 adds ~0.00445 (> 8e-5 relative discrepancy).
    loss_active = hl.loss(active, mod.rotation)
    loss_with_seg10 = hl.loss(all_rows, mod.rotation)
    assert abs(loss_active - mod.unscaled_loss) / mod.unscaled_loss < 1e-9
    assert loss_with_seg10 - loss_active == pytest.approx(0.00444849, rel=1e-4)

    # At archived ahat, H11.2 on segments 1..9 matches archived H11.2 to < 1e-10
    xyz, w2, is_f1, seg_indices = hl._prepare_rows(active)
    _, _, h_left_ref = hl._loss_grad_h_left(xyz, w2, is_f1, seg_indices, mod.ahat, need_h=True)
    assert h_left_ref is not None
    h_right_ref = mod.ahat.T @ h_left_ref @ mod.ahat
    assert np.linalg.norm(h_right_ref - mod.h112) / np.linalg.norm(mod.h112) < 1e-10

    # Refit from picks avoids the L ≈ 58.73 local minimum and finds L ≈ 54.33 with true df = 42
    res = hl.fit_details(active)
    assert res.loss < 54.33
    assert res.df == 42
    assert res.kappahat / mod.kappahat == pytest.approx(42.0 / 45.0, rel=1e-6)
    # True df=42 scaled covariance is 45/42 = 15/14 (+7.14%) larger than archived Table 2 scaled covariance
    archived_scaled = mod.cov_unscaled / mod.kappahat
    assert np.linalg.norm(res.cov_right - (45.0 / 42.0) * archived_scaled) / np.linalg.norm(res.cov_right) < 5e-5


def test_sigma_scale_invariance_of_fit():
    rows = hl.load()["C20o"]
    rot1, cov1 = hl.fit(rows)
    scaled = rows.copy()
    scaled[:, 4] *= 3.7
    rot2, cov2 = hl.fit(scaled)
    assert math.degrees((rot1 * rot2.inv()).magnitude()) < 1e-10
    assert cov2 == pytest.approx(cov1, rel=1e-10)


def test_antarctica_fixed_inversion_identity():
    """Confirm documented conversion between flank1->flank2 and flank2->flank1 (Antarctica fixed)."""
    rows = hl.load()["C34y"]
    res = hl.fit_details(rows)
    rot_ant_to_afr = res.rotation
    rot_afr_to_ant = rot_ant_to_afr.inv()

    # Swapping flank labels 1 <-> 2 fits the inverse rotation and moves left cov to Antarctica frame
    swapped = rows.copy()
    swapped[:, 0] = 3.0 - swapped[:, 0]
    rot_swap, cov_swap_left = hl.fit(swapped)

    assert math.degrees((rot_swap * rot_afr_to_ant.inv()).magnitude()) < 1e-7
    converted_cov = rot_afr_to_ant.as_matrix() @ res.cov_left @ rot_ant_to_afr.as_matrix()
    assert converted_cov == pytest.approx(res.cov_right, rel=1e-13)
    assert cov_swap_left == pytest.approx(converted_cov, rel=1e-5)
    assert hl.loss(swapped, rot_afr_to_ant) == pytest.approx(res.loss, rel=1e-12)


def test_synthetic_exact_recovery_large_angle_and_frame_equivariance():
    rot_true = hl.euler_to_rotation(25.0, -70.0, 65.0)
    rows = _synthetic_picks(rot_true, sigma_km=4.0, noise_km=0.0)
    rot_hat, cov_left = hl.fit(rows)

    assert math.degrees((rot_hat * rot_true.inv()).magnitude()) < 1e-10
    assert hl.loss(rows, rot_hat) < 1e-12
    assert cov_left == pytest.approx(np.zeros((3, 3)), abs=1e-18)

    # Frame equivariance on noisy picks: apply Q1 to flank 1 and Q2 to flank 2 -> R' = Q2 R Q1^T, Cov_L' = Q2 Cov_L Q2^T
    rng = np.random.default_rng(101)
    noisy = _synthetic_picks(rot_true, sigma_km=5.0, noise_km=5.0, rng=rng)
    r1, cov1 = hl.fit(noisy)

    q1 = hl.euler_to_rotation(-40.0, 120.0, 35.0)
    q2 = hl.euler_to_rotation(50.0, 15.0, 48.0)
    transformed = noisy.copy()
    for i in range(len(transformed)):
        v = hl._latlon_to_xyz(np.array([transformed[i, 2]]), np.array([transformed[i, 3]]))[0]
        v_new = q1.apply(v) if transformed[i, 0] == 1.0 else q2.apply(v)
        transformed[i, 2], transformed[i, 3] = _xyz_to_latlon(v_new)

    r2, cov2 = hl.fit(transformed)
    expected_r2 = q2 * r1 * q1.inv()
    assert math.degrees((r2 * expected_r2.inv()).magnitude()) < 1e-7
    assert cov2 == pytest.approx(q2.as_matrix() @ cov1 @ q2.inv().as_matrix(), rel=1e-5)


def test_monte_carlo_left_perturbation_covariance_calibration():
    """Verify left-perturbation frame and scaling via Monte Carlo on a 60 deg synthetic rotation."""
    rot_true = hl.euler_to_rotation(22.0, -55.0, 60.0)
    r_true = rot_true.as_matrix()
    rng = np.random.default_rng(2025)

    n_trials = 80
    losses_over_df = []
    maha_left = []
    maha_wrong_right = []
    for _ in range(n_trials):
        rows = _synthetic_picks(rot_true, sigma_km=5.0, noise_km=5.0, rng=rng)
        res = hl.fit_details(rows)
        losses_over_df.append(res.loss / res.df)
        # Left perturbation u_L defined by R_true = exp([u_L]_x) @ R_hat
        u_left = Rotation.from_matrix(r_true @ res.rotation.inv().as_matrix()).as_rotvec()
        maha_left.append(float(u_left @ np.linalg.solve(res.cov_left, u_left)))
        maha_wrong_right.append(float(u_left @ np.linalg.solve(res.cov_right, u_left)))

    assert 0.85 <= float(np.mean(losses_over_df)) <= 1.15
    # Exact expectation of u^T Cov^{-1} u with df=45 is 3 * df / (df - 2) = 3.14
    assert 2.3 <= float(np.mean(maha_left)) <= 4.0
    # Unconjugated right-perturbation covariance must fail calibration dramatically at 60 deg
    assert float(np.mean(maha_wrong_right)) > 8.0


def test_subset_with_noncontiguous_segment_ids():
    """Subsetting out shared segments (e.g. C23o segments 1, 3, 5) works with non-contiguous IDs."""
    rows = hl.load()["C23o"]
    sub = rows[~np.isin(rows[:, 1], [1.0, 3.0, 5.0])]
    rot, cov = hl.fit(sub)
    assert cov.shape == (3, 3)
    assert np.all(np.linalg.eigvalsh(cov) > 0.0)
    base_loss = hl.loss(sub, rot)
    # The all-centroid start alone finds a remote minimum at 43.477.
    assert base_loss == pytest.approx(38.55, abs=1e-5)
    for axis in np.eye(3):
        for sign in (-1.0, 1.0):
            perturbed = Rotation.from_rotvec(sign * 1e-4 * axis) * rot
            assert hl.loss(sub, perturbed) >= base_loss - 1e-10


def test_invalid_inputs_rejected():
    valid = hl.load()["C26y"]
    rot = Rotation.identity()

    with pytest.raises(TypeError):
        hl.loss(valid, np.eye(3))  # type: ignore[arg-type]

    with pytest.raises(ValueError, match="shape"):
        hl.loss(valid[:, :4], rot)

    with pytest.raises(ValueError, match="non-empty"):
        hl.loss(np.empty((0, 5)), rot)

    bad_flank = valid.copy()
    bad_flank[0, 0] = 3.0
    with pytest.raises(ValueError, match="flank"):
        hl.loss(bad_flank, rot)

    bad_seg = valid.copy()
    bad_seg[0, 1] = 1.5
    with pytest.raises(ValueError, match="segment"):
        hl.loss(bad_seg, rot)

    bad_lat = valid.copy()
    bad_lat[0, 2] = 95.0
    with pytest.raises(ValueError, match="latitude"):
        hl.loss(bad_lat, rot)

    bad_sig = valid.copy()
    bad_sig[0, 4] = 0.0
    with pytest.raises(ValueError, match="sigma"):
        hl.loss(bad_sig, rot)

    nan_row = valid.copy()
    nan_row[0, 3] = math.nan
    with pytest.raises(ValueError, match="finite"):
        hl.loss(nan_row, rot)

    # Insufficient degrees of freedom: 1 segment with 4 points -> df = 4 - 2 - 3 = -1
    few = valid[valid[:, 1] == 1.0][:4]
    with pytest.raises(ValueError, match="degrees of freedom"):
        hl.fit(few)

    # Single flank only -> cannot constrain rotation
    one_flank = valid[valid[:, 0] == 1.0]
    with pytest.raises(ValueError, match="both flanks"):
        hl.fit(one_flank)

    # Overflowed / underflowed sigma weights
    tiny_sig = valid.copy()
    tiny_sig[0, 4] = 1e-200
    with pytest.raises(ValueError, match="weights"):
        hl.loss(tiny_sig, rot)

    huge_sig = valid.copy()
    huge_sig[0, 4] = 1e200
    with pytest.raises(ValueError, match="weights"):
        hl.loss(huge_sig, rot)

    # Invalid grad_tol
    for bad_tol in (0.0, -1e-8, math.nan, math.inf):
        with pytest.raises(ValueError, match="grad_tol"):
            hl.fit_details(valid, grad_tol=bad_tol)


def _parallel_weak_picks(
    rot_true: Rotation,
    *,
    n_segs: int = 3,
    seg_len_deg: float = 0.8,
    spread_lon_deg: float = 2.0,
    noise_km: float = 2.0,
    seed: int = 2,
) -> np.ndarray:
    """Create near-parallel magnetic-only conjugate segments (weak azimuth/pole constraint)."""
    rng = np.random.default_rng(seed)
    r_mat = rot_true.as_matrix()
    noise_rad = noise_km / hl.EARTH_RADIUS_KM
    rows: list[list[float]] = []
    for s in range(1, n_segs + 1):
        lat0 = -35.0 + 0.5 * (s - 1)
        lon0 = 55.0 + (spread_lon_deg / max(n_segs - 1, 1)) * (s - 1)
        p0 = np.array(
            [
                math.cos(math.radians(lat0)) * math.cos(math.radians(lon0)),
                math.cos(math.radians(lat0)) * math.sin(math.radians(lon0)),
                math.sin(math.radians(lat0)),
            ],
            dtype=float,
        )
        east = np.cross(np.array([0.0, 0.0, 1.0]), p0)
        east /= np.linalg.norm(east)
        gc_axis = np.cross(p0, east)
        for flank, offs in (
            (1, np.linspace(-seg_len_deg / 2.0, seg_len_deg / 2.0, 5)),
            (2, np.linspace(-seg_len_deg / 2.0, seg_len_deg / 2.0, 5)),
        ):
            for deg in offs:
                v = Rotation.from_rotvec(math.radians(float(deg)) * gc_axis).apply(p0)
                if flank == 2:
                    v = r_mat @ v
                if noise_rad > 0.0:
                    ref = np.array([1.0, 0.0, 0.0]) if abs(v[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                    e1 = np.cross(v, ref)
                    e1 /= np.linalg.norm(e1)
                    e2 = np.cross(v, e1)
                    d = rng.normal(0.0, noise_rad, size=2)
                    v = v + d[0] * e1 + d[1] * e2
                    v /= np.linalg.norm(v)
                lat, lon = _xyz_to_latlon(v)
                rows.append([float(flank), float(s), lat, lon, 3.0])
    return np.asarray(rows, dtype=np.float64)


def test_archive_fit_details_optimizer_and_identifiability_diagnostics(archive_fits):
    for chron, res in archive_fits.items():
        assert res.optimizer_status in (0, 2), f"{chron}: unexpected status {res.optimizer_status}"
        assert res.optimizer_precision_limited == (res.optimizer_status == 2)
        assert res.optimizer_nit >= 0
        assert isinstance(res.optimizer_message, str) and len(res.optimizer_message) > 0
        assert math.isfinite(res.loss) and res.loss > 0.0
        assert math.isfinite(res.kappahat) and res.kappahat > 0.0
        assert math.isfinite(res.grad_norm) and res.grad_norm >= 0.0
        assert math.isfinite(res.grad_norm_normalized) and res.grad_norm_normalized <= hl.DEFAULT_GRAD_TOL
        assert math.isfinite(res.h112_cond) and res.h112_cond >= 1.0
        assert res.n_starts >= res.n_converged_starts >= 1
        assert res.n_distinct_minima >= 1
        assert res.centroid_gap_deg >= 0.0
        if res.n_distinct_minima > 1:
            assert res.second_best_loss is not None and res.second_best_loss >= res.loss
        else:
            assert res.second_best_loss is None
        for mat in (
            res.h112_left,
            res.h112_right,
            res.cov_left_unscaled,
            res.cov_right_unscaled,
            res.cov_left,
            res.cov_right,
        ):
            assert np.all(np.isfinite(mat))


def test_normalized_gradient_and_cond_invariance():
    rows = hl.load()["C20o"]
    base = hl.fit_details(rows)

    for factor in (1e-3, 1e4):
        scaled = rows.copy()
        scaled[:, 4] *= factor
        res = hl.fit_details(scaled)
        w2_scaled = hl.EARTH_RADIUS_KM_SQ / (scaled[:, 4] ** 2)
        assert math.degrees((res.rotation * base.rotation.inv()).magnitude()) < 1e-8
        assert res.grad_norm_normalized <= 1e-10
        assert res.grad_norm_normalized == pytest.approx(res.grad_norm / float(np.sum(w2_scaled)), rel=1e-14)
        assert res.h112_cond == pytest.approx(base.h112_cond, rel=1e-7)

    # Duplicating rows leaves weight-normalized gradient and H11.2 condition number invariant
    doubled = np.vstack([rows, rows])
    res_dup = hl.fit_details(doubled)
    assert res_dup.grad_norm_normalized <= hl.DEFAULT_GRAD_TOL
    assert res_dup.h112_cond == pytest.approx(base.h112_cond, rel=1e-8)


def test_optimizer_termination_failure_raises_optimization_error(monkeypatch):
    """Exceeding maxiter (status=1) fails with OptimizationError even if gradient is small."""
    rows = hl.load()["C23o"]
    true_fit = hl.fit_details(rows)

    # Case 1: genuine maxiter truncation via 1-iteration cap on a harder start
    monkeypatch.setattr(hl, "_STAGE1_MAXITER", 1)
    monkeypatch.setattr(hl, "_STAGE2_MAXITER", 1)
    # Build a synthetic large-angle case where 1 BFGS iteration cannot converge
    rot_true = hl.euler_to_rotation(25.0, -70.0, 65.0)
    synth = _synthetic_picks(rot_true, sigma_km=4.0, noise_km=2.0, rng=np.random.default_rng(11))
    # Force an initial start far from the solution so 1-iter BFGS definitely hits maxiter
    monkeypatch.setattr(hl, "_initial_candidates", lambda *args: [np.eye(3, dtype=np.float64)])
    with pytest.raises(hl.OptimizationError, match="status=1|exceeds grad_tol"):
        hl.fit_details(synth)

    # Case 2: status=1 rejected independently even when already at a stationary rotation (|g| << grad_tol)
    from scipy.optimize import OptimizeResult

    monkeypatch.setattr(hl, "_initial_candidates", lambda *args: [true_fit.rotation.as_matrix()])

    def fake_maxiter(*args, **kwargs):
        return OptimizeResult(
            x=np.zeros(3),
            fun=0.0,
            jac=np.zeros(3),
            nit=200,
            status=1,
            success=False,
            message="Maximum number of iterations has been exceeded.",
        )

    monkeypatch.setattr(hl, "minimize", fake_maxiter)
    with pytest.raises(hl.OptimizationError, match="status=1") as exc_info:
        hl.fit_details(rows)
    assert isinstance(exc_info.value, RuntimeError)


def test_nonfinite_optimizer_output_raises_optimization_error(monkeypatch):
    from scipy.optimize import OptimizeResult

    rows = hl.load()["C23o"]

    def fake_nan(*args, **kwargs):
        return OptimizeResult(
            x=np.array([math.nan, 0.0, 0.0]),
            fun=math.nan,
            jac=np.full(3, math.nan),
            nit=1,
            status=3,
            success=False,
            message="NaN result encountered.",
        )

    monkeypatch.setattr(hl, "minimize", fake_nan)
    with pytest.raises(hl.OptimizationError, match="non-finite"):
        hl.fit_details(rows)


def test_final_gradient_check_rejects_nonstationary_even_for_status_0_or_2(monkeypatch):
    from scipy.optimize import OptimizeResult

    rows = hl.load()["C23o"]
    # Perturb away from optimum by 1 deg so gradient is clearly non-zero
    off_mat = (hl.euler_to_rotation(0.0, 0.0, 1.0) * hl.fit_details(rows).rotation).as_matrix()
    monkeypatch.setattr(hl, "_initial_candidates", lambda *args: [off_mat])

    for status, success, msg in (
        (0, True, "Optimization terminated successfully."),
        (2, False, "Desired error not necessarily achieved due to precision loss."),
    ):
        def fake_stalled(*args, _status=status, _success=success, _msg=msg, **kwargs):
            return OptimizeResult(
                x=np.zeros(3),
                fun=1.0,
                jac=np.zeros(3),
                nit=0,
                status=_status,
                success=_success,
                message=_msg,
            )

        monkeypatch.setattr(hl, "minimize", fake_stalled)
        with pytest.raises(hl.OptimizationError, match="final normalized gradient"):
            hl.fit_details(rows)


def test_multistart_harmless_failed_decoy_vs_deeper_unconverged_basin(monkeypatch):
    rows = hl.load()["C23o"]
    base = hl.fit_details(rows)
    good_mat = base.rotation.as_matrix()
    bad_mat = (hl.euler_to_rotation(0.0, 0.0, 30.0) * base.rotation).as_matrix()

    # Case 1: decoy start fails at higher loss while primary start converges cleanly -> succeeds
    monkeypatch.setattr(hl, "_initial_candidates", lambda *args: [good_mat, bad_mat])
    orig_opt = hl._optimize_from

    def opt_one_bad_decoy(xyz, w2, is_f1, seg_indices, a_start, **kwargs):
        if np.allclose(a_start, bad_mat):
            return hl._TrialResult(
                rotation=Rotation.from_matrix(bad_mat),
                matrix=bad_mat,
                loss_norm=1e3,
                grad_norm_normalized=1.0,
                status=1,
                message="Maximum number of iterations has been exceeded.",
                nit=200,
                converged=False,
                failure_reason="optimizer did not terminate cleanly (status=1)",
            )
        return orig_opt(xyz, w2, is_f1, seg_indices, a_start, **kwargs)

    monkeypatch.setattr(hl, "_optimize_from", opt_one_bad_decoy)
    res = hl.fit_details(rows)
    assert res.n_starts == 2
    assert res.n_converged_starts == 1
    assert res.loss == pytest.approx(base.loss, rel=1e-12)

    # Case 2: unconverged start reaches strictly lower loss than best converged start -> OptimizationError
    def opt_deeper_failed(xyz, w2, is_f1, seg_indices, a_start, **kwargs):
        if np.allclose(a_start, bad_mat):
            return hl._TrialResult(
                rotation=Rotation.from_matrix(bad_mat),
                matrix=bad_mat,
                loss_norm=1e-12,
                grad_norm_normalized=1e-2,
                status=1,
                message="Maximum number of iterations has been exceeded.",
                nit=200,
                converged=False,
                failure_reason="optimizer did not terminate cleanly (status=1)",
            )
        return orig_opt(xyz, w2, is_f1, seg_indices, a_start, **kwargs)

    monkeypatch.setattr(hl, "_optimize_from", opt_deeper_failed)
    with pytest.raises(hl.OptimizationError, match="unconverged start achieved lower"):
        hl.fit_details(rows)


def test_multiple_sections_on_one_great_circle_have_no_along_strike_constraint():
    rows = np.array([[flank, section, 0., lon + offset, 1.]
                     for section, lon in enumerate((12., 37., 69.), 1)
                     for flank in (1, 2) for offset in (-1., 0., 1.)])
    with pytest.raises(hl.SingularInformationError):
        hl.fit_details(rows)


def test_identifiability_and_local_minima_separated_from_optimizer_checks():
    rot_true = hl.euler_to_rotation(10.0, -40.0, 3.0)

    # 1. Rank-deficient 1-segment geometry: optimizer converges cleanly, then H11.2 fails with SingularInformationError
    one_seg = _parallel_weak_picks(rot_true, n_segs=1, seg_len_deg=1.0, spread_lon_deg=0.0, noise_km=2.0, seed=4)
    with pytest.raises(hl.SingularInformationError, match="singular information matrix") as exc_info:
        hl.fit_details(one_seg)
    assert isinstance(exc_info.value, ValueError)
    assert not isinstance(exc_info.value, hl.OptimizationError)

    # 2. Degenerate segment (coincident picks -> no unique great circle): raises ValueError, not OptimizationError
    degen = one_seg.copy()
    degen[:, 2] = -35.0
    degen[:, 3] = 55.0
    with pytest.raises(ValueError, match="degenerate segment") as exc_info2:
        hl.fit_details(degen)
    assert not isinstance(exc_info2.value, hl.OptimizationError)

    # 3. Weakly identifiable but non-singular geometry: fit_details succeeds and reports high h112_cond
    weak = _parallel_weak_picks(rot_true, n_segs=3, seg_len_deg=0.8, spread_lon_deg=2.0, noise_km=2.0, seed=2)
    res_weak = hl.fit_details(weak)
    assert res_weak.optimizer_status in (0, 2)
    assert res_weak.grad_norm_normalized <= hl.DEFAULT_GRAD_TOL
    assert res_weak.h112_cond > 1e3
    assert np.all(np.isfinite(res_weak.cov_left))

    # 4. Competing local minima on C23o subset: optimizer checks pass, local-minima diagnostics expose both basins
    c23o = hl.load()["C23o"]
    sub = c23o[~np.isin(c23o[:, 1], [1.0, 3.0, 5.0])]
    res_sub = hl.fit_details(sub)
    assert res_sub.optimizer_status in (0, 2)
    assert res_sub.grad_norm_normalized <= hl.DEFAULT_GRAD_TOL
    assert res_sub.n_starts == 7
    assert res_sub.n_converged_starts == 7
    assert res_sub.n_distinct_minima == 2
    assert res_sub.loss == pytest.approx(38.55, abs=1e-5)
    assert res_sub.second_best_loss == pytest.approx(43.477, abs=1e-2)
    assert res_sub.centroid_gap_deg < 1.0
