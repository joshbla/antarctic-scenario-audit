from antarctic_drift.jan_mayen import comparison


def test_same_host_can_hide_differential_motion():
    rows = list(comparison())
    assert [(age, j, g) for age, j, _, g, *_ in rows] == [
        (40, 102, 102), (35, 102, 102), (30, 101, 101), (25, 101, 101), (20, 301, 101)]
    assert 171 < rows[0][2] < 173
    assert rows[0][-1] < 1e-4
    assert 46 < rows[1][-1] < 48
    assert 128 < rows[-1][-1] < 130
