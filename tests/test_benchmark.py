import numpy as np
from scipy.spatial.transform import Rotation

from antarctic_drift import benchmark as b


def test_temporal_and_geographic_training_cutoffs():
    # Only these dates and plates exist: accessing any other label fails.
    past = {t: {101: Rotation.identity(), 201: Rotation.from_rotvec([.06*(70-t), .01*(70-t), 0],
                                                                  degrees=True)} for t in (50, 70)}
    x = np.array([[.1, 0], [0, .04], [0, 0]])
    inputs = {(70, (201, 101)): x, (60, (201, 101)): x, (90, (802, 101)): x}
    np.testing.assert_allclose(b.fit(past, inputs, 50, 20), [.6, .6, .25])


def test_marker_error_and_forcing_invariance_under_frame_changes():
    pair = (802, 801)
    t = 20
    rates = np.array([.3, .2, -.1])
    motion = {k: {802: Rotation.from_rotvec(-k*rates, degrees=True), 801: Rotation.identity()}
              for k in (0, 20, 30)}
    force = {30: {802: np.zeros(3), 801: np.zeros(3)},
             20: {802: np.array([.1, 0, 0]), 801: np.array([0, .1, 0])}}
    for k, frame in zip(motion, Rotation.random(3, random_state=123)):
        motion[k] = {p: frame*r for p, r in motion[k].items()}
    x = b.features_at(motion, force, t, pair)
    np.testing.assert_allclose(x[:, 0], rates)
    expected = Rotation.from_rotvec(-t*rates, degrees=True).apply([.1, 0, 0]) - [0, .1, 0]
    np.testing.assert_allclose(x[:, 1], expected)
    error = b.score({(t, pair): np.array([rates, -rates])}, motion, 20)[t, pair]
    assert error[0] < 1e-8 and error[1] > 100
    del force[20][801]
    assert b.features_at(motion, force, t, pair) is None


def test_antarctic_proxy_sensitivity():
    rotations, forcing = b.history(*b.trenches.inputs(), 0)
    rates, weights = b.forecast(rotations, forcing, 50)
    assert np.all((weights >= 0) & (weights <= 1))
    scores = b.score(rates, rotations, 50)
    assert len(scores) == 252
    e = np.array([scores[t, (802, 801)] for t in range(50, 101, 10)])
    np.testing.assert_allclose(e.mean(axis=0), [1381.6, 1115.1, 1044.8, 1128.2, 1011.8], atol=.1)
    assert e[1:, 4].mean() > e[1:, 2].mean()
