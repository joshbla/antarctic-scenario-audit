import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift.direction import T, TARGET, adjusted, stages, velocity
from antarctic_drift.opening import AU, geodesy


def test_minimum_distance_and_directed_velocity():
    # Independently differentiate the inverse relative rotation at today's point.
    forward = Rotation.from_rotvec(geodesy(AU)*1e-6, degrees=True)
    rate = (forward.inv().apply(AU.reference)-forward.apply(AU.reference))*6371/2e-6
    np.testing.assert_allclose(rate, TARGET, atol=1e-6)
    distances = {}
    for start, end, old, recent in stages():
        s = Rotation.from_matrix(recent @ old.T)
        nearest = adjusted(old, recent)
        v = velocity(nearest.as_rotvec())
        np.testing.assert_allclose(v/np.linalg.norm(v), T, atol=1e-12)
        delta = (nearest*s.inv()).magnitude()
        assert delta == pytest.approx(2*np.arcsin(s.as_quat(canonical=True)[:3] @ T))
        for changed, original in [(nearest.as_matrix().T @ recent, old),
                                  (nearest.as_matrix() @ old, recent)]:
            assert Rotation.from_matrix(changed @ original.T).magnitude() == pytest.approx(delta)
        distances[start, end] = np.degrees(delta)
    assert len(distances) == 11
    assert min(v for (a, b), v in distances.items() if b == 20.1) == pytest.approx(.57957, abs=1e-5)
    assert min(distances.values()) == pytest.approx(.06611, abs=1e-5)


def test_parallel_wrong_way_or_stationary_rejected():
    for vector in (-geodesy(AU), AU.reference, T):
        with pytest.raises(ValueError):
            adjusted(np.eye(3), Rotation.from_rotvec(vector).as_matrix())
