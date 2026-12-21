import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from antarctic_drift import attachment as a, balleny, footprint as f


@pytest.fixture(scope='module')
def inputs():
    _, _, ma, east, mb = f.closure.early_rotations('novon')
    return list(f.disks(f.plate_maps(), f.LOCAL + f.DISTANT)), (mb.T @ ma, mb.T @ east)


def test_mapped_boundaries_and_macquarie_evidence(inputs):
    disks, (fit, _) = inputs
    (muller, bird), _ = f.plate_maps()
    d = [f.pg.GeometryOnSphere.distance(p, bird, geometry_is_solid=False)
         for p in muller.get_points()]
    assert (len(d), sum(np.degrees(d) < .01)) == (433, 263)
    _, corridor, _ = balleny.inputs()
    picks = [f.s.unit_vector(*p) for p in corridor[corridor[:, 0] == 1, 2:4]]
    _, centre, _, radius = disks[9]
    assert len(picks) == 5
    assert sum(np.degrees(f.s.angle(centre, p)) < radius for p in picks) == 4
    pole = f.s.unit_vector(-54.57, 150.63)
    motion = Rotation.from_rotvec(5.28*pole, degrees=True)
    for row, km in [(1, 15), (10, 9)]:
        point = disks[row-1][1]
        assert round(f.s.angle(point, motion.apply(point))*6371) == km
    quake = f.s.unit_vector(-49.31, 161.35)
    assert [i for i, (_, p, _, r) in enumerate(disks, 1)
            if np.degrees(f.s.angle(p, quake)) < r] == [15, 16]
    pairs = a.comparisons(disks, *a.SCREENS['omit Macquarie'])
    assert 1.54 < f.exclusion(fit, pairs, per_degree=20) < 1.61


def test_local_disk_extents_and_losses(inputs):
    disks, (fit, _) = inputs
    pairs = a.comparisons(disks, a.CENTRAL, a.CENTRAL)
    assert len(pairs) == 64
    for x, y, r, s in pairs:
        for point, radius in [(x, r), (y, s)]:
            lat, lon = f.s.vector_to_latlon(point)
            span = np.degrees(np.arcsin(np.sin(np.radians(radius)) / np.cos(np.radians(lat))))
            assert 100 < lon-span < lon+span < 145
    bound = f.exclusion(fit, pairs, extent=20) * f.s.KM_PER_DEG
    assert 173 < bound < 174
    smaller = a.comparisons(disks, a.CENTRAL, a.CENTRAL, 90)
    assert len(smaller) == len(pairs)
    assert a.clearance(a.placement(fit, -12), smaller)*f.s.KM_PER_DEG > 1


def test_australian_centres_fail_zero_loss_threshold(inputs):
    disks, _ = inputs
    _, australia = f.plate_maps()
    deepest = max(f.depth(b, australia) for _, b, _, _ in disks) * f.s.KM_PER_DEG
    assert 897 < deepest < 899
    assert deepest + 5 < 1350  # 10 km sampling; smallest leave-one-out threshold.


@pytest.mark.parametrize('name,spin,shift', [
    ('omit West Antarctica', 90, 0), ('omit southeast Australia', 50, 0),
    ('central', -30, 0), ('central', -12, 1.8),
])
def test_positions_that_avoid_every_remaining_disk(inputs, name, spin, shift):
    disks, fits = inputs
    ant, aus = a.SCREENS[name]
    for fit in fits:
        r = a.placement(fit, spin, shift)
        target, actual = fit @ f.s.ANT, r @ f.s.ANT
        assert np.degrees(f.s.angle(target, actual)) == pytest.approx(shift, abs=1e-10)
        # Undo the tilt with the unique shortest alignment, then measure spin.
        align, _ = Rotation.align_vectors(target, actual)
        residual = Rotation.from_matrix(fit.T @ align.as_matrix() @ r)
        np.testing.assert_allclose(residual.as_rotvec(degrees=True), spin*f.s.ANT, atol=1e-10)
        for i in ant:
            x, _, ra, _ = disks[i-1]
            assert (r @ x) @ f.s.AUS < np.cos(np.radians(ra))
            for j in aus:
                _, y, _, rb = disks[j-1]
                assert actual @ y < np.cos(np.radians(rb))
                assert (r @ x) @ y < np.cos(np.radians(ra + rb))
