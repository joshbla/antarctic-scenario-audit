# Does changing the clock rescue continued motion?

## Design

The [map positions](../research/scenarios.md) and [GPS rates](../research/opening.md) are already exposed. The published geological estimates were fixed independently of this project. No new Earth observations enter either comparison.

**Original files.** Follow-up after locating the archive and seeing its first stages. Test the literal interpretation of present motion in Davies §3 against the same ten GPS sites. Require the predicted opening rate to miss in the same direction by over 10 mm/yr at every pair for a strong discrepancy. Compare the published NUVEL-1A velocities on those pairs and report the relative Antarctic position error against both continuations at +1 and +20. The threshold comes from the exploratory [opening comparison](../research/opening.md). This is a consistency check on a starting condition. Station records and the choice of baseline preclude a prospective GPS trial.

**Maps.** Continue the [Schellart source model](../research/tidal-sources.md#which-present-velocities), NUVEL-1A, for 20 Myr. Compare with ITRF2014-PMM. Score angular error in the **position** of 80°S 90°E in Australian coordinates and in the full relative rotation, using both resolved maps and the east refits. Also search the entire 0–25 Myr interval to see if the geometry alone implies a change of course. Only +20 corresponds to the published grid label. A mismatch requires a positive residual after 1° per fitted continent, input error and finite rotation composition. Report where this fails. Treat an assumed velocity rule as conditional unless the original construction can be verified.

**Input stress test.** Take the rounded DeMets et al. Table 2 AU–AN vector. Vary its pole by up to 3° in any direction and its rate by 0.03°/Myr. These round up twice the longer 1.3° ellipse axis and twice the 0.01°/Myr rate error plus 0.7% dating error and half a last digit in rate. Apply the same perturbations to the modern comparator for sensitivity. Also allow independent constant rotations in a common frame with Antarctic angular speed up to 1°/Myr (20° by +20). This is an explicit assumption. Check against the fitted Antarctic rotation and report the effect of varying the allowance. These ranges have no assigned coverage probability.

**GPS.** Compare the NUVEL-1 and NUVEL-1A published relative rates at the [same station locations](../research/opening.md#how-fast-are-the-gps-stations-separating-now). Score median absolute opening rate error against the previously tested 38.1–20.1 Ma continuation. Check deleting one site at a time and restricting to records starting after both papers. Require a reduction throughout for a descriptive advantage. Since the old models describe current velocities, this tests the initial rate only. No forward skill at geological horizons follows.

## Bounds for separate rotations

Angles in the derivation are in radians. Let A and B rotate Antarctica and Australia from identity in the same frame. Let a denote the Antarctic point. Its position in Australian coordinates is Q⁻¹a, where Q = A⁻¹B. In [clock.py](../../src/antarctic_drift/clock.py) the nominal prediction is the rotation with vector tω. A second interpretation holds both absolute angular velocities fixed. Their difference w is within pole angle P and rate error E of ω, and the Antarctic angular speed is at most S. In this case Q has instantaneous spatial angular velocity A⁻¹w, by differentiating the product. Both conventions agree at time zero. A subsequent common rotation of the output map cancels.

**Direction.** Write r = |ω|. The triangle inequality bounds the velocity difference from ω by

`|A⁻¹w − ω| ≤ |w − ω| + |A⁻¹ω − ω| ≤ sqrt(E² + 4r(r+E) sin²(P/2)) + rSt`.

Integrate from zero to t. This bounds the relative rotation error and hence the marker error (apply the [rotation metric](turns.md#calculation) in a frame undoing the nominal rotation). Subtract that bound and the combined map allowance from each nominal gap. The result works even when the map lies behind the present point.

**Distance.** For a map near the predicted path, a large directional allowance needlessly reduces the inferred minimum travel. Instead project the relative quaternion velocity onto one fixed direction. Let u be the unit vector along the projection of ω onto the plane perpendicular to a. The angle from ω to u is δ. Write the continuous unit quaternion q for Q starting at identity, scalar first. Then

`q′ = (0, A⁻¹w) q / 2`.

Right multiplication by q moves any unit quaternion through the same spherical angle as it moves the identity (left multiplication by that unit quaternion is an isometry). That angle is at most `(r+E)t/2` by path length. Thus q′ is within `δ + P + [S + (r+E)/2]t` of (0,u). While this sum stays below π/2, the component of q′ along (0,u) is at least (r−E)/2 times the cosine of this sum. Integrate that lower bound; the code uses the mean cosine over the interval. This bounds the component of q along (0,u) from below since its initial value is zero.

The norm of the vector part of q perpendicular to a equals the sine of half the angular distance from a to Q⁻¹a, by the axis–angle formula. It is at least the component just bounded. Twice the arcsine therefore gives a lower bound on that **endpoint displacement**. Subtract the map displacement and combined map allowance. The resulting position error also bounds the full rotation error from below. Use the larger of the two lower bounds.

**Timing.** Evaluate at 0.01 Myr intervals. Between samples every allowed trajectory moves at most (r+E) × 0.005 radians from its nearest sample. Subtract this amount from the smallest sampled lower bound for a continuous bound. A negative bound gives no answer. To demonstrate compatibility explicitly, a nominal rotation within 2° of the fit can split the discrepancy equally between the two continents: apply half the relative correction on the right of the Antarctic rotation (inverted) and the corresponding conjugate half on the Australian side. This uses independent rotation allowances and does not guarantee that the altered rotations still fit the coastlines.
