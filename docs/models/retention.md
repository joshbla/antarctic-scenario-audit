# Which patches of a plate can a forecast keep?

The [position exclusion](footprint.md) holds only while specified disks of today's Antarctic and Australian plates stay rigidly attached to their interiors. This method states a retention rule that uses only the map at the forecast origin, then checks it against material tracked through the [Matthews reconstruction](../../data/SOURCES.md#reconstruction-proxies). Every age is development data. [Code](../../src/antarctic_drift/retention.py), [tests](../../tests/test_retention.py), [results](../research/retention.md).

## Rule

At origin, give each point of plate P an **effective inset** for horizon H:

`reach(p) = min over boundary samples b of [ distance(p, b) − H × max(0, closing(b, p)) ]`

Here closing(b, p) is the velocity of P relative to the neighbour across b, projected on the direction from p through b. The projection can pick up motion along the boundary, even at an opening ridge. This is a heuristic for exposure to convergence. A patch is **predicted to stay attached** for H if every one of its points has reach > t(H). The prediction is motion within a tolerance of P's rotation. The simpler `inset` variant uses distance to the boundary only.

The inputs are the boundary geometry, the plate on each side and the relative motion over the Myr before origin. Nothing after the origin enters the rule. In the archive, rotations at the origin can still interpolate between knots set with knowledge of younger motion.

**Transfer to Antarctica and Australia.** Require the same rule on the common outlines used by [the position test](footprint.md). A necessary condition for any retained concentric disk is that its centre passes. Reach cannot exceed the distance to the nearest boundary sample, which is at most the exact edge distance plus 5 km for a mesh of at most 10 km along the outline. This suffices to reject disks without constructing a present velocity field. It cannot certify retention.

**Budget comparison.** The [edge-loss proof](footprint.md#proof-of-a-position-bound) tolerates removing 113 km from each radius under otherwise rigid motion and an exact target. Compare historical losses to a nominal 93 km inset plus a 20 km displacement allowance. This is a diagnostic scale. Shrinking by 93 km need not guarantee reach of 93 km. Nor would small displacements alone prove that overlapping disks remain filled. That would require extra assumptions about continuous deformation and preservation of the surface.

## Historical test

**Panel.** At origins 80, 60, 40 and 20 Ma, with 50 Ma as an overlapping check, take every plate in a ridge pair entering the [past ridge inventory](cohorts.md): at least 500 km of substantial divergence, whether or not the ridge survives. Anchor is Africa (701). Sample 12,000 near-uniform points and keep those on panel plates at origin, about 11,500 per origin.

**Truth proxy.** Advect each point in 1 Myr steps, using the stage rotation of whichever plate contains it at the start of each step. Compare its position with rigid rotation by the origin plate at 5, 10, 15 and 20 Myr. A point is **lost** by H if this displacement exceeded the tolerance (20 km primary; 5 and 100 km sensitivity) at any checkpoint up to H, or if a needed rotation is missing. This counts subduction, transfer across a ridge jump, assignment to a new plate during breakup and plate-label disagreements alike. It also counts losses on plates whose ridge label persists.

**Boundaries.** Boundary samples come from resolved topological sections at up to 10 km spacing. Segments shared only by polygons with one plate ID are internal and skipped. Samples with no unique neighbour are charged distance only. Velocities come from the stage over origin+1 to origin. `PlatePartitioner` supplies one host per point even if several polygons overlap. An unassigned point drops out at origin and counts as lost during transport.

**Calibration and checks.** For each rule and horizon, find the smallest t on a 25 km grid for which pooled loss beyond t is zero, at most 1% and at most 5%. Repeat leaving out each main origin and score the held-out one, including 50 Ma. Report losses by inset band with the number of distinct (origin, plate) units, since points on one plate are not independent. Separately report loss beyond the footprint budget of t = 93 km at 20 km tolerance. List the deepest losses with their sequence of host plates for geological follow-up.

**Failure criterion, fixed after the first run.** The rule supports footprint retention at horizon H only if loss beyond the 93 km budget is zero for every held-out origin. Loss of a few per cent of points falls short, because a disk is lost if any part of it is lost.

## Limits

* The test uses one reconstruction. Topologies, rotations and plate labels share authors and younger information, so this is a proxy. Some losses come from labels that disagree with rotations rather than from geology (see [results](../research/retention.md)).
* The `reach` variant was added after the first run showed deep losses to subduction. It is a development choice, not a held-out discovery.
* Grid points are counted, not disks. One-step advection can briefly assign points near boundaries to a neighbour. The tolerance absorbs part of this.
* Geological checks on transfer and deformation are separate. The rule says nothing about breakup of a plate interior far from any boundary at origin.
