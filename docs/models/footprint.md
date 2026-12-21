# Which Antarctic positions would put two plates in the same place?

**Question.** Can a rigid East Antarctic interior reach the [Novopangea +20 Myr position](../research/scenarios.md) relative to Australia by turning the plate differently? The [earlier calculation](closure.md) found overlap for one orientation. Here the forecast supplies just a point in Australian coordinates. Present plate outlines provide the constraint. The calculation uses no historical maximum speed, direction of spreading or chronology between endpoints.

**Test.** Use the existing marker at 80°S 90°E. Assume specified patches of today's plates stay at the surface and follow the rotations of their respective interiors. Require positive overlap at *every* spin around the forecast point, including between sampled spins. Check the earlier stress case of 2° total location error and separately allow material near plate edges to move independently. Failure to cover any spin leaves the test inconclusive. Use today's position and the Pangea Ultima +20 position as controls. Both scenarios and the earlier overlap were known during development.

## What has to stay rigid?

The 17 pairs in [footprint.py](../../src/antarctic_drift/footprint.py) give disk centres in today's coordinates. A disk's radius is the smaller distance to its plate edge in two models, capped at 8°. Check that each centre lies inside both polygons. Use open disks on a sphere of radius 6,371 km. These are the zero-age [Müller polygons](closure.md) and the [Bird outlines](../../data/SOURCES.md#plate-footprints). Taking the intersection avoids relying on material that only one assigns to the plate. Allow all other material to change motion. Each plate uses one rigid rotation for its marker and all its retained disks.

Selection was exploratory. Search pairs of grid points inside the common outlines, refining to quarter degrees near the Southeast Indian Ridge. A pair covers an interval of spins by the cosine rule below. Starting near zero, repeatedly select a pair extending coverage as far forward as possible, then close the remaining gap across zero with additional pairs. The fixed list suffices to reproduce the proof. There is no claim of optimality. The ten local pairs also give a separate result for a restricted interval of spins. This extra check reduces dependence on the opposite side of Antarctica.

## Proof of a position bound

Write A and B for the [fitted rotations](scenarios.md) of Antarctica and Australia. Set R = BᵀA, x = Antarctic marker and y = Rx. A common rotation of the globe cancels. Every rotation sending x to y is R S(θ), where S is a spin around x: applying Rᵀ last would fix x. No choice of longitude at the pole is needed.

For one pair with centres a,b and radii r,s define its overlap margin in degrees:

`m(θ) = r + s − distance(R S(θ) a, b)`.

A positive margin means overlap. At each θ take the **largest** pair margin, then take the **smallest** of those values over spins. The responsible pair can change with θ. Each centre travels at most the change in spin, so the largest margin changes by at most that much too. Subtract half the 0.01° step from the sampled minimum to get a continuous lower bound L. Report zero if negative.

Now suppose some other rotation sends x to a point z at distance δ from y. Compose it on the left with a shortest rotation sending z to y. This gives one of the spins just tested. Undoing the alignment moves every Antarctic centre by at most δ. Thus if **δ < L**, at least one pair still overlaps. This excludes an entire neighbourhood around the target, even for an arbitrary final orientation. For the local check only, require the spin after alignment to lie within ±30° of the fit. This convention does not bound the angle of the physical rotation itself.

**Edge loss and area.** Reducing every radius by t leaves an overlap if every radius exceeds t and δ + 2t < L. Every point left in a reduced disk lies more than t inside both models' boundaries. A point shared by two reduced disks also centres an open disk of radius t in the original overlap. Its area is `2π × 6371² × (1 − cos(t))` km² with t converted to radians. At least this much original surface area, summed over the two plates, must depart from the proposed rigid placements: each location has two distinct preimages under the rotations, and at most one can remain there. Rotation preserves area. This argument assumes distinct surface parcels and measurable areas. It gives no minimum amount of subduction or strain.

**Check without sampling spins.** For each pair let u,v be the distances of Ra,b from y and α the signed angle from Ra to b around y. Then the cosine of centre separation is `cos u cos v + sin u sin v cos(θ − α)`. Solve for the open interval where separation is below r + s − 2.04°. The [tests](../../tests/test_footprint.py) merge these intervals, verifying strict coverage of a full turn for both Antarctic fits. They also check a change of reference spin and loss of the outer 1.02° on each disk. [Results](../research/footprint.md).
