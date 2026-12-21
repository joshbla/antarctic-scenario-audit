# Can both plates retain today's seafloor?

This is an exploratory consistency check on [two scenario maps](../research/scenarios.md). The change in interior marker separation and coast gap was already known. The initial question was whether all sampled facing shores approach in Novopangea and separate in Pangea Ultima. One counterexample in either map breaks that sign test. An inference about trench formation from the sign alone would be unsafe: tangential translation can shorten oblique lines, and even genuine compression could be distributed. The plate overlap test below was added after measuring the shores.

## Distance observations

Use the [existing outline fits](scenarios.md) at +20 Myr. For each Australian coastline sample south of 31°S and between 114 and 147°E find the closest Antarctic sample today. Follow those same points with the two fitted rotations. Give samples equal weight; nearby points are correlated. Separately follow the two shores on the present great circle connecting the interior markers. Among coast samples within 0.3° of its plane and less than one arc length from both markers, choose each shore's closest sample to the opposite marker. This approximates the crossings. For small relative rotations, along-arc separation changes agree to first order on a single great circle (the component of angular velocity normal to its plane). Finite changes can differ.

As in [the earlier scenario comparison](../research/scenarios.md), continue the ITRF2014-PMM relative angular velocity for a specified number of Myr. Subtract each pair's scenario separation at +20 from the separation after that continuation. Divide by remaining time to get the required average rate of decrease. This measures point separations. The amount of lithosphere consumed cannot be read directly from it.

## A sufficient condition for overlap

Null: both present plates retain their full, rigid surface footprints through +20, moving with the fitted continents. New material may be added. Reject if a disk with positive radius lies inside both projected plates. For sensitivity to errors up to 1° in the final position of each disk centre, require radius >1°. These are assumed angular errors, without statistical coverage. No overlap found on a grid leaves the null unresolved.

Resolve [Müller plate polygons](../../data/SOURCES.md#subduction-initiation) at zero. Hold plate 802 fixed. If the fitted rotations are A for Antarctica and B for Australia, Australia's relative rotation is Q = AᵀB. Search points x on a 0.25° grid in [64°S, 35°S) northwards and [114°E, 147°E) eastwards in Antarctic coordinates. Keep x inside 802 with Qᵀx inside 801. The smaller of the two original distances to the respective polygon boundaries is an achievable common disk radius (use open disks). Take the largest found. Grid resolution limits the search, but each disk uses distances to full spherical polygons. A common rotation of the maps cancels.

Proof: rotations preserve great-circle distance. The two disks would have identical centres at +20, so their interiors would coincide. Even after angular errors that move their centres apart by less than twice the radius, some overlap remains. Under the stated null every original surface element must still have a unique location at the surface. Overlap contradicts that condition. Failure of rigidity, reassignment to another plate or loss of material from the surface can each break the argument. A new ridge alone only adds material.

Repeat using the eastern Antarctic outline to refine the rotation. Check identity rotation, coincident centres under the full fit and a sampled interior ring in [tests](../../tests/test_closure.py). [Code](../../src/antarctic_drift/closure.py) and [results](../research/closure.md).
