# Does the faster ridge predict where opening persists?

**Development test.** Greenland is a known example of [loss of one spreading boundary](../research/fossil-ridges.md). I inspected the marine coordinates and survey coverage before choosing the sections. The following comparison precedes reading the GPS rates for this test. The broad modern outcome and [North America–Eurasia motion](../research/opening.md) are already known.

## Forecast

Predict the modern relative velocity component normal to the old fabric at a material point on each Greenland flank. Carry the direction and point with rigid Greenland. This allows a test of opening even after an axis becomes inactive or migrates. The component can change through rotation of the velocity vector alone. The test cannot date cessation or recover the distance travelled.

Use [Gaina et al. picks](../../data/SOURCES.md#greenland) from C21o to C20o (47.349–43.432 Ma on the [GTS12 scale](../../src/antarctic_drift/ridge.py)). Measure width on each plate separately. No distance across conjugate flanks, younger anomaly, ridge location today, plate circuit or assumed date of attachment enters a rate. Treat plate 3 as Greenland, 1 as North America and 2 as Eurasia by location and conjugate sections. Ignore codes outside 1–3. Drop exact repeats within each age and flank. For C20, C21 and the longer-window check C22 respectively:

- Labrador: sections 17, 25, 20. This is the short southern stretch with coverage on both flanks at all three ages.
- East: Greenland 59–62°N, 42.5–32°W; Eurasia 57.75–60°N, 25–16°W. The offset windows sample opposing sides of the oblique Reykjanes system, across parts of adjoining sections. Treating them as corresponding stretches is an approximation.

For each flank, centre each chron's unit vectors on its own mean. The direction with least pooled variance **in the tangent plane** at the young centroid estimates the normal to parallel stripes. Orient it outward from the former axis (northward on west Greenland, southward on Canada, westward on east Greenland and eastward on Eurasia). Project the difference of old and young means on that normal, scale by 6,371 km, sum the two signed widths and divide by elapsed Myr. This local approximation assumes approximately constant strike and rate along the sampled stretch. It neglects curvature and offsets between segments. Conditional on these choices the width is invariant to arbitrary later rigid displacement of either flank if the outward sign travels with it. This matters because the two boundaries have very different subsequent displacements.

**Rules.** Continue both rates at full, half or zero speed. The competition rule halves the slower rate and continues the faster (ties both full). Compare with halving any rate below 15 mm/yr based solely on that boundary. This round number is exploratory; also show all thresholds giving the same predictions as competition. With only two distinct rates there is always such an interval. A tie with the fixed threshold fails the test of added information.

**Decision.** Require strictly lower mean absolute error across the two boundaries than every comparator, retaining the advantage with GPS perturbations of up to 2 mm/yr per site, alternative markers, C22o–C20o rates, CK95 ages and removal of each shared survey tag. Unresolvable fits count as failures of robustness. Also report each boundary separately. A win could justify further testing only. Both scores share Greenland and there is just one reorganisation.

## Resolution checks

Estimate one angular velocity per plate by unweighted least squares on horizontal bedrock station velocities (see [site assessment](../research/greenland-gps.md)). Project the relative field at the C20 Greenland centroid on its outward normal. Shift the marker to the two ends of the sampled C20 Greenland line, projecting the normal into each tangent plane. Compute the maximum change of each projected rate for unit horizontal disturbances by summing the Euclidean norms of the site coefficients. This allows coherent errors, including ice loading. The 2 mm/yr stress is an assumption; larger systematic errors remain possible. Use the separate rate ranges conservatively when comparing scores.

Report nominal width uncertainty from independent catalogue position errors projected onto fixed normals, and refit after deleting survey tags. A flank needs at least two distinct points at each age for a fit. An unstable normal after survey deletion can invalidate a result even with apparently small position errors. These checks cannot rule out bias from correlated interpretations, misidentified anomalies, along-strike variation or use of younger information in constructing the archive.
