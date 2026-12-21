# Can a recent spreading stage predict the next few million years?

Development protocol fixed before scoring. The [archive](../../data/SOURCES.md) and the published motion changes are already known. A pass warrants replication on a different series. No young paleomagnetic latitudes enter this test.

## Information at issue

Use the two most recent available chron fits (older, issue) from Cande and Patriat Table 2. Each uses its own picks, on both flanks, with no interpolation. Express motion as Africa relative to Antarctica. Assume rigid flanks: present coordinates on each can be treated as material labels. Never use the known identity at present to estimate a rate. Deformation since issue, retrospective chron assignments, navigation errors, fracture-zone mapping and shared ship tracks can still affect the estimates. No cruise identifiers covering all picks are available here.

Primary: omit C26y as an input (a fracture-zone comment says `anom24o`, and the two apparent magnetic segments alone don't identify three parameters reliably); omit the three repeated western sections at **both** C24o and C23o (comments refer to 24y); omit any segment without both flanks. Keep C26y as a magnetic target. Compare every later chron 3–20 Myr from issue, inclusive, using Table 1 GTS12 ages. Hold pairs fixed when changing timescales. Use C32Ay for the archived C32y, since Table 2 identifies the rotation by its pole, angle and point count. Recheck with the other age.

## Forecast rules

For finite rotations O and I and separation d Myr let z = log(I O⁻¹) be the principal rotation vector. At lead h, predict exp(h z/d) I for constant velocity. Also show holding I fixed. For uncertainty shrinkage, approximate small independent left rotation errors by the scaled fit covariances A and B for O and I. Take an isotropic zero-mean velocity prior with component SD 0.2°/Myr (about 22 mm/yr at right angles; round scale comparable to Table 2 angles divided by ages). With S = (0.2 π d/180)² Id and u = (S+A+B)⁻¹ z, predict

    exp(t S u/d) exp(−B u) I.

This is a local Gaussian approximation: the observed displacement includes issue error, so the expected issue correction is −B u. It neglects rotation Jacobians and treats the prior stage as constant. Use t = h for persistence and t = 20(1−exp(−h/20)) for exponential velocity decay beginning at issue. Twenty Myr specifies a sizable slowdown over the test interval; it is a hypothesis, with no estimated time constant. Also apply the same decay to the raw velocity to isolate interaction with shrinkage.

## Score and decision

Primary targets are the younger magnetic anomaly sections only (classification from pick comments, position, orientation and assigned errors; see code). Remove any section containing an exact input location on that flank. Evaluate the Hellinger sum on the forecast, refitting only great-circle normals. Divide by N−2s for N points and s sections. This scored residual includes target noise: a target rotation refit can be underidentified, and subtracting a common reference has no effect on paired differences. Average over targets within issue then equally over issues. Do not treat overlapping leads or stages as independent. Report paired issue wins, the range of mean differences after deleting each chron everywhere it appears in a triple, and 3–<10 vs 10–20 Myr leads.

Advance decay only if it beats both unadjusted and uncertainty-adjusted persistence in mean score, beats adjusted persistence at a strict majority of issues, and maintains the mean advantage over adjusted persistence for every chron deletion, both lead bands, both geographic subsets and alternate ages. Require analogous checks against raw persistence to advance shrinkage alone. Also check that the contender beats holding still. No tuning after inspection. A failed check leaves the proposed improvement unestablished.

Sensitivity: split targets by section mean longitude at 45°E (geographic diagnostic for mixed blocks, not a plate boundary); remove sections within 10 km of a same-flank input; include fracture-zone targets after overlap filtering; use all eligible archived inputs; use GTS04, CK95 and the C32 label alternative. Separate forecasts crossing published changes (C33y, C32Ay, C31y, C24o; issue included, target excluded). A short section's best-fitting normal can turn to accommodate large forecast errors. Check physical distance by comparing predicted and target-fit rotations on African magnetic points in km (secondary, depends on target fracture zones, skip targets without the primary input fit). These checks cannot establish independence or absolute Antarctic motion.
