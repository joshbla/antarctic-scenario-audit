# Can volcanic chains predict the motion of East Antarctica?

Protocol fixed before scoring. Age coverage, methods, source labels, some coordinate formulas and published track results were visible in design. The holdout is temporal within a published compilation. This is a conditional proxy test.

## Observations and division

Use Hawaii and Louisville HK19 in the [Rice archive](../../data/SOURCES.md) throughout. Include good (`g`) rows with an explicit argon method, age and positive reported 2σ. Use one observation per listed volcano. Rurutu lacks dates between 11 and 45 Ma, so it cannot supply a third independent training track for the final comparison. Include its older dates in a development sensitivity fit only. Use neither fitted bends, present hotspot locations, plate absolute rotations nor any paleomagnetic targets.

| Comparison | Origin (Ma) | Training ages (Ma) | Scored ages (Ma) |
|---|---:|---:|---:|
| Development | 40.1 | 40.13–71.1 | 20.1–40.1 |
| Held out | 20.1 | 20.1–40.1 | 0–20.1 |

Require each whole reported age interval within one window, excluding any that touch the origin. The final training data double as development targets. Keep all choices fixed through the second comparison. The two origins share data and geological assumptions. The 40.13 cut avoids interpolating the West–East Antarctic rotation across the development origin; for the last 26.55 Myr the model assumes they are locked. The 20.1 and 40.1 cuts are Pacific rotation knots. This guards against direct interpolation leakage, subject to the lineage of the fitted rotations.

## Forecast and score

Transfer a volcano at its reported age t from Pacific coordinates to East Antarctic body coordinates using only the relative links 901→804→802 in Matthews. Use spherical linear interpolation of rotations on each edge. At a target age this transfer is part of measuring the outcome; the forecast never gets the younger Pacific motion. Equivalently one could undo the transfer on the forecast and measure the same distance on the Pacific plate. The exercise assumes the volcanic sites have remained on rigid 901 since formation.

For a fixed mantle source, the body coordinate q(t) obeys q(t) = exp((t−origin)ω) p, where p is the source direction at the origin and ω the forward angular velocity of East Antarctica in radians/Myr. Estimate one shared ω and separate p for each track by minimizing squared chord distances, averaging within each track then equally over tracks. For each trial ω, undo the rotation of the training observations and normalize each track's mean vector to obtain p. Optimize from zero. Predict each younger point with the same p and multiplier on ω:

- 0 (stop at origin), 1 (persist), ½ (primary candidate). Half speed represents equal prior weight on real persistence and a spurious velocity from past source drift or measurement noise. It is a midpoint forecast without a fitted probability. Also compare the mean direction of each training track, a stationary fit from scratch.

Report RMS great-circle error (km, radius 6371), weighting chains equally after averaging squares within each. Break down by chain and by leads ≤10 and >10 Myr. A half-speed win requires beating both stop and persistence in the held-out aggregate and on both chains. A reversal within a lead band precludes a claim for that horizon. Require comparison with the stationary fit and agreement across sensitivities before interpreting a win. No site-level significance test: even complete numerical success would need independent replication.

Stress tests: remove K/Ar, move dates together to either reported limit (holding membership fixed), shift all assigned event ages ±1 Myr where possible within each window, and suppress the entire West–East link as a diagnostic of its leverage. For post-origin plume drift rotate all predicted sources together about the fitted velocity axis in either direction at maximum surface speeds 5 and 10 mm/yr. This tests a particularly confounded direction; those scenarios are assumptions. Report the fitted speed at the project marker (80°S, 90°E) and the coherent drift needed to mimic the entire fitted rotation. A coherent rotation of all sources and the plate is unobservable even with perfect dates. No latitude or absolute mantle speed can be identified without an external restriction on that rotation.
