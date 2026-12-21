# Can an arbitrary longitude change a latitude forecast?

## Decision and test design

The benchmark proposed in `docs/research/openings.md` scores latitude to avoid uncertainties in absolute longitude. That protects the scoring target. The constant Euler velocity baseline still takes its velocity from a pair of full orientations. The first test asks whether that choice materially affects comparisons of forecast error. This is a methods pilot. Both reconstructions are proxies with shared observations (see `data/SOURCES.md`).

Use one marker fixed to plate 802 at present coordinates 80°S, 90°E, and the site's latitude in the same reconstruction as the target. The marker represents a point on East Antarctica. Its motion cannot stand in for a changing continental outline. Use a trailing 20 Myr window from 20 Myr **older** than each origin to the origin. Forecast 20, 40 and 80 Myr forward. Development origins are 300, 280, …, 160 Ma, retaining only targets at least 100 Ma old. Reserve all targets younger than 100 Ma for later checks; the source table and several rotation entries at young ages were inspected for provenance. No parameter tuning on that interval. The small sample and shared time windows preclude treating rows as independent. A plate circuit can use data from younger ages through interpolation or reconstruction choices. This experiment measures internal extrapolation only.

## Geometry derived for this test

Use active rotations on column vectors. Let `B` take a present-day plate vector to the older snapshot and `A` to the origin. For a unit vector `x` and unit north axis `z`, latitude at origin is `asin(x · p)` with `p = Aᵀ z`. The older pole is `q = Bᵀ z`. Premultiplying either orientation by an arbitrary longitude rotation about `z` leaves every site's latitude unchanged. Applying the same rotation at a given age to every plate also preserves their relative rotations at that age.

The full Euler baseline repeats `F = A Bᵀ`. After `n` steps the forecast latitude is `asin(z · Fⁿ A x)`. In plate coordinates this uses `Dⁿ p`, with `D = Aᵀ B` and `D q = p`. Change `B` to `Z(δ) B` and the new `D` becomes a rotation by δ around `p` times the previous `D`. Thus `D p` can lie anywhere on a circle centred on `p` with angular radius `θ = angle(q,p)`. If `β = angle(x,p)`, one-step latitude extrema in degrees are

```
maximum = 90 − |β − θ|
minimum = 90 − min(β + θ, 360 − β − θ).
```

These follow from the nearest and farthest distances to the circle, including pole crossings. The full circle expresses mathematical non-identifiability from two latitude snapshots. Extreme choices may violate mantle-motion or other physical constraints. Estimating a forecast interval would require additional information. A constant shift at both ages cancels; a changing longitude convention is what matters.

**A tighter check for small twists.** Let `δ` be the difference in longitude corrections between the two ages, in radians. For a single extrapolation step, the two predicted poles on this circle have chord separation `2 sin(θ) |sin(δ/2)|`. Their angular separation therefore equals `2 asin(sin(θ) |sin(δ/2)|)`. It bounds the absolute change in predicted latitude at *every* site, by the triangle inequality. For `n` steps the corresponding upper bound is the sum of these separations with `θ` replaced by `angle(p,Dʲ p)` for `j=1,…,n`, capped at π. To see this, compare the two forecasts at step `j`. Applying the twisted stage to both previous predictions preserves the previous separation. Changing one of those stages back to `D` adds at most the single rotation displacement of `Dʲ p` around `p`. The same bound applies to changes in absolute error for an unchanged target. This gives a way to rule out large effects for entire plates without selecting favourable markers.

## Comparisons specified before scoring

1. Hold origin latitude fixed. Repeat the full Euler stage in the supplied frame. As a third forecast, advance the apparent pole on the great circle from `q` to `p` by the same angular distance per step (the minimum-angle rotation sending `q` to `p`). This chooses zero additional twist as a convention. It is invariant to the longitude histories above and makes no assumption of a stationary mantle. Handle coincident poles as stationary; reject antipodes as ambiguous.
2. Recompute with smooth longitude drift of −0.25, −0.10, +0.10 and +0.25 degrees per Myr of increasing geological age. These are sensitivity scales chosen for the test, without assigned probabilities. Transform the full histories including the targets. Verify the target and great-circle predictions are invariant, the baseline follows the analytic one-step bounds, and all methods recover simple known rotations where appropriate.
3. For each model, horizon and drift, report mean absolute latitude error (degrees), paired differences and row counts. Retain per-origin errors. Flag a practically relevant effect for follow-up if changing the drift moves the full Euler mean absolute error by at least 1° versus zero drift, or reverses its ranking against a comparator by at least 0.5° on each side. Otherwise deprioritize this sensitivity at these scales. Report the entire grid. Check driver origins and physically supported drift ranges before making claims about Antarctica.

An observed change would show that part of the benchmark depends on inputs paleolatitudes cannot determine. It would say little about the best dynamics until tested against independent observations. Even if the effect is tiny, the test supplies a reproducible reference for later models. In particular the 0.25°/Myr scale should not be interpreted as an uncertainty estimate. [Müller et al., Fig. 4](https://doi.org/10.5194/se-13-1127-2022) discuss a similar number for net lithospheric rotation in a mantle model. A rotation applied about the geographic axis of a paleomagnetic frame has a different definition.
