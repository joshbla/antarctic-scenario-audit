# A midcourse test for Novopangea

**Conditional finding.** For the +20 Myr Novopangea tidal map to hold, a point in East Antarctica must already be **at least 220 km** from an extrapolation of present relative motion by +10 Myr, in Australian coordinates, **if** the change between successive 10 Myr rotations stays within the largest sampled for seven continents in Matthews and Merdith over the last 100 Myr. This allows motion to start changing today, 1° of error per continent in the map rotations and any first rotation below 90°. Pangea Ultima allows the full first 10 Myr of continued motion under the same test.

**Forecast decision.** The [follow-up test](turn-scale.md) found larger changes in a different reconstruction and showed that dated rotations alone cannot guarantee any minimum departure. Use this result only to describe scenarios with an explicit change limit.

**Main limitation.** A reconstruction can smooth away short-lived changes. The historical maximum is a comparison value, with no assurance that future motion will respect it. Raising the allowed change from 9.26° to 13.39° permits an exact match to the extrapolated midpoint position within the map allowance. The map calendar also matters. This test constrains how to implement the scenario. It gives no absolute latitude, probability or demonstrated forecast improvement.

## Why the first 10 million years matter

**Calculation.** Use the [same maps and geodesy](scenarios.md) and track 80°S 90°E on a rigid East Antarctic plate. The calculation compares full relative rotations, including their axes. A change of 10° means that the second rotation puts some point on the globe 10° from where repeating the first rotation would put it. The Antarctic marker can move less. [Method and proof](../models/turns.md) · [code](../../src/antarctic_drift/turns.py) · [reproduction](../../README.md#reproduce-the-rotation-tests).

First **hold present motion for 10 Myr**. How much more rotation is needed in the final 10 Myr? How far is it from repeating the first stage?

| Map | Required second rotation | Change between rotations | Marker discrepancy at +20 vs continued motion |
|---|---:|---:|---:|
| Novopangea | 14.16° | 18.28° | 15.52° |
| Pangea Ultima | 2.79° | 4.58° | 4.45° |

In Novopangea, the required amount of rotation alone falls within the historical comparison (largest 10 Myr rotation 14.44°). The **change** is nearly twice the largest historical value. Even giving the map 2° of leeway, a second stage within 9.26° of the first would leave the Antarctic point at least **473 km** from its required position: (15.519 − 2 − 9.262)° on a 6,371 km sphere. Refitting eastern Antarctica gives 482 km. This differs from the earlier [9.9 cm/year marker separation condition](scenarios.md), which uses only one distance between two points.

Now **free the first rotation**. This follow-up uses the fact that repeating any feasible first rotation must almost reach the map. Taking the principal square root of the map rotation gives a reference midpoint. All feasible midpoints are within 5.662° of that reference under the stated assumptions. The extrapolated geodetic marker lies 7.692° away. The resulting minimum departure is 225.8 km (229.9 km for the eastern refit). This holds even if the motion varies continuously within each interval. Under a relaxed cap the [explicit construction](../models/turns.md#follow-up-allow-motion-to-change-immediately) needs at most 2 × 7.692° − 2° to preserve the midpoint marker. That construction changes the full plate rotation.

**Sensitivity to modern motion.** The [ten GPS sites](slabs.md) give 223.4 km, or 222.1–224.9 km omitting one site at a time. This checks the choice of geodetic baseline. Measurements may overlap with those behind the plate model. With the [station data](../../data/SOURCES.md#station-velocities), reproduce as follows:

```python
import numpy as np
from scipy.spatial.transform import Rotation
from antarctic_drift.turns import early_rotations, root_radius, angle, s
from antarctic_drift.adare import gps_spins, sites, AUSTRALIAN

_, _, ma, _, mb = early_rotations('novon')
target = Rotation.from_matrix(ma.T @ mb)
center = (target**.5).inv().apply(s.ANT)
radius = root_radius(target, 9.262108+2)
points = Rotation.from_rotvec(-10*gps_spins(sites(), AUSTRALIAN)/6371).apply(s.ANT)
print([(np.degrees(angle(p, center))-radius)*s.KM_PER_DEG for p in points])
```

## Historical scale and attempted counterexamples

**Development comparison.** For each of 21 pairs, sample the [two global reconstructions](../../data/SOURCES.md#reconstruction-proxies) at all 81 eligible whole Myr switch ages. Both give the same maximum, 9.262° for India relative to Australia over 54–44–34 Ma. For Australia–Antarctica the maximum is 4.361°. Extending the search back to 200 Ma after seeing the result increases the overall maximum to 9.591° (South America relative to India, 131–121–111 Ma). Plate circuits, underlying observations and overlapping intervals are shared. Agreement cannot count as two replications. Sparse knots, changes of rotation source such as the [43.8 Ma join](opening-lineage.md), and the treatment of continental interiors as rigid all affect the extremes.

**Sampling sensitivity found in independent review.** Sampling every 0.1 Myr over 0–100 Ma puts the peak at 43.8 Ma, the source join. It increases to 9.2902° in both reconstructions, reducing the midpoint guarantee to about 224 km. Repeat with the same inputs:

```python
from antarctic_drift.turns import PLATES, combinations, pg, relative, changes, verify_inputs

for path in verify_inputs().values():
    model = pg.RotationModel(str(path))
    def peak(pair):
        r = relative(model, *pair, [i/10 for i in range(1001)])
        d = changes(r, 100, 100)  # durations in tenths of a Myr
        return max(d), pair, 10+d.argmax()/10
    print(max(map(peak, combinations(PLATES, 2))))
```

**External check on scale.** The [Cande & Patriat archive](marine-lineage.md) gives two-plate marine solutions for Capricorn and Antarctica outside those files. India and Capricorn have constant relative orientation in both global reconstructions across the sampled 44–83 Ma interval. The largest 10 Myr rotation in the local series is 13.17° and the largest change is 5.39° (switch at 69 Ma), or 5.27° using the literal C32y age or omitting that knot. This checks one fast system. The local series cannot check the 34 Ma endpoint, and [shared survey inputs](marine-lineage.md) remain possible. No independent upper bound on historical changes follows.

**Sensitivity to rotation error.** If three historical relative orientations each have error at most 1°, their inferred change can be off by as much as 4° by triangle inequality. The middle orientation enters twice. Adding 4° to the historical cap nearly eliminates the 225 km guarantee. There is no established simultaneous 1° error limit. Likewise, the 1° allowances on each future rotation are assumptions. The [coast residuals](scenarios.md) measure reconstruction of outlines and cannot provide that guarantee.

## Timing can change the conclusion

**Changing the calendar.** Keep the +20 geometry but allow extra time after the first 10 Myr of geodetic continuation. Compare against historical departures from extrapolating a first 10 Myr stage over the correspondingly longer second interval. Results from the [same calculation](../../src/antarctic_drift/turns.py), including the total 2° map allowance in the last column:

| Time to map | Novopangea departure from continuation | Historical maximum | Minimum position mismatch at map time |
|---|---:|---:|---:|
| 20 Myr | 18.28° | 9.26° | 473 km |
| 25 Myr | 20.82° | 14.81° | 210 km |
| 30 Myr | 23.55° | 20.67° | 0 km guaranteed |

For the +30 interpretation the separate midpoint test, now using two 15 Myr rotations, requires at least 274 km departure by **+15**, leaving the +10 location open. The [archive clock](tidal-sources.md) supports +20; timing in the original animation remains uncertain.

**Changing the windows.** Compare the reconstructed 20 Ma–present rotation directly with the map's present–+20 Myr rotation. The 16.96° change for Novopangea fits inside the 20.62° historical maximum for adjacent 20 Myr stages. Pangea Ultima requires only 3.61°. Thus testing at the published map spacing alone misses the cost of waiting until halfway to change motion. A forecast that adopts the early Novopangea geometry must explicitly allow early departure, unusually large subsequent change, or error in the assumed rotations or clock.
