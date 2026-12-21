# Past plates do not justify keeping every patch for 20 Myr

**Decision.** Neither rule tested here justifies the [position exclusion](limits.md). Both need a buffer large enough to reject every Australian disk centre to avoid all losses over 20 Myr in the [Matthews reconstruction](../../data/SOURCES.md#reconstruction-proxies). Using a much smaller buffer, the rule allowing for convergence loses **3.1%** of qualifying points in 20 Myr and **0.3%** in 5 Myr. These are development results across entire plates, including subduction margins. Past losses on the Antarctic plate alone were much rarer. The global screen could be too conservative for the Southeast Indian Ridge.

All numbers are calculations on this archive. Method: [model](../models/retention.md) · [code](../../src/antarctic_drift/retention.py) · [tests](../../tests/test_retention.py).

## Which rule?

Each origin map gives two candidate rules. Under **inset**, a point counts as retained if it lies more than t from its plate's boundary. **Reach** also subtracts H times the speed at which the plate converges on each boundary. Lost means a point moved more than 20 km from rigid motion with its origin plate, at some checkpoint up to the horizon. The panel comprises the plates of all ridge pairs at 80, 60, 40 and 20 Ma, about 11,500 grid points per origin.

The first run showed losses far inside plates near subduction zones. The reach rule was added after that inspection. A point crossing a boundary then follows another polygon's motion. This construction can move a point onto an overriding plate even when real material would have left the surface.

Smallest t (km, on a 25 km grid) for which the pooled loss beyond t is zero, at most 1% and at most 5%, at the four main origins:

| Horizon | inset: 0 | ≤1% | ≤5% | reach: 0 | ≤1% | ≤5% |
|---|---:|---:|---:|---:|---:|---:|
| 5 Myr | 975 | 300 | 0 | 800 | 0 | 0 |
| 10 Myr | 1,500 | 950 | 225 | 1,425 | 75 | 0 |
| 15 Myr | 1,800 | 1,275 | 650 | 1,375 | 175 | 0 |
| 20 Myr | 2,275 | 1,725 | 1,175 | 1,500 | 800 | 0 |

Reach depends on H, so its thresholds need not increase with the horizon. For the 1% reach rule at 20 Myr, leaving out each origin in turn gives held-out losses of 11/3,097 (80 Ma), **158/5,035** (60 Ma), **67/4,455** (40 Ma), 0/3,249 (20 Ma) and 28/3,921 (50 Ma overlap). The 1% level fails out of sample at two of four origins. The zero-loss rule fitted on three origins (t = 1,350–1,500 km) lost 5 of 2,311 held-out points at 60 Ma and none elsewhere.

## Loss against depth at the footprint budget

Points lost at 20 km tolerance, by reach band, pooled over the four main origins. Brackets give the distinct (origin, plate) units with any loss.

| Reach band, km | 5 Myr | 20 Myr |
|---|---:|---:|
| 0–100 | 62/2,869 (22) | 273/1,972 (50) |
| 100–250 | 51/4,245 (14) | 283/3,081 (32) |
| 250–500 | 39/6,287 (6) | 263/4,815 (20) |
| 500–1,000 | 19/10,067 (3) | 246/7,810 (10) |
| >1,000 | 0/17,653 | 75/12,420 (4) |

Above a reach of 93 km (113 km less the tolerance), the losses are 113/38,462 points at 5 Myr, 299/34,707 at 10, 398/31,401 at 15 and 882/28,294 at 20. By origin at 20 Myr they are 152/6,174, 390/7,198, 311/7,574 and 29/7,348. The rule also discards material: at 20 Myr only 62% of panel points have reach above 93 km. The tolerance matters less than the horizon. At 100 km tolerance the 20 Myr loss beyond a reach of 1,000 km falls from 75 to 7.

**Local check added after inspection.** For points whose nearest mapped boundary sample is a ridge within 500 km and whose reach exceeds 93 km, the losses at 5, 10, 15 and 20 Myr are 21/5,442, 89/4,732, 102/4,185 and **161/3,721**. The qualifying set changes with the horizon. The nearest ridge may differ from the one that qualified the plate for the panel.

**Ridge label at the endpoint.** Pairs still sharing a ridge label at +20 Myr lost 10.5% of their points (10,845/103,760). Pairs whose label vanished lost 22.5% (9,611/42,807). Beyond the 1% reach threshold the figures are 119/41,158 and 350/16,631. This check counts *all* points on both plates, repeating plates across pairs. It cannot establish local flank retention or uninterrupted spreading.

## What are the deep losses?

These are the host sequences of the deepest losses under reach, with ages in Ma. They are observations about the map, not geological findings.

* **Breakup far from any boundary.** Farallon (902) interior at 40 Ma, about 1,300 km reach, went to Nazca (911) at 23 Ma. Farallon at 20 Ma went to 909 at 10 Ma, with offsets up to 419 km. Pacific (901) at 50 Ma lost material to 839 at 32 Ma. Origin geometry cannot anticipate these.
* **Labels that disagree with rotations.** India (501) at 60 and 50 Ma went to Australia (801) at 43 Ma while India's own rotation kept moving, giving about 80 km in 3 Myr. Eurasian points (301) at 80 Ma went to Greenland (102) at 79 Ma and drifted at about 4.5 km/Myr. This matches the polygon and rotation disagreement noted in the [inventory](cohorts.md#where-did-the-original-continents-go). It could be an artefact or diffuse deformation.
* **Australia (801).** Beyond the budget at 20 Myr it lost 9 of 473 points at 80 Ma, none of 558 at 60 Ma, 55 of 1,163 at 40 Ma, 4 of 522 at 20 Ma and 46 of 788 at 50 Ma. In present 801 coordinates, only one of these losses lies south of 35°S, in the overlapping 50 Ma run. The Australian disk centres lie at 41–56°S.
* **East Antarctica (802).** It lost nothing beyond the budget at 80, 60, 40 or 20 Ma, out of 418–921 points per origin. In the 50 Ma overlap, one of 588 points switched to Australia at 47 Ma, reaching a 666 km offset at 30 Ma. Rotated by 802 alone, its present position would be 48.74°S 68.60°E, inside the disk at 49°S 72°E. This switch in a reconstructed map cannot establish geological transfer.

## What this can and cannot justify

**Application to today's disks.** Before applying the cap on radius, the deepest Australian centre sits **898 km** inside the common outlines ([test](../../tests/test_attachment.py)). Even adding 5 km for boundary sampling, every Australian centre fails the 20 Myr threshold of 1,500 km for reach, the smallest leave-one-out value of 1,350 km and the plain distance threshold of 2,275 km. A velocity correction can only decrease reach. This leaves no retained concentric disk pair, hence **zero guaranteed exclusion** from these disks under either pooled zero-loss rule. It does not demonstrate that the target is physically possible. New disk centres or a different regional rule would require new evidence.

**Limits.** A grid of points cannot certify that entire disks remain intact. The reconstruction embeds younger information. It also misses differential motion inside polygons, as [Jan Mayen](transfer.md) demonstrates. [Regional observations](attachment.md) show why even the Australian plate membership of some disks is doubtful. The evidence gives no calibrated odds of future attachment.

## Reproduce

Needs `matthews.rot`, `matthews.gpmlz` and `matthews-static.gpmlz` as in the [inventory reproduction](../../README.md#reproduce-the-past-ridge-inventory). The full run takes about a minute; the tests take a few seconds.

```sh
.venv/bin/python -m antarctic_drift.retention
.venv/bin/python -m pytest -q tests/test_retention.py
```
