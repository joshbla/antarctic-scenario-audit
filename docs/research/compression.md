# Can a map resolve slow compression around Antarctica?

**Decision.** Stop the perimeter warning test with these inputs. Nine mapped oceanic transform runs reach 5 mm/yr of mean shortening in the baseline calculation. All nine fall below it for some allowed combination of endpoint and rate errors. Only 30 of 143 runs could be matched to a reconstructed trace on both assumptions about which plate carried it. Actual shortening may still be detectable in regional surveys. The error sizes here are assumptions.

## Named checks

**Calculation.** [Method](../models/compression.md), [input terms](../../data/SOURCES.md#plate-footprints), [reproduction](../../README.md#reproduce-the-fault-and-opening-resolution-checks). Positive values mean shortening in mm/yr across the specified Bird trace. The range combines all three stages, independent 10 km endpoint shifts and ±1 mm/yr projected velocity error. The last column instead rotates the whole trace by up to 10° with the same velocity error. Neither is a confidence interval.

| Sector | Length km | Last 1 Myr | Last 5 | Last 10 | Endpoint range | Strike range |
|---|---:|---:|---:|---:|---:|---:|
| Andrew Bain | 724 | −2.77 | −2.77 | −2.77 | −4.20 to −1.34 | −6.36 to 0.91 |
| Shackleton | 528 | 3.47 | 3.47 | 5.06 | 2.20 to 6.28 | 1.34 to 6.43 |
| Hjort | 341 | 21.97 | 20.53 | 15.69 | 12.95 to 25.06 | 10.22 to 27.31 |
| Puysegur | 368 | 16.60 | 15.85 | 14.47 | 11.62 to 19.81 | 8.02 to 23.67 |

**Interpretation.** The geometry separates the two strongly converging Australia–Pacific controls from Andrew Bain. Both halves of each of these three traces give the same sign as the whole over 5 Myr. Shackleton shows shortening even at the low end of both ranges, yet the stage alone can change whether its 10 Myr projection reaches 50 km. Smoothing the trace to a great circle gives 3.49 mm/yr against 3.47 along the original. Net flow is invariant to interior bends for rigid plates with fixed endpoints. Local slip can differ substantially. The [geological evidence](underthrusting.md) gives no reason to equate projected shortening with the amount one plate has gone beneath another.

## Perimeter coverage

**Calculation.** Bird gives 314 oceanic transform steps touching Antarctica in 144 runs. Exclude one Juan Fernandez run with no 10 Ma rotation. The 5 Myr nominal count of nine stays at nine after smoothing. Ten runs cross the threshold on at least one half and eight on both. The four named checks use their own limits independent of Bird's motion-based classes. For example, Bird classifies the Shackleton sector as oceanic convergent, excluding it from this transform sample.

| Sensitivity across all three stages | Below 5 | Spans threshold | At least 5 |
|---|---:|---:|---:|
| Fixed endpoints and rates within each stage | 134 | 0 | 9 |
| 5 km per endpoint and 0.5 mm/yr | 71 | 72 | 0 |
| 10 km and 1 mm/yr | 43 | 100 | 0 |
| 20 km and 2 mm/yr | 15 | 128 | 0 |
| 2° rotation and 1 mm/yr | 123 | 17 | 3 |
| 5° rotation and 1 mm/yr | 101 | 40 | 2 |
| 10° rotation and 1 mm/yr | 70 | 73 | 0 |

**Sensitivity.** The two runs still above threshold at 5° start at steps 1271 (Pacific) and 5237 (Sandwich). Neither matches both ways at 5 Ma. Small endpoint shifts can have a large effect on short runs. A uniform rotation better preserves the shape but assumes the endpoints move together.

**Present map cross-check, added after the screen.** A map change alone can erase an alert. Run 953 on the Australia side gives 8.11 mm/yr on Bird. Clipping the present Müller edge to its nearest points gives 0.59 mm/yr. The larger endpoint shift is 16.6 km and the length falls from 31 to 17 km. Of the other eight alerts, two lack a match and six remain above threshold. Five of the latter match within 0.1 km at the precision reported here. Such close agreement raises concern about shared digitisation. This comparison cannot estimate independent map error.

To repeat from the same Python environment:

```python
from antarctic_drift import compression as c
model, features = c.inputs()
edges, _ = c.resolve(model, features, 0)
for run in c.inventory()[0]:
    if 923 in run.pair:
        continue
    w = c.stages(model, run.pair)[1]
    if c.rates(run.line, w) < 5:
        continue
    hits = []
    for edge in edges:
        if set(run.pair) != set(edge.plates):
            continue
        line = edge.line
        if run.pair != edge.plates:
            line = c.pg.PolylineOnSphere(list(line)[::-1])
        if hit := c.match(run.line, line, 100):
            distance, part = hit
            hits.append((distance * c.RADIUS, c.rates(part, w), part.get_arc_length() * c.RADIUS))
    print(run.first, run.line.get_arc_length() * c.RADIUS, min(hits, default=None))
```

**Map limitation.** With a 50 km endpoint tolerance, 79 runs lack either match and 34 match on only one carrier. Of the 30 matching on both, 19 face Somalia, six South America, two Africa, two Scotia and one the Pacific. Only 12 stay below threshold across all three geometries with the 10 km error budget. The other 18 are ambiguous. Doubling the tolerance gives 63 double matches. At 100 km the two carried traces give −3.96 and −4.40 mm/yr at Andrew Bain, 21.13 and 20.14 at Hjort, 12.45 and 9.62 at Puysegur. Shackleton still lacks both matches. The [matching rule](../models/compression.md#map-comparison) can fail because of plate assignments, map resolution, edge breaks or large along-fault transport. No result here establishes that any fault persisted or vanished.
