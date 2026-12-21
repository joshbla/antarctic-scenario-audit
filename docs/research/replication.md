# Could another survey test the 11 Myr mismatch?

**Decision.** No independent two-flank test emerged from this search. The obvious candidate, the US Naval Research Laboratory's Investigator 1 airborne survey, runs within 5 km of **61 of 65** C5o picks in its corridor. Removing that corridor leaves only **27 km** of overlap under the stricter [gap test](gaps.md). Treat the catalogue discrepancy as dependent on one well sampled area. No new magnetic values were opened.

## Evidence for shared observations

**Observed.** [NOAA NCEI trackline metadata](https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/trackline_combined_dynamic/MapServer/10) identify `NRL-SOUTH-PACIFIC_1978A` and `1978B` as north–south aeromagnetic lines with inertial navigation, in two boxes spanning 115.31–131.81°E and 55.21–41.89°S overall. The service supplies 113 path fragments. Compare the [Cande & Stock picks](../../data/SOURCES.md#ross-sea) from 115°E up to 132°E with the nearest point on any such path. Shift all the picks in longitude as a check on incidental proximity.

| C5o flank | Picks | Median distance, km | Within 5 km | Within 5 km after 0.15° east / west shift |
|---|---:|---:|---:|---:|
| Australia | 35 | 1.44 | 31 | 7 / 6 |
| Antarctica | 30 | 0.41 | 30 | 4 / 5 |

**Inference.** The alignment suggests shared lines. Digitization, simplified navigation and deliberate retracing could affect the count. Missing [cruise identifiers](rotation-sources.md) preclude proof. Picking the same profiles blind could check the interpretations but would leave shared measurement errors. Neither survey box encloses an Antarctic C6o pick (compare the NCEI limits below against [the same catalogue](rewind.md)).

**Sensitivity after scoring.** Delete the entire 115–132°E corridor on both flanks. With gaps up to 100 km, 469 km remain and the three qualifying regions still give −50.1, −42.6 and −40.4 km for primary C5o. Some spins leave only two qualifying regions. With 50 km gaps the primary overlap falls from 586 km to 27 km, split across regions, none with the required 25 km. The same primary numbers result from dropping just the picks within 5 km of the lines. The [regional rule](../models/gaps.md) fails outside the corridor for lack of coverage. This does not show that the survey caused the mismatch.

## Search and eligibility

**Observed.** The [NCEI service](https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/trackline_combined_dynamic/MapServer) returned 67 magnetic and 13 aeromagnetic records intersecting 80–141°E, 35–58°S. Only one listed a start year of 2004 or later: ship survey `NBP0406`, with Cande and Stock as chief scientists. Its southern limit is 48.5°S, well north of the Antarctic C5o picks in the Investigator corridor. The Korean [KR1 line](https://doi.org/10.22663/KOPRI-KPDC-00002192) lies east of the search sector. The [GSFML index](https://www.soest.hawaii.edu/PT/GSFML/ML/index.html) and the [Granot & Dyment archive check](adare.md) yielded no later set of independent C5o or C6o picks there. NCEI coverage is incomplete. These queries cannot exclude other collections.

**Proposed test if new metadata qualify.** Require identifiable, independent acquisition on both flanks, with navigation and segment information. Preselect lines by coverage alone. Have a picker blind to the existing locations and residuals mark the old edge of C5n.2n. Test zero displacement at 10.949 Ma under PMM against the same [20 km and regional criteria](../models/gaps.md), including alternative ages and spins. Require the discrepancy to survive leaving out each survey project. Failure of coverage is inconclusive. This would test historical persistence on one plate pair. It would leave the date of any future change open.

## Reproduction

Use the [overlap inputs](../../README.md#reproduce-the-seafloor-rewind). The following `uv run --locked python` calculation queries live metadata only. The service may change. For the separate box check the longitude and latitude limits are 123.13–131.81°E, 55.21–42.45°S for A and 115.31–128.96°E, 55.05–41.89°S for B.

```python
import json
from urllib.parse import urlencode
from urllib.request import urlopen
import numpy as np
import pygplates as pg
from antarctic_drift import gaps as g

base = 'https://gis.ngdc.noaa.gov/arcgis/rest/services/web_mercator/trackline_combined_dynamic/MapServer'
def query(layer, where='1=1', **params):
    args = urlencode(dict(f='json', where=where, outFields='*', outSR=4326, **params))
    with urlopen(f'{base}/{layer}/query?{args}', timeout=30) as response:
        result = json.load(response)
    assert not result.get('exceededTransferLimit')
    return result['features']

for layer in (3, 10):
    rows = query(layer, geometry='80,-58,141,-35', geometryType='esriGeometryEnvelope',
                 inSR=4326, spatialRel='esriSpatialRelIntersects', returnGeometry='false')
    print(len(rows), [r['attributes'] for r in rows if r['attributes']['START_YR'] >= 2004])
flights = query(10, "SURVEY_ID LIKE 'NRL-SOUTH-PACIFIC_1978%'", returnGeometry='true')
paths = [pg.PolylineOnSphere([(lat, lon) for lon, lat in line])
         for row in flights for line in row['geometry']['paths']]
chron, xyz, au = next(row for row in g.observations() if row[0] == 'C5n.2n')
lon = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0]))
lat = np.degrees(np.arcsin(xyz[:, 2]))
inside = (lon >= 115) & (lon < 132)
for shift in (.15, -.15, 0):
    points = [pg.PointOnSphere(a, b + shift) for a, b in zip(lat, lon)]
    d = np.array([6371*min(pg.GeometryOnSphere.distance(p, line) for line in paths) for p in points])
    for side in (au & inside, ~au & inside):
        print(shift, side.sum(), np.median(d[side]), (d[side] < 5).sum())
for keep in (~inside, d >= 5):
    cases, bounds = zip(*g.measured(xyz[keep], au[keep], g.rewind.spins(), g.AGES[chron]))
    for scores in zip(*cases):
        print(scores[0], min(len(s.bands) for s in scores))
```
