# How much does the choice of continents matter?

**Development comparison.** Expanding the original seven interiors to every plate ID with at least 1.5 million km² of mapped continental area gives 20 IDs and 190 pairs. In both [Matthews and Merdith](../../data/SOURCES.md#reconstruction-proxies), India–Australia still gives the largest change, 9.290° at 43.8 Ma. The [conditional minimum departure](turns.md) stays above 224 km. Shared rotations and blocks fixed to a parent make many of these pairs duplicates for this purpose.

**Selection.** The first expansion sought large continental blocks with motion of their own and coverage throughout 0–100 Ma. Adding Greenland, Arabia and Somalia (102, 503, 709) gave the same maximum, including when [repeating the comparison with Vaes](turn-scale.md) on its whole Myr grid relative to its original seven. In the two EarthByte files the largest added change is 8.896° for India relative to Somalia or Arabia at 67.7 Ma, duplicating India–Africa then. Iberia (304) gives 9.879° against India at that switch.

**Size sensitivity.** The numerical thresholds were chosen after this initial comparison. To avoid relying on named candidates, sum the areas of all `ClosedContinentalBoundary` polygons per ID in the [static file](../../data/SOURCES.md#reconstruction-proxies), including margins. This is a proxy for continental extent. The 1.5 million km² cut is below the smallest original ID (301, 1.99 million km²) and includes Somalia (1.69). Lowering it to 0.99 admits Iberia (0.999) and seven other IDs. Across those 28 IDs the largest change rises to **12.64°** at 83 Ma, India relative to Campbell Plateau (813, 1.29 million km²). That limit leaves only about 36 km guaranteed. Both IDs change parent there. In the rotation files, 813 is fixed to the Pacific on the younger side and links to Marie Byrd Land on the older side. This extreme can reflect how the model joins the circuits. It says little about large stable interiors.

## Reproduce

Use `matthews-static.gpmlz`, both `.rot` files and `davies-grids.zip` from the [README](../../README.md). Derive all pairs through one anchor, with identity defaults disabled. Direct anchoring can differ slightly at joins: at 73, 83 and 93 Ma `changes(relative(m, 501, 813, [73,83,93]), 1, 1)` gives 12.636° against 12.639° through Africa.

```python
from collections import defaultdict
from itertools import combinations
import numpy as np
import pygplates as pg
from scipy.spatial.transform import Rotation
from antarctic_drift.turns import PLATES, changes, early_rotations, midpoint, relative, verify_inputs

area = defaultdict(float)
for f in pg.FeatureCollection('data/raw/matthews-static.gpmlz'):
    if 'ClosedContinentalBoundary' in str(f.get_feature_type()):
        area[f.get_reconstruction_plate_id()] += sum(g.get_area() for g in f.get_geometries())*6.371**2
_, _, ma, _, mb = early_rotations('novon')
for name, path in verify_inputs().items():
    m = pg.RotationModel(str(path))
    a = {p: relative(m, p, 701, np.arange(1001)/10) for p in sorted(area) if area[p] >= .99}
    def peak(i, j):
        d = changes(a[j].inv()*a[i], 100, 100)
        return max(d), (i, j), 10+d.argmax()/10
    print(name, peak(304, 501), max(peak(i, j) for i in PLATES for j in (102, 503, 709)))
    for threshold in (1.5, .99):
        ids = [p for p in a if area[p] >= threshold]
        best = max(peak(i, j) for i, j in combinations(ids, 2))
        print(len(ids), best, midpoint(Rotation.from_matrix(ma.T@mb), 10, best[0])[2])
```
