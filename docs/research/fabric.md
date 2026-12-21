# Can seafloor relief test a forecast of direction?

**Decision.** Drop the proposed test of recent opening. Two [Australian–Antarctic forecasts](opening.md) place the East Antarctic marker **81 km apart** after 20.1 Myr. Yet their predicted hill orientations differ by **less than 1.14°** throughout the test region. The surveys checked here leave the systematic difference between hill orientation and spreading direction unresolved at that scale. No new survey grids or target axes were opened.

## What would the hills have to resolve?

**Development calculation.** From 20.1 Ma continue the relative spin estimated since 38.1 Ma, or change the starting age as below. Compare the two predictions of the position of 80°S 90°E in Australian coordinates today. Also compare their predicted opening directions at every possible site in 40–55°S, 88–118°E on each plate, assuming the hills form perpendicular to opening and then move rigidly. The box covers the central survey longitudes discussed below. It includes sites beyond the actual swaths. The ages refer to [reconstruction knots](opening-lineage.md). Neither independent dating nor pure magnetic inputs have been established for these fits.

| Alternative start, Ma | Position difference, km | Upper bound on axis difference, Antarctic flank | Australian flank |
|---|---:|---:|---:|
| 33.5 | 81.4 | 1.14° | 0.88° |
| 26.6 | 36.5 | 1.78° | 1.82° |
| 43.8 | 172.1 | 1.30° | 1.54° |

**Interpretation.** Even a 1° allowance for systematic orientation error that can vary by segment and flank admits an ambiguous observation everywhere for each pair of forecasts: take the local midpoint. This is a sensitivity test. It does not show that the actual bias has this spatial pattern. Changing speed alone leaves the predicted axes identical. A common oblique ridge can also give matching conjugate hill axes under the correct rotation while both normals miss the direction of opening. Paired positions of demonstrably conjugate features would give extra information.

## Can a separate survey calibrate the error?

* **Southeast Indian Ridge.** [Goff et al., pp. 1–3 of the scan](https://doi.org/10.7916/d8-rf5x-b987) use [WEST09MV](https://doi.org/10.26022/IEDA/316582) and [WEST10MV](https://doi.org/10.26022/IEDA/316055) SeaBeam surveys. Four detailed areas reach about 45 km (~1.2 Ma) off axis. They omit major segment boundaries and other disturbed features. This is a plausible late sample, but the ages and error in the relation between strike and motion would need independent checks on both flanks. The [magnetic catalogue](rotation-sources.md) lacks cruise names, preventing a clean survey split by identifier. Farther east [KH-01-3](https://doi.org/10.1594/PANGAEA.962015) has both magnetic and swath data, with a sea-state warning. [The associated study, abstract](https://doi.org/10.1029/2004GC000793) reports orderly hills in B3W and detachment surfaces covering up to 70% of the young flanks in B3E. Transferring a calibration even between adjacent segments is risky.
* **Southwest Indian Ridge.** [DeMets et al., §§2.2, 4.4 and Fig. 13](https://doi.org/10.1093/gji/ggab107) compare ~900 hill azimuths on eight Somalia–Antarctica segments with predicted directions in both plate frames. Over 37 Myr they report ~20° of change in the hills and 13° ± 3° in smoothed slip direction. The difference cannot calibrate a single segment. They date the hills using those rotations and a 44:56 spreading split. The eastern grids also inform fracture-zone interpretations used in the fits. The west includes a Gallieni transect near 51°E (Fig. S6). The [magnetic archive](demets.md) has 113 Lwandle-system reversal rows at 50–52°E with `GALLIENI` prefixes. Likewise [KN162-07](https://doi.org/10.26022/IEDA/316226) and [KN162-09](https://doi.org/10.26022/IEDA/316235) are archived western swaths and 70 Nubia-system rows have `KN162` prefixes. These are possible survey overlaps. Individual tracks remain unverified.
* **Other systems.** [Downey & Clayton, Table 1 and Fig. 9](https://doi.org/10.1029/2006GC001440) report population angular deviations of 6.8–12.4° across seven groups. They distinguish some group means only a few degrees apart. The spread includes real variability and gives no lower bound on the error of a mean. See the [Pacific–Antarctic check](pacific-fabric.md) for the problems near transforms.

**Inference.** A large turn may be visible in the fabric. For the much smaller contrasts here, the test would need a separate survey, independently dated flanks, and calibration against independent motion away from transforms. Count one ridge system over an interval as a unit. More hills in one swath cannot resolve shared dating or obliquity errors. The [split-survey opening comparison](windows.md) illustrates the risk of relying on one group.

## Reproduce the direction bounds

Let Q carry Australia into Antarctic axes at issue and w be the forward relative spin in Antarctic axes. The forecast rotation after time h is exp(hw)Q. In Australian axes the spin is Qᵀw at **every** h because rotation about w preserves w. Reversing the sign for the opposite plate leaves an unoriented line unchanged. This removes the need for a younger transport model for these constant-spin forecasts. Age still determines whether a hill belongs to the forecast interval.

For unit spin axes a and b and site x, the sine of the acute angle between opening lines is |x·(a × b)| / (|a × x| |b × x|). Each site lies within a chord distance ε of an integer degree node, with ε = π/180 by adding half a degree along each coordinate. The numerator can increase by at most ε|a × b| and each denominator factor can fall by at most ε. Take the maximum over nodes and round bounds up. Use the [opening inputs](../../README.md#reproduce-the-opening-hindcast-and-gps-check), rotations only, with `uv run --locked python`:

```python
import numpy as np
from scipy.spatial.transform import Rotation
from antarctic_drift.opening import AU, angle, knots, stage, unit_vector, verify_inputs

r = knots(verify_inputs()['matthews'], AU)
q = r[20.1]
x = np.array([unit_vector(i, j) for i in range(-55, -39) for j in range(88, 119)])
eps = np.pi / 180

def position(w):
    return q.T @ Rotation.from_rotvec(-20.1*w, degrees=True).apply(AU.reference)

def bound(a, b):
    a, b = a/np.linalg.norm(a), b/np.linalg.norm(b)
    z = np.cross(a, b)
    low = [np.linalg.norm(np.cross(u, x), axis=1) - eps for u in (a, b)]
    assert np.min(low) > 0
    ratio = (abs(x @ z) + eps*np.linalg.norm(z)) / (low[0]*low[1])
    return np.degrees(np.arcsin(ratio.max()))

w = stage(r[38.1], q, 18.)
for start in (33.5, 26.6, 43.8):
    v = stage(r[start], q, start-20.1)
    print(start, 6371*angle(position(w), position(v)), bound(w, v), bound(q.T@w, q.T@v))
```

For the [DeMets files](../../data/SOURCES.md#marine-relative-motion), count rows with column 2 `MagRev` and the stated prefix in column 8. Apply the inclusive longitude filter on column 6 for Lwandle only.
