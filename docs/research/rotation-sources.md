# What uncertainty can be assigned to the geological rotations?

**Decision.** The [direction test](direction.md) needs joint constraints on seven finite rotations. Only one matching archived covariance was verified. Even if that particular endpoint were known perfectly, the two lowest-cost changes involve other dates.

## Which fits and which ages?

**File evidence.** Filter [Müller](../../data/SOURCES.md#subduction-initiation) for moving plate 801 and reference 802. From 20.1 through 38.1 Ma the six rows cite [Cande & Stock, monograph](https://doi.org/10.1029/151GM02). The 30.9 Ma comment reads `120`, interpreted as 12o. The [archived magnetic points](../../data/SOURCES.md#ross-sea) cite [Cande & Stock, GJI](https://doi.org/10.1111/j.1365-246X.2004.02224.x). Search indexing suggests Tables 1–2 of the GJI paper give rotations and covariances. Access to the tables in both publications failed. Exact matches and fit details are unverified. The GMT points have `N/A` for cruise, no segment numbers or standard errors and no fracture-zone rows. The points alone cannot recover the original fit.

**Chronology.** Old edges from the [GMT tables](../../data/SOURCES.md#marine-relative-motion), in Ma. The nominal dates in the reconstruction agree with rounding CK95. The first six CK95 ages also appear in the magnetic file's `GeeK2007` field.

| Chron | Müller | CK95 | GTS2012 | Magnetic points in `cande04.gmt` |
|---|---:|---:|---:|---:|
| C6n | 20.1 | 20.131 | 19.722 | 106 |
| C8n.2n | 26.6 | 26.554 | 25.987 | 113 |
| C10n.2n | 28.7 | 28.745 | 28.278 | 94 |
| C12n | 30.9 | 30.939 | 31.034 | 93 |
| C13n | 33.5 | 33.545 | 33.705 | 89 |
| C17n.3n | 38.1 | 38.113 | 38.333 | 55 |
| C20n | 43.8 | 43.789 | 43.432 | — |

Changing timescale lengthens C12o–C10o from 2.194 to 2.756 Myr. This changes speed estimates. For fixed rotations and chron membership, arbitrary nonnegative weights absorb any positive rescaling of individual velocities, so the [direction bound](slabs.md) is unchanged. The integrated displacement between two fixed rotations is also unchanged.

**Related fits.** [Granot & Dyment Table 1](https://www.nature.com/articles/s41467-018-05270-w/tables/1) gives a C8o three-plate solution (−13.79°, −146.43°, 15.92°) close to the Müller row (−13.81°, −146.44°, 15.92°). The [western subset](adare.md) has 85 magnetic points matching Cande & Stock to within 1 m, plus 30 fracture-zone constraints. The covariance belongs to the later solution. The [Granot et al. archive](../../data/SOURCES.md#ross-sea) also has C12o and C13o inputs including fracture zones and shared cruise identifiers such as `ew9513a`. Reused tracks and interpretations can correlate errors. All overlapping stages share C6o. Consecutive stages use their shared endpoint in opposite senses. Treating these stages as independent would ignore both sources of dependence.

## Does uncertainty at the 43.8 Ma endpoint alone suffice?

**Calculation conditional on the fit.** The [Whittaker et al. archive](../../data/SOURCES.md#marine-relative-motion), `whittaker07.zip`, includes `ANT-AUS.C20o.final.model.Whittaker++_2007_Science.txt`. The fit uses 58 points in seven sections (50 magnetic and eight fracture-zone points in the companion picks). Its `ahat` matrix maps Antarctica into Australia. Its inverse differs from the Müller rotation by 0.0023°. The reported [Hellinger](../models/hellinger.md) covariance C is unscaled in the Antarctic frame. Multiplying by the reported `xchi` of 11.47717, which includes the precision adjustment, gives the shape matrix of the formal 95% perturbation ellipsoid. Square roots of eigenvalues in degrees: 0.0545°, 0.1314°, 0.5736°.

The longest axis exceeds the needed 0.515° adjustment of the 43.8–38.1 Ma stage. Its direction matters. Use the [quaternion convention](../models/direction.md), with stage S = Y `ahat` and q = (v,w). Left perturb the older Australia-into-Antarctica rotation by vector u (radians), so S acquires the inverse perturbation on the right. Quaternion multiplication shows that alignment requires

`2 (v·t) cos(|u|/2) = (w t + t × v)·u × sin(|u|/2)/(|u|/2)`.

Here the last multiplication is scalar. With l = w t + t × v, the absolute right side is at most √(11.47717 lᵀ C l). The left side in magnitude is at least 2 |v·t| cos(0.574°/2). Express both numbers in degree equivalents. For the stage ending at 38.1 Ma the comparison is **0.244 vs 0.517**; for 20.1 Ma it is **0.285 vs 1.855**. Neither stage can align by changing C20o alone inside that formal ellipsoid. This uses a local statistical model for one endpoint with the younger endpoint fixed. It cannot reject joint errors, including systematic errors at the change of source.

Reproduce with the pinned archive and the [direction inputs](../../README.md#reproduce-the-rotation-tests):

```python
from io import StringIO
from zipfile import ZipFile
import numpy as np
from scipy.spatial.transform import Rotation
from antarctic_drift.direction import RAW, T, stages

with ZipFile(RAW/'whittaker07.zip') as z:
    member, = [n for n in z.namelist() if 'C20o' in n and 'model' in n]
    text = z.read(member).decode()
c = np.loadtxt(StringIO(text.split('covariance matrix')[1]), max_rows=3)*11.47717
a = np.loadtxt(StringIO(text.split('ahat:')[1]), max_rows=3)
print(np.degrees(np.sqrt(np.linalg.eigvalsh(c))))
for start, end, old, recent in stages():
    if start == 43.8:
        q = Rotation.from_matrix(recent @ a).as_quat(canonical=True)
        v, w = q[:3], q[3]
        l = w*T + np.cross(T, v)
        print(end, np.degrees([np.sqrt(l@c@l), 2*abs(v@T)*np.cos(np.deg2rad(.574/2)),
                               Rotation.from_matrix(a @ old).magnitude()]))
```
