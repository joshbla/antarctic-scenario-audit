# Do the tidal maps preserve the original motions?

## Calendar and geometry

**Source evidence.** The [OSF readme](https://osf.io/download/c8h7y/) names the scenarios and defines the suffix as elapsed Myr at 20 Myr steps. Thus `novon1_20` means Novopangea at +20 Myr. The [archive](../../data/SOURCES.md#future-scenarios) ends at +200 for Novopangea and Amasia and +250 for Pangea Ultima and Aurica, consistent with [Davies et al., Earth System Dynamics §§2–3](https://esd.copernicus.org/articles/11/291/2020/). The latter pair have a final 10 Myr interval.

Section 2.2 describes quarter-degree tidal maps made from the [earlier GPlates scenarios](https://doi.org/10.1016/j.gloplacha.2018.07.015). The authors digitised present-day coastlines and shelves from ice-free ETOPO1 and carried them through the scenarios. Polygons can overlap, new rifts lack shelves and artificial land extends about 2° from each pole for numerical convergence. The shelves are submerged (150 m). The dry mask therefore traces a simplified coastline. The synthetic trenches and ridges give no independent motion evidence. The discussion mentions a northward shift in earlier Green et al. Aurica maps, a separate product.

**Original construction.** The 2018 [accepted manuscript](https://research.bangor.ac.uk/portal/files/20825293/Davies_et_al_Accepted.pdf) §3 describes a common present-velocity extrapolation for 25 Myr ([source notes](verification.md)). Section 4.2 describes faster drift in Novopangea and northward motion by 50 Myr. The [Mendeley archive](../../data/SOURCES.md#original-supercontinent-scenarios) identifies the construction poles and sets present day at 300 in GPlates. The [direct comparison](clock.md) shows that the divergence begins in the first interval, from 300 to 275. At 280 both resolved maps reproduce the original change in separation to within 0.1°.

## Which present velocities?

**Source evidence.** [Schellart et al., supplementary information](https://static-content.springer.com/esm/art%3A10.1038%2Fnature05615/MediaObjects/41586_2007_BFnature05615_MOESM482_ESM.pdf), PDF pages 3 and 16, use DeMets et al. (1994, ref. 20) for major plate motion relative to other plates, averaged over 3 Myr, and O'Neill et al. (ref. 21) for the Indo-Atlantic hotspot frame, averaged over 10 Myr. They use those plate motions to calculate trench migration. The citation in Davies §3 suggests a test with these inputs. It leaves open how Davies converted them to finite rotations.

**Numerical test.** The [published relative motion](clock.md) misses both resolved +20 Myr positions under the tested ranges. The Pangea Ultima geometry fits at +13.5 Myr, while the Novopangea position is out of reach throughout 0–25 Myr. The calculation allows for the difference between continuing the relative motion and composing two separate rotations.

## Check on the original supplementary videos

**Observed.** [Download and hashes](../../data/SOURCES.md#future-scenarios). Compare `mmc2` and `mmc3`, the two Pacific-centred videos with matching graticules. `mmc2` ends with a single continent around the former Pacific after 28.5 s, consistent with Novopangea. `mmc3` ends after 36 s with the second ocean closed too, consistent with Aurica. This identification uses geography, duration and manuscript order. Both start with the northernmost Antarctic land at image row 610. At decoded frames 10 and 20 (zero-based), it reaches rows 590 and 568 in `mmc2`, versus 608 and 604 in `mmc3`.

Reproduce on the native 1280 × 720 frames with FFmpeg and the project Python environment:

```python
import subprocess
import numpy as np
from scipy.ndimage import label

for k in (2, 3):
    raw = subprocess.check_output([
        'ffmpeg', '-loglevel', 'fatal', '-i', f'data/raw/mmc{k}.mp4',
        '-vf', 'crop=1280:260:0:460', '-fps_mode', 'passthrough',
        '-frames:v', '21', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-'])
    for frame in np.frombuffer(raw, np.uint8).reshape(21, 260, 1280, 3)[::10]:
        r, g, b = frame.transpose(2, 0, 1)
        ids, _ = label((g > r) & (g > b))
        assert ids[210, 640] != 0
        print(k, 460 + np.nonzero(ids == ids[210, 640])[0].min())
```

**Limit.** The differing motion appears early in the original videos too. There is no visible geological clock. FFmpeg warns about an IDR frame, early timestamps are irregular and the clips have 194 and 244 frames respectively (`ffprobe -show_streams`). Assigning exactly one Myr per frame would be unsafe. The animations and grids also share the same underlying construction. Agreement supports the interpretation of the raster difference but cannot establish the original calendar or validate the forecast against Earth.
