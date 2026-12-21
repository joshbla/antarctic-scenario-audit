# Can Phoenix and West Scotia test a forecast of spreading cessation?

**Decision.** Stop before fitting. Both ridges were selected because their fate was known. They share a tectonic setting, and the available data make it difficult to estimate earlier motion independently of that fate. Missing inputs could exist beyond the archives checked here.

## Observations

**Velocity histories.** [Eagles](https://epic.awi.de/id/eprint/9442/1/Eag2003c.pdf) and [Eagles et al.](https://epic.awi.de/id/eprint/10701/1/Eag2004a.pdf) fit several ages together using magnetic reversals, fracture zones and fossil transforms. The youngest fitted reversals are about 2 Myr before the inferred end of Phoenix spreading and about 5 Myr before the end of West Scotia spreading. The West Scotia analysis also uses the smoothness of stage motion to choose between two C5 solutions (paragraph 21).

| Magnetic archive | Picks | Chron labels | Archive age range, Ma | Cruise names present |
|---|---:|---:|---:|---:|
| Phoenix, Eagles | 234 | 7 | 5.23–14.61 | 0 |
| Eagles and Scott | 237 | 16 | 5.23–61.28 | 0 |
| Larter and Barker | 399 | 32 | 5.89–30.94 | 0 |
| West Scotia, Eagles et al. | 331 | 5 | 10.95–26.55 | 0 |
| Barker and Burrell | 263 | 9 | 5.23–28.75 | 263, one combined label |

These are [whole-file counts](../../data/SOURCES.md#ridge-cessation), including any neighbouring systems. The headers lack flank and segment codes and positional uncertainties. The [Hellinger archive](https://www.soest.hawaii.edu/PT/GSFML/HELL/index.html) and [MGDS collection](https://www.marine-geo.org/tools/search/entry.php?id=PlateReconstructions_DeMets) search did not locate the corresponding input sets for either joint fit.

**Independent dates.** Magnetic interpretations put cessation near 3.3 Ma at [Phoenix](https://doi.org/10.1016/S0012-821X(03)00584-3) and near 6 Ma at [West Scotia](https://doi.org/10.1029/2004JB003154). [Phoenix basalt dates](https://doi.org/10.4217/opr.2003.25.1.107) include younger axial volcanism. [West Scotia seismic stratigraphy](https://doi.org/10.1002/2015JB012622) uses magnetic ties, and [radiometric ages on segment W7](https://doi.org/10.1016/j.epsl.2019.04.031) reach back to the Cretaceous. These observations leave the end of spreading poorly dated independently of the magnetic interpretations.

**Surviving controls.** The Croon Pacific–Antarctic file has cruise labels on 1,942 of 1,942 picks. The Tebbens Chile Ridge file has them on 737 of 895. Neither compilation has the full segmentation and error information for a direct refit. The [Pacific circuit](pacific-circuit.md) already uses Croon rotations. The [Indian Ocean inventory](eligibility.md) and [Atlantic screen](windows.md) also document prior exposure. A major slowdown can occur on a surviving system, as illustrated by [India–Somalia](https://doi.org/10.1093/gji/ggab295).

## Implications

A published rotation can carry younger information into an earlier forecast. The metadata cannot separate shared tracks for the extinct pair. [Eagles](https://doi.org/10.1016/S0012-821X(03)00584-3) also discusses a possible connection across the Shackleton fracture zone. Counting two independent trials would be risky even with better dates. A stronger test needs an outcome-blind sample including surviving ridges, survey-level inputs for older-only fits and independent evidence of activity at a fixed lead. [Preservation bias](fossil-ridges.md) remains a concern.

## Reproduce the metadata screen

Use the [22 local inputs](../../data/SOURCES.md#ridge-cessation). Only header fields enter the counts. No target coordinates were inspected or fits attempted.

```python
from hashlib import sha256
from pathlib import Path

files = sorted(Path('data/raw/cessation').iterdir())
assert sha256(b''.join(sha256(p.read_bytes()).digest() for p in files)).hexdigest() == (
    '62195af6e9c3045090848569b39c7e2e63ede32784058127e0e3d70f3d6ffd56')
for p in files:
    if p.suffix != '.gmt':
        continue
    labels, cruises, ages = set(), [], []
    for line in p.read_text(errors='replace').splitlines():
        if line.startswith('# @N'):
            fields = line[4:].strip().split('|')
        elif line.startswith('# @D'):
            row = dict(zip(fields, line[4:].strip().split('|')))
            labels.add(row['Chron'])
            cruises.append(row['CruiseName'].strip())
            try:
                ages.append(float(row['GeeK2007']))
            except ValueError:
                pass
    tags = [x for x in cruises if x not in ('', 'N/A', '?', 'NA')]
    print(p.name, len(cruises), len(labels), min(ages), max(ages), len(tags), len(set(tags)))
```
