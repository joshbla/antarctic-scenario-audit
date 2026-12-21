# Could bedrock GPS resolve opening around Greenland?

**Decision.** The [predictions coincide](greenland.md). No GPS scoring followed. This assessment uses station metadata and published work on ice loading.

## Bedrock evidence

I used columns 1, 5, 7 and 24 in [MIDAS](../../data/SOURCES.md#station-velocities) for site, span, good epochs and assumed steps ([definitions](https://geodesy.unr.edu/velocities/midas.readme.txt)). The links give the IGS logs used for foundation and geology. The first six logs support bedrock anchoring; the last is ambiguous.

| Site | Years | Epochs | Steps | Monument |
|---|---:|---:|---:|---|
| [KELY](https://files.igs.org/pub/station/log/kely00grl_20260820.log), SW Greenland | 29.2 | 6604 | 6 | Concrete pillar on exposed bedrock |
| [QAQ1](https://files.igs.org/pub/station/log/qaq100grl_20260327.log), S Greenland | 22.3 | 7548 | 6 | 2.5 m concrete pillar on rods, jointed metamorphic rock |
| [NAIN](https://files.igs.org/pub/station/log/nain00can_20240723.log), Labrador | 21.9 | 5837 | 0 | Pillar on rods in weathered igneous rock |
| [STJO](https://files.igs.org/pub/station/log/stjo00can_20250908.log), Newfoundland | 30.7 | 10602 | 10 | Concrete pier on exposed bedrock |
| [SCH2](https://files.igs.org/pub/station/log/sch200can_20260615.log), interior Canada | 27.1 | 8961 | 6 | Concrete pier on exposed bedrock |
| [CASC](https://files.igs.org/pub/station/log/casc00prt_20260630.log), Portugal | 27.2 | 9141 | 6 | Pillar on concrete block on weathered metamorphic bedrock |
| [BRST](https://files.igs.org/pub/station/log/brst00fra_20251204.log), France | 25.9 | 8013 | 8 | Bedrock geology, foundation listed as terrace |

## Limits

**Inference.** In Greenland, [elastic response to changing ice mass](https://doi.org/10.1073/pnas.1204664109) and [glacial isostatic adjustment](https://doi.org/10.1126/sciadv.1600931) can both move bedrock. [Sella et al.](https://doi.org/10.1029/2006GL027081) report horizontal glacial adjustment in North America. These observations motivate testing millimetre-per-year disturbances. They do not supply corrections or upper bounds for the selected stations. [Labrador spreading ended](fossil-ridges.md), so a small modern signal there would need particular scrutiny. A common rigid frame spin cancels in a difference of well-determined angular velocities. Spatially varying loading can bias those velocities differently.

One station alone leaves spin around its radius unconstrained. The [planned projection](../models/greenland.md) would need further verified European sites and adequate geographic spread. No plate rigidity or loading model was tested.
