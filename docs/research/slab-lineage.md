# How many new systems could test the pull correction?

**Decision.** Zero pairs of unused plates pass the requirement for two distinct, continuously modelled plates with their own motion throughout the older interval. Even allowing all five unused targets gives at most two disjoint pairs within a single frame solution. This falls short of the [three-system minimum](../models/slabs.md). The four [development comparisons](slabs.md) reuse known targets. No additional target velocities were scored.

## Sources and identities

**File observations.** The [ITRF2014-PMM transcription](../../data/SOURCES.md#future-scenarios) lists eleven plates. Six entered the [opening tests](opening-lineage.md). For the other five, follow moving and fixed IDs (fields 1 and 6) in [muller.rot](../../data/SOURCES.md#subduction-initiation) from 20.1 to about 40 Ma. Check plate IDs in the closed topologies at 21 and 31 Ma. Line numbers below refer to the pinned file. Published fit constraints have not been verified from full texts.

| Unused plate | Evidence from the archive | Implication for a new test |
|---|---|---|
| Arabia (503) | 503 relative to Somalia has the same finite rotation at 19.7 and 231 Ma (1250–51, [Fournier et al.](https://doi.org/10.1029/2008JB006257)). | No earlier relative motion on this link. |
| Somalia (709) | 709 relative to Africa (701) is also constant from 19.7 to 231 Ma (2144–45, [Iaffaldano et al.](https://doi.org/10.1002/2013GC005089)). | Both Arabia and Somalia inherit African motion. |
| India (501) | 501 relative to Capricorn (511) is constant from 20.1 to 83 Ma (1223–24). The 511–802 link at 20.1 and 33.1 Ma (1272–73) and 802–701 (2380–81) cite [Royer & Chang](https://doi.org/10.1029/91JB00897). Neither 501 nor 511 has its own closed polygon at 21 or 31 Ma. | The trench geometry places the Indian margin on 801, already scored as Australia. The rotation circuit through 511 still differs from the direct 801–802 link. |
| Pacific (901) | 901 relative to Marie Byrd Land (804) has 20.1 and 40.1 Ma knots and an interpolated 33.1 Ma knot (2778–80, [Croon et al.](https://doi.org/10.1029/2008GC002019)). 804 relative to East Antarctica (802) changes from identity at 26.55 Ma to [Granot et al.](https://doi.org/10.1029/2012GL054181) at 30.94 and 40.13 Ma (2402–05). | A separate ridge record. Comparing it to East Antarctica would reuse a plate and span the [change in Antarctic motion](adare.md). |
| Nazca (911) | The 911–901 series cites Tebbens & Cande and Croon et al. At 23 Ma 911 switches to a constant rotation relative to Farallon (902) for all older ages (2900–03). The 902–901 series changes source between 33.1 and 40.1 Ma (2796–98). | Comparing to Pacific would mostly test Farallon motion. Their common links above 901 would cancel. |

## What information enters the development test?

The [code](../../src/antarctic_drift/slabs.py) checks equality to the direct Matthews rotations at the primary and shorter training knots. The [previous lineage check](opening-lineage.md) also matches them to Merdith. None of the four stages requires an absolute African reference or a younger knot. Two pairs share Africa and two share East Antarctica. Treating Africa as Nubia across this interval is approximate. The geological sources use different chron ages, including 33.5 Ma for Australia versus 33.1 Ma on the other links.

**Leakage limits.** No annotation for those direct training knots explicitly cites modern geodesy. Younger constraints inside the original fits remain possible. The reconstruction of the old map incorporates later evidence. For example, the 647–603 rotations at 20 and 30 Ma explicitly mention calibration using MIT-P tomography (1740–41, [Zahirovic et al.](https://doi.org/10.5194/se-5-227-2014)). Scotia (818) has a Smalley et al. constraint at 5.9 Ma (2455), younger than the forecast origin. A younger row by itself does not establish contamination of the older rotations. Changing the reconstruction or reusing another geodetic solution with overlapping stations would require a fresh independence check.
