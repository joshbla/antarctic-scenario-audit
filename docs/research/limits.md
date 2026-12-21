# How much of the position constraint survives a change of plate boundary?

**Decision.** Keep the [227 km result](footprint.md) as a test of rigid plate scenarios. Drop it as a limit on the forecast. Releasing either the West Antarctic sector or a swath of seafloor southeast of Australia allows an orientation that reaches the exact point without overlap among the remaining disks. Even with less freedom to turn, the outcome depends on tens of kilometres of material along the disk edges. The [regional evidence](attachment.md) cannot guarantee that much retention for 20 Myr.

## Removing questionable material

**Calculation.** The target is the position of 80°S 90°E in the Australian frame from the +20 Myr Novopangea map. Use the original [disk list](../../src/antarctic_drift/footprint.py), numbered 1–17 in order, and compare **every** retained Antarctic disk with **every** retained Australian disk. The [previous proof](../models/footprint.md) applies to any such list. Spin measures the residual turn about the marker after aligning it to the target. The table gives lower bounds on the miss distance in degrees with the full continent fit. [Code](../../src/antarctic_drift/attachment.py) · [reproduction](../../README.md#reproduce-the-position-test).

| Disks retained | Spin ±5° | ±20° | ±30° | Any spin |
|---|---:|---:|---:|---:|
| All | 2.3993 | 2.0457 | 2.0457 | 2.0457 |
| Omit Australian 1, 10–11 (Macquarie) | 2.3993 | 2.0457 | 2.0457 | 1.5738 |
| Also omit Australian 15–16 (South Tasman epicentre) | 2.3993 | 2.0457 | 2.0457 | 1.3297 |
| Omit Antarctic 11–13 only (204–255°E centres) | 2.3993 | 2.0457 | 2.0457 | 0 |
| Omit Australian 1, 10–12 and 14–16 only (150–152°E centres) | 2.3993 | 1.5605 | 1.5605 | 0 |
| Central: retain 2–9 on both plates | 2.3993 | 1.5605 | 0 | 0 |

The central disks lie entirely between 100° and 145°E. The screens deliberately remove whole disks, including potentially sound material. They represent sensitivity to the location of suspect regions. Neither the cutoffs nor the added spin ranges have been calibrated. Duplicate centres repeat some comparisons. The original 17 comparisons alone gave 2.0453° for unrestricted spin. All values are rounded.

**Explicit placements.** Spins of +90°, +50° and −30° respectively reach the exact target in the last three rows with minimum edge gaps of 16.06°, 3.13° and 1.13°. The same choices work with the eastern Antarctic fit. This establishes feasibility for these disk sets only. Other seafloor or the rest of the continents could still overlap. A freely chosen turn could also move the coastline far from the map's coastline. The result leaves intact the [conflict at the fitted orientation](closure.md).

## What would rescue the local constraint?

**Calculation.** Restrict spin to ±20° and keep the central disks rigid. The minimum miss is at least **173 km** (eastern fit: 183 km). Two separate changes erase the guarantee:

* **Target uncertainty.** Spin by −12° and shift the marker 1.8° along a great circle. For target unit vector y, rotate about the unit vector along y × north turned +150° about y. This direction was found by searching tilt angles. The disks then clear by 0.158° (eastern fit: 0.014°). This falls inside a 2° allowance on *position*. A 2° allowance on the entire relative rotation would also constrain spin.
* **Material uncertainty.** Keep the exact target. Remove the outer 50 km of each central disk and the lower bound falls to 73.5 km. At 90 km removed, a −12° spin gives a 1.7 km gap in the full fit. At 100 km it works with both fits. These rings follow the disks, including edges well inside the plates. Removing them grants more freedom than removing only a strip along the plate boundary. It gives no estimate of the actual area or distance that would need to deform.

At ±5° the intact central disks give 267 km, falling to 167 km with 50 km removed. No independent evidence here requires that narrow range of turns or bounds the future edge losses. [Past plate transfers](transfer.md) show a limitation of using polygon membership as a substitute for observations. Further refinement of these particular disks would leave the main uncertainty unresolved.
