# Novopangea requires an early change in Antarctic–Australian motion

**Finding.** The four [tidal scenarios](tidal-sources.md) cannot all implement a common first 20 Myr of motion as a literal reading of [Davies et al. §3](verification.md) would suggest. For two continental interior points, the Novopangea map starts by closing a gap that the Pangea Ultima map widens. Their predictions for the same distance already differ by **1,220 km** at +20 Myr. No rotation of the globe can reconcile them. Treat Novopangea as a distinct early change of relative motion in any forecast ensemble that uses these maps.

## Evidence from the maps

Calculated from [OSF 8NEQ4](../../data/SOURCES.md#future-scenarios) by [scenarios.py](../../src/antarctic_drift/scenarios.py), using the [test and failure criteria](../models/scenarios.md). At time zero the markers at 80°S 90°E and 25°S 135°E are 58.16° apart. The minimum separation between sampled mainland coasts is 27.83°. The coast gap is a separate geometric check requiring no fitted rotation. Different points can define it at each time.

| Map at +20 Myr | Water near South Pole¹ | Angle travelled by Antarctic marker² | Coast gap | Change in marker separation | East refit³ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Amasia | 8.9% | 2.99° | 35.64° | unresolved | — |
| Aurica | 8.8% | 2.86° | 35.64° | unresolved | — |
| Pangea Ultima | 9.6% | 2.85° | 35.67° | +8.61° | +8.59° |
| Novopangea | 44.4% | 14.19° | 23.78° | −2.36° | −2.45° |

1. Area weighted on nominal 88°S through 80.25°S rows. The initial unweighted check including the artificial polar strip gave 5.0%, 5.0%, 5.5%, 28.8% respectively. Novopangea and Aurica share the same longitude convention. The water signal survives excluding the strip and aligning longitudes.
2. Endpoint distance in grid coordinates. The Novopangea point reaches 72.10°S 142.69°E, Pangea Ultima 79.57°S 105.96°E. Interpreting those latitudes physically would require an assumption about the spin axis. Path speed could exceed the endpoint rate.
3. Refit the Antarctic rotation using the eastern half of the original coastline. The largest change in Antarctic marker location across the four maps is 0.17°. The 90th percentile coast errors (worse direction) are 0.60°, 0.23°, 0.21°, 0.23° for Antarctica and 7.15°, 6.59°, 0.46°, 0.21° for Australia. The first two Australian fits fail. No marker results are assigned to those pairs.

**Sensitivity.** The two resolved predictions differ by 10.97°, above the 4° allowance for four 1° location errors. Even assigning each of the four errors 2° leaves a difference. The sign of the small Novopangea decrease alone is more fragile. Switching the Antarctic point to 75°S at 45°, 110° or 135°E gives changes of −1.32°, −2.31°, −3.37° in Novopangea versus +8.78°, +8.61°, +8.29° in Pangea Ultima. These additional points and the coast gap were checked after seeing the main result. They share the same map construction. Four synthetic rotations of the actual zero outlines pass the 1° recovery test ([tests](../../tests/test_scenarios.py)). Those controls cover sampling and orientation; systematic map errors remain possible.

**Persistence.** At +40 Myr Novopangea has a 21.13° coast gap and a marker separation 2.14° below today's, slightly above its +20 value. The corresponding Pangea Ultima gap reaches 38.57° but the Australian fit fails (4.41°). Thus the early difference persists in the coast gaps; continuous convergence has not been established. The analysis stops before the later Antarctic split and continental mergers.

## What a delayed change would cost

**Conditional inference.** Repeating the previous 20 Myr of [Matthews 801 relative to 802](../../data/SOURCES.md) increases the separation by 11.58°. Holding the [ITRF2014-PMM](../../data/SOURCES.md#future-scenarios) relative angular velocity fixed in Antarctic coordinates gives +13.01°. These are simple continuations using past marine rotations and modern geodesy respectively. Neither measures the future. Both are far from the Novopangea map. Even Pangea Ultima undershoots them.

The same calculation with geodetic motion continuing for just 5, 10 or 15 Myr gives +3.25°, +6.51° or +9.76° by the switch. Subtract these from −2.36° and divide by the remaining time to +20. The Novopangea target then requires mean **decreases of 4.2, 9.9 or 27.0 cm/yr** in the distance between the two markers. Under the 10 Myr assumption even a 2° upward correction of the target requires about 7.6 cm/yr. These are conditional averages, with no acceleration limit imposed. They make the onset time consequential. Over the entire first 20 Myr the lower bound on the faster marker's mean speed is only 0.66 cm/yr for Novopangea (2.39 for Pangea Ultima). No absolute Antarctic speed limit follows.

**Limit.** This excludes combining the published +20 geometry with an unchanged common trajectory. It does not establish which scenario Earth will follow, assign the change to Antarctica alone, date a ridge reversal or rule out a later Novopangea assembly. The [original rotation files](clock.md) confirm early divergence and supply the velocities for all four scenarios. A revised forecast needs evidence on how often comparable changes occur and whether their onset can be predicted out of sample.
