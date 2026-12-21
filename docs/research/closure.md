# Two patches of seafloor would occupy the same place in Novopangea

**Conditional result.** If the continents move as in the +20 Myr Novopangea tidal map, the Australian and Antarctic plates cannot both retain all of today's ocean floor moving rigidly with them. Two patches **each over 350 km across** would coincide. Simply slowing or stopping the production of new seafloor at their shared ridge would leave this conflict intact.

This is a constraint on implementing [one published scenario](tidal-sources.md). The map gives continental outlines. It does not establish how ocean floor moves or the likelihood of the scenario. A model that allows loss of surface material, deformation or independent motion of part of the basin can evade the constraint.

## Where the conflict occurs

**Calculated from the maps.** With [today's plate polygons and fitted continent rotations](../models/closure.md), take a disk centred on 52°S 137.25°E on the Antarctic plate and one centred on 48.807°S 132.860°E on the Australian plate (rounded). Both can have a radius of 176 km without touching a plate edge. The rotations project their centres to the same point. The search finds an inscribed radius of 176.6 km (1.588°). Refitting only eastern Antarctica gives 181.6 km at a slightly different location. The same search in Pangea Ultima finds no overlap in this sector.

Even moving each projected centre by 1° in opposite directions would leave overlap. The [coast fits](scenarios.md) have 90th percentile mismatches of 0.23° and 0.21° in Novopangea, but those residuals do not bound rotation error or uncertainty in today's boundary. Both fits rely on the same map construction and the nominal grid coordinates. Treating the map ages as literal is another assumption.

## Shortening along the margins

**Calculated by [closure.py](../../src/antarctic_drift/closure.py).** Follow fixed pairs of coast points for 20 Myr. Negative changes mean closer. The samples along the two coasts share a single relative rotation per map.

| Measure | Novopangea | Pangea Ultima |
|---|---:|---:|
| Change between shores on today's [marker arc](scenarios.md) | −2.17° | +8.63° |
| Facing pairs shortened | 243 of 243 | 0 of 242 |
| Pair change, km (median) | −374 to −130 (−351) | +894 to +957 (+924) |
| Median km by Australian longitude, 114–120 / 120–126 / 126–132 / 132–138 / 138–144 / 144–147°E | −133 / −153 / −311 / −363 / −362 / −354 | +924 / +922 / +929 / +924 / +924 / +907 |
| Relative rotation of Australia in Antarctic coordinates | 12.40° about 60.2°N 283.9°E | 9.04° about 23.2°N 40.7°E |

**Timing sensitivity.** If present relative motion persists before a switch, what decrease in coast-pair distances is needed over the remaining time to reach Novopangea? These are conditional averages without acceleration limits.

| Years of continued motion | Median decrease (minimum) | Median rate |
|---|---:|---:|
| 0 | 351 km (130) | 1.8 cm/yr |
| 5 million | 699 km (478) | 4.7 cm/yr |
| 10 million | 1,048 km (829) | 10.5 cm/yr |
| 15 million | 1,398 km (1,183) | 28.0 cm/yr |

**Implication.** Some accommodation is required by +20 Myr. Subduction could remove Antarctic lithosphere beneath Australia or Australian lithosphere beneath Antarctica. A new trench, propagation from another boundary and deformation without a self-sustaining slab have different implications for [the initiation catalogue](trenches.md). The geometry alone cannot select among them, specify a trench length or date a switch. Any position forecast using this early Novopangea motion with intact rigid plates must change at least one of those assumptions. The result provides no basis to assign scenario weights.
