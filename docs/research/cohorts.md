# Losing a ridge label does not establish continental reversal

In the [Matthews reconstruction](../../data/SOURCES.md#reconstruction-proxies), eight pairs in a selected continental sample lost their shared ridge label within 20 Myr. **Six opened by more than 50 km in each half of that window** for all four pairs of markers. Three showed this much opening over a full 10 Myr starting with the label already absent. The same reorganisation can give different outcomes. When Greenland joined North America, the Labrador Sea stopped opening while Greenland continued to move away from Eurasia.

**Implication for Antarctica.** A count of disappearing plate boundaries would give misleading evidence for the closing of the ocean between Australia and East Antarctica. Score the motion of the original blocks separately. This result concerns a shortcut for labelling outcomes in a reconstruction. It leaves the [future maps](scenarios.md) unranked.

## Which systems entered?

[Method](../models/cohorts.md), [code](../../src/antarctic_drift/cohorts.py) and [reproduction](../../README.md#reproduce-the-past-ridge-inventory). All numbers below are calculations on the same archive. Each row starts from a past map. Count pairs of plate IDs, including oceanic plates and systems absent today. Require at least 500 km of substantial divergence. A label persists if the two IDs share any mid-ocean ridge 20 Myr later. It need not be the same ridge.

| Start, Ma | Pairs sharing ridge | Pass divergence screen | Label gone at +20 | Label present, below screen | Still pass |
|---|---:|---:|---:|---:|---:|
| 80 | 30 | 23 | 4 | 2 | 17 |
| 60 | 34 | 24 | 14 | 0 | 10 |
| 40 | 37 | 24 | 16 | 0 | 8 |
| 20 | 27 | 19 | 4 | 1 | 14 |
| 50 (overlap) | 32 | 23 | 13 | 0 | 10 |

The four main starts give 38 missing labels in 90 entries. At 250 and 1,000 km the counts are 40 in 93 and 26 in 73. Some pairs recur, and many share plates. The code lists every length. Unassignable segments sum to 222 km at 40 Ma, 2 km at 20 Ma and 893 km today; at 30 Ma, the endpoint of the overlapping check, they sum to **6,377 km**. These lengths can count both sides of a mismatch. The archive lacks a rotation for ID 925 today, affecting three present pairs outside the entering set. Treat all absences as map observations. Resolving a physical extinction requires [other evidence](fossil-ridges.md).

## Where did the original continents go?

Of 90 entries, 36 connect the selected blocks at the origin. North America–Eurasia at 80 Ma fails the prior opening test for some markers, leaving 35. Among 27 retaining the label, 26 kept opening in both intervals. North America–South America from 80 Ma slowed to 18–32 km in the second interval. Here are all eight that lost the label. Distances give the range across four marker combinations, rounded to km. The last column comes from locating the two blocks inside the endpoint polygons.

| Start, Ma | Original blocks | First 10 Myr | Next 10 Myr | Endpoint plates |
|---|---|---:|---:|---|
| 60 | India–Africa | 811–1,012 | 317–397 | Australia and Africa |
| 60 | India–Australia | 626–726 | 307–335 | Both Australia |
| 60 | India–East Antarctica | 1,169–1,254 | 656–696 | Australia and East Antarctica |
| 60 | Australia–central Lord Howe Rise | 90–103 | 0 | Both Australia |
| 40 | North America–Greenland | 20–43 | 0 | Both North America |
| 40 | North America–Iberia | 181–188 | 192–203 | North America and Eurasia |
| 40 | Greenland–Eurasia | 144–173 | 139–152 | North America and Eurasia |
| 40 | Africa–Australia | 414–440 | 472–507 | Africa and Australia |

**Timing check added after inspection.** For the last five rows the label was already gone halfway through. Three continued opening during the remaining 10 Myr. Their midpoint map at 30 Ma has 6,377 km of unmatched segments, so some missing contacts could be mapping errors. Most of that length concerns other plates: filtering the resolved ridge segments to those with one adjacent polygon gives 2,793 km each for 901 and 902, 391 km each for 802 and 818, and under 8 km combined for 301 and 101. The map shows a North America–Eurasia ridge and a Somalia–Australia ridge (709–801). The loss of direct contact can coexist with spreading elsewhere. In the rotation file 833 follows 801 from 52 Ma and 102 follows 101 from 33.1 Ma through today. Both zeros therefore reflect imposed joins.

**Sensitivity.** At 250 km the same eight labels disappear in the marker sample; at 1,000 km six disappear and four keep opening. Using 50 Ma as a start shifts the India–Australia window: 307–335 km of opening followed by 34–37 km of closing. The two blocks share a host at 40 and 30 Ma, yet their individual rotations differ. A polygon merger alone cannot establish an exact stop. Three India rows share one change of host and two Greenland rows share another. Counting them as independent trials would overstate the evidence.

**Limit.** No case cleared the sustained reversal threshold. A [geological check in Iberia](reversal-evidence.md) shows how the screen could miss convergence. The inventory reduces selection on survival to today, while retaining preservation bias and knowledge of younger history in the reconstruction. It offers no calibrated odds or independent test of [forecast skill](opening.md).
