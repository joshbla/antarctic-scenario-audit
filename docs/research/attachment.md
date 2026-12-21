# Which disks have evidence against rigid attachment?

**Assessment.** Two Australian disks include the Macquarie sector, where marine evidence supports separate motion. Two larger disks reach into the seismically active South Tasman Sea. Excluding the first two still leaves a [conditional position constraint](limits.md). Excluding all four removes the guarantee for unrestricted orientation. How much material to release is the most consequential judgment here. An earthquake inside a disk cannot justify assuming its entire area will detach.

Use the [17 pairs](../../src/antarctic_drift/footprint.py) in order, numbered from 1. Calculations use the same open disks as the [original test](../models/footprint.md). Other evidence comes from marine studies and earthquakes. Individual observations may have informed the outlines or more than one study.

## Macquarie and the South Tasman Sea

**Marine interpretation.** [Cande & Stock](https://doi.org/10.1111/j.1365-246X.2004.02224.x) distinguish Macquarie from Australia. [Granot & Dyment, Table 1](https://www.nature.com/articles/s41467-018-05270-w/tables/1) give a 6 Ma reconstruction of Macquarie relative to Australia of 5.28° about 54.57°S 150.63°E. They correct the northern Balleny picks for that motion. The [archive check](adare.md) limits how closely the published fit can be replicated.

**Calculation.** The Australian disks centred at 56°S 150°E (row 1) and 55°S 152°E (rows 10 and 11) have radii 1.40° and 2.76°. Four of the five northern C8o picks in section 17 of the [Granot archive](../../data/SOURCES.md#ross-sea) fall inside the second disk. The pole lies 1.47° and 0.90° from the respective centres. Applying the finite rotation there gives only 15 and 9 km of displacement. That calculation assumes each centre follows Macquarie. Neither number sets a future limit. The sensitivity test removes both disks because they span the same sector near the Tasman and Balleny corridors.

**Seismic evidence and inference.** [Hayes et al.](https://doi.org/10.1016/j.tecto.2008.09.024) and [Robinson](https://doi.org/10.1111/j.1365-246X.2011.05092.x) discuss the large South Tasman earthquake on a fossil fracture zone. A location of 49.31°S 161.35°E falls 6.65° from 47°S 152°E (rows 15–16, radius 7.61°), and 7.91° from 47°S 150°E (rows 12 and 14, radius 7.58°). Only the former contains that epicentre. Both disks reach about 54.6°S near the Australia–Macquarie transition. The broader screen removes both. A defensible alternative could retain their northern interiors.

## Southeast Indian Ridge and West Antarctica

**Central flanks.** Seven of the ten local comparisons (rows 2–7 and 9) use Antarctic disks of radius 1.04°–2.20° that reach a mapped edge. Three of those centres lie near 124–125°E. [Marks et al., abstract](https://doi.org/10.1029/1998JB900075) reconstruct increasing numbers of propagating rifts and fracture zones in and around the Australian–Antarctic Discordance (120–128°E) since 19 Ma. This motivates testing loss near the axis. The propagation rate along the ridge would not by itself tell how far across the ridge crust transfers. There is no measured 20 Myr buffer for the disks here.

**Western sector.** Antarctic rows 11–13 lie in the Ross, Amundsen and Bellingshausen sectors, with centres at 71°S 204°E, 67°S 255°E and 63°S 252°E. Releasing these disks tests renewed motion relative to the East Antarctic marker. [Ross Sea evidence](ross-sea.md) includes magnetic misfits of 45–60 km for older anomalies in the Balleny corridor and much smaller sums of horizontal extension on mapped faults. The distances apply to different places and intervals. The observations fail to resolve continued plate-scale motion after about 11 Ma. This screen tests a possibility, with weaker evidence for removal than at Macquarie.

## Reproduction and limits

The [tests](../../tests/test_attachment.py) check the distances, archive picks and positions, using `granot18.zip` from the [Adare instructions](../../README.md#reproduce-the-adare-forecast-and-balleny-archive-check). They also find 263 out of 433 Müller Antarctic polygon vertices within 0.01° of Bird's boundary. That degree of agreement gives reason to suspect shared mapping. Count it as one geometric constraint. Exact source ancestry remains unresolved. Granot & Dyment's table and the archive were checked directly. The Cande, Hayes and Robinson interpretations rely on abstracts and secondary descriptions. None of these observations establishes the future integrity of the other disks.
