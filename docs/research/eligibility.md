# How many plate systems could host a held-out 10 Myr forecast test?

**Assessment.** Nine of the 13 archive groups below have dates suitable for a forecast trial. At most **one** candidate remains after excluding systems exposed in earlier comparisons or linked to the development ridge. Australia–Lord Howe Rise contributes one time window, has repeated surveys and appears in the [past ridge inventory](cohorts.md). No system here qualifies as a verified independent holdout. This is too little evidence to compare forecast regions at matched coverage. The search therefore turned to [physical constraints](footprint.md).

**Scope.** This small screen covers the listed [GSFML Hellinger archives](https://www.soest.hawaii.edu/PT/GSFML/HELL/index.html) and DeMets' Somalia–Antarctica series. The [Vaes circuit](india-lineage.md) and global comparisons have already exposed the Indian Ocean paths, including India–Somalia. The counts depend on the 8–12 Myr tolerance and assumed chron edges. Other archives or a different horizon could give more candidates.

Labels: **[obs]** read from a cited file or text; **[inf]** my inference. Nothing was scored, and no rotation was fitted. Geodetic data and paleomagnetic poles or latitudes were not opened.

## Atlantic follow-up: exposure before any pick fits

**Observed metadata.** Three further MGDS catalogues list magnetic reversals plus fracture zones: [Eurasia–North America](https://doi.org/10.26022/IEDA/329892) and [Nubia–North America](https://doi.org/10.26022/IEDA/329893) to ~20 Ma, [Nubia–South America](https://doi.org/10.26022/IEDA/329894) to ~34 Ma. All list CC BY-NC-SA 3.0 US. The records describe observations used to estimate published rotations. Only metadata checked here. These datasets are outside the 13 groups counted above.

**Shared evidence.** Filter [Vaes Table S1](../../data/SOURCES.md#paleomagnetic-coverage) by columns C, H and K. Rows 5–25 and 142–162 cite DeMets et al. (2015) for 101–714 and 301–101. [That analysis](https://doi.org/10.1093/gji/ggv277) combines the two North Atlantic motion sequences and smooths them. Rows 68–104 for 201–701 cite [DeMets and Merkouriev (2019)](https://doi.org/10.1093/gji/ggz087), whose South Atlantic fit uses 37 reversals. The [historical comparison](turn-scale.md) already uses this circuit. The [opening tests](opening-lineage.md) also cover two of the three pairs, with different sources.

**Implication.** Treat all three as exposed at the plate history level. A separate test on survey measurements might still constrain the resolution of velocity changes. Verify identifiers, duplicates, interpretation and smoothing before treating a survey as separate. Published finite rotations could already incorporate younger observations.

## Eligibility rule

A **triple** (a, b, c) requires inputs for three direct finite rotation fits of the same system at chron ages a > b > c. Only fits at a and b could inform the prediction. The prior stage a→b must be at least 2 Myr long. The target c must lie 8–12 Myr after the origin b. Compare the position of a continental interior in the other plate's coordinates with continuing the prior motion. Count dates before checking whether each fit is identifiable, uses only available information or has an appropriate marker. **Disjoint windows** counts the maximum set of triples with mutually disjoint spans [c, a]. Repeated profiles can still correlate these windows.

Ages are GTS2012 young or old edges from the [GMT GSFML tables at 45f21ec](https://github.com/GenericMappingTools/gmt/tree/45f21ec825627ec881c3e7dd590b53e2d20d28e5/src/gsfml) (`Chron_Normal.h` aligned row-wise with `GST2012n.h`), as in [data sources](../../data/SOURCES.md#marine-relative-motion). DeMets uses its own GTS20 ages from [Table 1](https://doi.org/10.1093/gji/ggab107). Archives that label chrons without y/o (Gaina 2002, Müller 1999) are counted at both edges.

## Counts

| System | Source | Candidate fits | Triples | Origins | Disjoint windows | Exposure in this project | Disposition |
|---|---|---:|---:|---:|---:|---|---|
| ANT–AFR, SWIR | Cande & Patriat T2 | 12 | 45 | 7 | 2 | Development set in [ridge hindcasts](ridge.md) | Excluded: exposed |
| ANT–CAP, SEIR | Cande & Patriat T3 archive | 16 | 111 | 11 | 3 | 58–83 Ma fits enter the Vaes path in the [historical comparison](india-lineage.md) | Excluded: shares Antarctica, authors and three-plate closure with the development ridge |
| ANT–AUS | Whittaker 2007 (QZB omitted as tentative) | 8 | 18 | 4 | 2 | C20o in [rotation sources](rotation-sources.md); Matthews knots in [opening tests](opening.md) | Excluded: exposed, and it is the forecast's own system |
| SOM–ANT–IND (three-plate) | Cande et al. 2010 | 14 | 76 | 9 | 2 | In Matthews' Indian and 802–701 paths ([lineage](india-lineage.md), [opening](opening-lineage.md)) | Excluded: exposed; shares SWIR picks with the development set |
| AUS–LHR, Tasman Sea | Gaina et al. 1998 | 9 | 7 | 3 | 1 | C25y, C31y, C33y enter `matthews.rot` (plate 833); outside the [21 sampled pairs](../models/turns.md) | **Partly exposed candidate** |
| AUS–LP, Louisiade | Gaina et al. 1999 | 4 | 0 | 0 | 0 | — | Excluded: spans 8.5 Myr |
| MBL–ANT–AUS (three-plate) | Granot et al. 2013 | 4 | 0 | 0 | 0 | [Adare](adare.md), [Ross Sea](ross-sea.md) | Excluded: spans 9.1 Myr |
| AUS–ANT–MBL, MCQ–ANT | Granot & Dyment 2018 | 2 | 0 | 0 | 0 | As above | Excluded: one fit per pair |
| ANT–AUS full fit | Williams et al. 2011 | 2 | 0 | 0 | 0 | — | Excluded: full fit and C34y only |
| ANT–SOM, SWIR | DeMets et al. 2021 | 44 | 1936 | 32 | 4 | [Archive audit](demets.md) only; also the Vaes source back to 51.7 Ma | Excluded as published (joint fits, below); a magnetic-only refit would be a later time window of the development ridge, not a new system |
| EUR–NAM | Gaina et al. 2002 | 11 | 27–28 | 5–6 | 2–3 | Source of Matthews 301–101 knots used in [opening](opening.md) and [turn](../models/turns.md) comparisons | Excluded: exposed |
| NAM–AFR | Müller et al. 1999 | 15 | 50–61 | 7–8 | 3–4 | Matthews Atlantic legs ([lineage](india-lineage.md)), turn comparison | Excluded: exposed; shares Africa with the development ridge |
| SAM–AFR | Müller et al. 1999 | 13 | 21–30 | 4–5 | 2–3 | Matthews 201–701 in [opening](opening.md) | Excluded: exposed; shares Africa |

Ranges give the young and old edge assumptions. **[obs]** The Gaina 2002 picks contain a third flank (Greenland) only at chrons 20–22; elsewhere they are two-plate. **[obs]** The Müller 1999 and Gaina 1998/2002 archives hold picks only, without model files, so their rotations would have to be refitted with the [local Hellinger code](../models/hellinger.md).

**Plate-disjoint maximum.** [inf] Among the nine rows with triples, at most four share no plate with each other. Each row uses at least one of AUS, NAM, AFR or ANT. An example is AUS–LHR, EUR–NAM, SAM–AFR and ANT–CAP. Even AUS–LHR shares Australia with the Australia–Antarctica question itself.

## Decisive checks

**DeMets rotations import younger information.** [obs] DeMets et al. Table 1 and §3.1 describe joint fits using fracture zone information across all ages. [inf] Forecast starts can therefore use younger segments. The [archive audit](demets.md) details the smoothing and options for refitting with older data alone. Even a clean refit tests later behaviour of the development ridge.

**Australia–Lord Howe Rise is one correlated window.** [obs] All seven triples lie inside 74.3–57.1 Ma, from origins C32y, C31y and C30y to targets C27o, C26o and C25y. [obs] `matthews.rot` sets LHR–AUS to zero rotation from 52.0 Ma, citing Gaina et al. 1998, so the windows end about 5 Myr before cessation. [obs] Cruise labels (seventh field of each pick row) are heavily shared. For example 21 of C32y's 21 cruises recur at C31y, and 60 of 66 C26o target picks lie on cruises also used at the C31y origin. Only one exact location recurs across chrons (C25y and C26o). [inf] Errors in origin and target fits will be correlated along profiles, as on the [SWIR](marine-lineage.md). [inf] The basin is known to die soon after the target ages. Any persistence-versus-decay contrast there is a single example of a dying ridge, not an independent rate. The archive readme states that the picks constrain LHR relative to fixed Australia. The paper's title describes 13 pieces; whether LHR is rigid across the window is unverified here. Three refitted rotations could be checked against the Matthews rows at 55.9, 67.7 and 73.6 Ma.

**Smoothing, chron edges and repeated profiles.** [obs] All GSFML archives are per-chron Hellinger inputs. Within-system overlap of picks was checked only for AUS–LHR above and for the SWIR in [marine lineage](marine-lineage.md). [obs] Gaina 1998 uses `geosat` (altimetry) as a cruise tag in all chrons C29y–C33y; these fracture zone traces are presumably one dataset reused across chrons [inf]. Chron-edge choice changes the Atlantic counts by up to one disjoint window.

**Edge sensitivity.** The script uses 71.449 Ma for the abbreviated C32y as in the [SWIR audit](marine-lineage.md), and fixes C34 at its young edge. These assignments are provisional outside that audit. Replacing 71.449 with 71.939 throughout gives eight Tasman triples, still one window. The DeMets marine reversal dates are distinct from the reserved paleomagnetic latitude targets.

## Reproduce

The DeMets, Cande & Patriat, Whittaker, Granot and Gaina 2002 inputs are pinned in [data sources](../../data/SOURCES.md). Additional GSFML inputs for the inventory and Tasman profile check follow. Licences unconfirmed, no redistribution.

| Archive | SHA-256 |
|---|---|
| [Müller et al. 1999](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Muller++_1999_SedBasinWorld.hellinger.zip), [paper](https://doi.org/10.1016/S1874-5997(99)80036-7) | `e8fb6f4a24388319e3a5a04b2b289f48286d67a8c28a1d461497b5fafa05bcf6` |
| [Cande et al. 2010](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Cande++_2010_GJI.hellinger.zip), [paper](https://doi.org/10.1111/j.1365-246X.2010.04737.x) | `f23e274a63b2727f48f26752abeb7409d7e73d320e7870b057dd54fcfba1d46a` |
| [Gaina et al. 1998](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_1998_JGR.hellinger.zip), [paper](https://doi.org/10.1029/98JB00386) | `517aaeecbd58dc9f12e1245c011253a1cff24a328d8b5dd3e5039a79eb880c56` |
| [Gaina et al. 1999](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_1999_JGR.hellinger.zip), [paper](https://doi.org/10.1029/1999JB900038) | `48365589e45645c42eb3895be9c80e17e5552b9f6f6fd0a3fea2d7bf2f288aa7` |
| [Williams et al. 2011](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Williams++_2011_Tectonics.hellinger.zip), [paper](https://doi.org/10.1029/2011TC002912) | `75a1477ad317b0d2cf4da050ce1606c1163ad5842f7a5fe7be79c04a43077463` |

Chron lists come from the archive file names (`unzip -Z1`), and for DeMets from Table 1, matching the 44 reversal labels in the MGDS files. The counts run with `python3` and no dependencies:

```python
from itertools import combinations

Y = dict(c5=9.786, c6=18.748, c8=25.099, c13=33.157, c18=38.615, c20=42.301, c21=45.724, c22=48.566,
         c24=52.620, c25=57.101, c30=66.398, c31=68.369, c32=71.449, c33=74.309, c34=83.640)
O = dict(c5=11.056, c6=19.722, c8=25.987, c13=33.705, c18=40.145, c20=43.432, c21=47.349, c22=49.344,
         c24=53.983, c25=57.656, c30=68.196, c31=69.269, c32=73.649, c33=79.900, c34=83.640)
SYSTEMS = {
    'SWIR CP15': dict(C34y=83.640, C33o=79.900, C33y=74.309, C32Ay=71.449, C31y=68.369, C28y=63.494,
                      C26y=58.959, C24o=53.983, C23o=51.833, C22o=49.344, C21o=47.349, C20o=43.432),
    'SEIR CP15': dict(C34y=83.640, C33o=79.900, C32y=71.449, C31y=68.369, C30y=66.398, C29o=65.688,
                      C28y=63.494, C27y=62.221, C26y=58.959, C25y=57.101, C24o=53.983, C23o=51.833,
                      C22o=49.344, C21o=47.349, C20o=43.432, C20y=42.301),
    'ANT-AUS W07': dict(C34y=83.640, C33o=79.900, C32y=71.449, C31o=69.269, C27y=62.221, C24o=53.983,
                        C21y=45.724, C20o=43.432),
    'SOM-ANT-IND C10': dict(C29o=65.688, C28y=63.494, C27y=62.221, C26y=58.959, C25y=57.101, C24o=53.983,
                            C23o=51.833, C22o=49.344, C21o=47.349, C21y=45.724, C20o=43.432, C20y=42.301,
                            C18o=40.145, C13o=33.705),
    'AUS-LHR G98': dict(C33y=74.309, C32y=71.449, C31y=68.369, C30y=66.398, C29y=64.958, C28y=63.494,
                        C27o=62.517, C26o=59.237, C25y=57.101),
    'AUS-LP G99': dict(C27o=62.517, C26o=59.237, C25y=57.101, C24o=53.983),
    'MBL-ANT-AUS G13': dict(C18o=40.145, C16y=35.706, C13o=33.705, C12o=31.034),
    'SOM-ANT D21': dict(enumerate([0.773, 1.775, 2.595, 3.596, 4.187, 5.235, 6.023, 6.727, 7.537, 8.125,
        9.105, 9.786, 11.056, 12.474, 13.739, 14.609, 15.974, 17.235, 18.007, 18.636, 19.535, 21.806,
        23.318, 24.459, 25.987, 27.439, 28.278, 29.183, 30.977, 33.726, 35.102, 35.774, 36.573, 38.398,
        40.073, 41.105, 42.196, 43.450, 46.235, 47.760, 48.878, 49.666, 50.767, 51.724])),
}
for label, edge in (('young', Y), ('old', O)):
    pick = lambda names: {n: edge[n] for n in names.split()}
    SYSTEMS[f'EUR-NAM G02 {label}'] = pick('c34 c33 c31 c25 c22 c21 c20 c18 c13 c6 c5')
    SYSTEMS[f'NAM-AFR M99 {label}'] = {**pick('c34 c32 c30 c25 c24 c22 c21 c20 c18 c13 c8 c6 c5'),
                                       'C33o': 79.900, 'C33y': 74.309}
    SYSTEMS[f'SAM-AFR M99 {label}'] = {**pick('c34 c32 c30 c25 c24 c21 c18 c13 c8 c6 c5'),
                                       'C33o': 79.900, 'C33y': 74.309}

for name, ages in SYSTEMS.items():
    fits = sorted(ages.items(), key=lambda kv: -kv[1])
    ts = [(a, b, c) for a, b, c in combinations(fits, 3) if a[1] - b[1] >= 2 and 8 <= b[1] - c[1] <= 12]
    windows = []
    for t in sorted(ts, key=lambda t: t[0][1]):
        if not windows or t[2][1] > windows[-1][0][1]:
            windows.append(t)
    print(name, len(ages), len(ts), len({t[1][0] for t in ts}), len(windows))
```

Output columns: fits, triples, origins, disjoint windows. Granot & Dyment 2018 and Williams 2011 have two fits each and need no calculation.
