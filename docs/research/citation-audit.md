# Citation Audit of the Preprint

This note records the second citation check on `paper/main.tex` and `paper/supporting_information.tex`. The first check matched references only against DOI metadata. This one asks whether each source supports the specific claim it is attached to. Where possible it uses the full text: open-access PDFs, author or repository copies, or publisher HTML. Where neither is available it falls back to the OpenAlex abstract. Earlier full-text checks recorded in `verification.md` were reused, not repeated. These cover Davies et al. (2018) on TPW, the LLSVPs, Section 3 and Section 4.4; Bello et al. (2014); Way et al. (2021) temperatures; and Lallemand & Arcay (2021).

## Corrections made

| Claim | Problem found | Change and source |
|---|---|---|
| Pangea Ultima cited to Scotese (2004), "A continental drift flipbook" | *Observed:* the full text covers the past 750 Myr only and has no future maps | Citation replaced with Davies et al. (2018), which constructs the Pangea Ultima scenario audited here, alongside Farnsworth et al. (2023). Bib entry removed |
| "~0.4–1.5 cm/yr across the continent in NNR-MORVEL56" | *Observed:* Argus et al. (2011, Table 1) give the Antarctic angular velocity as 65.42°N, −118.11°E, 0.250 ± 0.008°/Myr, with a plate RMS of 15.2 mm/yr. The pole's antipode (65.42°S, 61.89°E) lies at the East Antarctic coast, so speeds there approach zero. The project notes (`forecasts.md`, `verification.md`) had quoted a different pole (−65.2°, −123.6°, 0.217°/Myr) that doesn't match the table. Both notes are now corrected. No code or test used that value | Now "~0.1–1.9 cm/yr across present-day land south of 60°S, area-weighted median 1.0 cm/yr". This comes from the published angular velocity evaluated on the land mask of the Davies et al. (2020) present-day grid (82,917 quarter-degree cells, 60–88°S, polar strip excluded). The 5th–95th area percentiles are 0.37–1.70 cm/yr; the maximum, 1.93 cm/yr, is on the Antarctic Peninsula |
| "~1.2–1.4 cm/yr RMS with large uncertainty in HS3-NUVEL1A" | *Observed:* Gripp & Gordon (2002, Table 12 discussion) give the Antarctic plate an RMS velocity of 15 km/Myr. They list it among the four slowest plates relative to the hotspots, moving "slowly but significantly" | Now "among the slowest plates relative to the hotspots, with a root-mean-square velocity of ~1.5 cm/yr" |
| Chile Triple Junction "~46°15′S", and subduction "at ~1.8–2.0 cm/yr" (Cande & Leslie 1986; DeMets et al. 2010) | *Observed:* the Cande & Leslie full text was unavailable, and the abstract gives no latitude or rate. In the DeMets et al. (2010) text I could find no Antarctic–South America convergence rate | Latitude dropped. The rate is now attributed to NNR-MORVEL56: Argus et al. (2011, Table 1) give Antarctica at 65.42°N, −118.11°E, 0.250°/Myr and South America at −22.62°N, −112.83°E, 0.109°/Myr. These give Antarctic motion relative to South America of 1.77–2.02 cm/yr, nearly trench-normal (east), at 47–53°S, 75.5–76.5°W. Cited to DeMets et al. (2010) and Argus et al. (2011); Cande & Leslie (1986) is kept for the triple junction itself |
| Yoshida (2016) cited for runs that "keep Antarctica near the South Pole" | *Observed:* the Yoshida (2016) abstract confirms the Northern Hemisphere gathering of Australia, Eurasia, North America and Africa but doesn't mention Antarctica; the full text was unavailable. Yoshida & Santosh (2018, Section 4) state that "Antarctica and South America will remain almost in the present-day position even after 250 Myr" | Yoshida & Santosh (2018) added to the citation (DOI 10.1016/j.gsf.2017.09.001, metadata checked against Crossref) |
| Gorringe Bank "≥20–50 km shortening on a deep thrust inherited from a rifted margin" | *Observed:* Jiménez-Munt et al. (2010) find at least 20 km of shortening on a flat-ramp-flat thrust. They report 20–50 km only as the range of earlier estimates. The "inherited" wording wasn't checked | Now "at least 20 km of shortening on a flat-ramp-flat thrust, against earlier estimates of 20–50 km" |
| Central Indian Ocean "11–27 km shortening" (Van Orman et al. 1995; Krishna et al. 2009) | *Observed:* both figures come from Van Orman et al. (1995): 11.2 ± 2 km at 78.8°E and 27 ± 5 km at 81.5°E. Krishna et al. (2009) concerns the timing of onset | Van Orman et al. (1995) is now the source of the numbers, with Krishna et al. (2009) as "see also" |

## Checked and supported (no change)

- Farnsworth et al. (2023): every future configuration except Amasia centres on the Tropics.
- Davies et al. (2020): Amasia alone never reaches a full basin-scale resonance, unlike the other three scenarios with their super-tidal series.
- Way et al. (2021), Table 1: insolation of 1.0223 (Amasia) and 1.0260 (Aurica); 16.9 °C for Amasia with present-day topography; 20.5–20.6 °C for Aurica.
- Calvelage et al. (2025):
  - their models assimilate plate reconstructions;
  - they rank 14 viscosity profiles by correlation with the observed present-day degree-2 geoid;
  - alternative subduction histories shift modelled TPW azimuth by more than 70°.
- Forte et al. (2025): back-and-forth nudging from tomography over 70–0 Ma.
- Vaes & van Hinsbergen (2025): net TPW of about 21° at 200 Ma. Their four mantle frames include Müller et al. (2022).
- Vaes et al. (2023) plate circuit: India–Somalia over 0–59 Ma is from DeMets & Merkouriev (2021), and the circuit also uses DeMets et al. (2015) and DeMets & Merkouriev (2019).
- Granot & Dyment (2018): Macquarie microplate kinematics.
- Coltice & Shephard (2018): predictions over 10 Myr are highly sensitive to rheology and the initial state.
- Steinberger (2022): disputes Huang et al.'s strength-profile assumption, and notes that subduction initiation follows an ad hoc weakening.
- Meckel et al. (2005): about 100 km of convergence threshold.
- Seton et al. (2020): mean age 64.2 Myr.
- Robinson (2011), Marks et al. (1999), Granot et al. (2013), Eagles (2004, 2005).
- Data DOIs and licences in Open Research, checked against DataCite and Zenodo:
  - Crameri et al. SZI v1.0.0, CC BY 4.0;
  - the Vaes et al. Zenodo record, CC BY 4.0, which contains Table_S1, Table_S2 and the plate-circuit file;
  - MGDS 330177 and 329892–329894, CC BY-NC-SA 3.0 US;
  - OSF 8NEQ4, CC0;
  - Mendeley 342zcbtvw9.1, CC BY-NC 3.0.

## Reproducing the NNR-MORVEL56 speeds

From a checkout with `data/raw/davies-grids.zip`:

```sh
uv run --locked python -c "
import numpy as np
from antarctic_drift.scenarios import grids, water
land = ~water(grids(), 'amn', 0)
LA, LO = np.meshgrid(np.arange(-90, 90.25, .25), np.arange(0, 360, .25), indexing='ij')
sel = land & (LA <= -60) & (LA > -88)
la, lo = np.radians(LA[sel]), np.radians(LO[sel])
p = np.radians([65.42, -118.11])
w = np.radians(0.250) * np.array([np.cos(p[0])*np.cos(p[1]), np.cos(p[0])*np.sin(p[1]), np.sin(p[0])])
r = 6371 * np.column_stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)])
v = np.linalg.norm(np.cross(w, r), axis=1)
wt = np.cos(la); o = np.argsort(v); c = np.cumsum(wt[o]) / wt.sum()
print(v.min(), v.max(), [v[o][np.searchsorted(c, q)] for q in (.05, .5, .95)])
"
```

## Sources

Argus, Gordon & DeMets (2011), https://doi.org/10.1029/2011GC003751. Gripp & Gordon (2002), https://doi.org/10.1046/j.1365-246X.2002.01627.x. Yoshida & Santosh (2018), https://doi.org/10.1016/j.gsf.2017.09.001. Scotese (2004), https://doi.org/10.1086/424867. Jiménez-Munt et al. (2010), https://doi.org/10.1029/2009TC002458. Van Orman et al. (1995), https://doi.org/10.1016/0012-821X(95)00061-G. The remaining sources are as listed in `paper/references.bib`.
