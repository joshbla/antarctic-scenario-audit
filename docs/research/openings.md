# Openings: where this project could beat the current state of the art

Scouting report. See `docs/research/verification.md` for the attribution of Antarctic margin subduction to the Amasia section of Davies et al., limitations of the mantle predictability estimate and other corrections. The global polar path and relative plate circuits can share observations with the reconstructions; see `docs/research/coverage.md` before interpreting a test as independent.

Phase 1 scouting report. It ranks specific places where an approach built on wide literature reading, fast code, many model variants, careful uncertainty bookkeeping and hindcasting could plausibly produce a better forecast of Antarctica's future position than the published scenarios, or a defensible piece of one. The existing scenarios themselves are covered in `forecasts.md` and the data and tools in `data-and-tools.md`; this report touches both only where an opening depends on them.

Labels used throughout:

- **Evidence**: stated in the cited source (abstract or text read for this report).
- **Inference**: my reasoning from cited evidence; not stated by the source.
- **Speculation**: plausible but not yet supported; needs checking.

Sources were read through abstracts, open-access PDFs or publisher pages. Where only a search snippet or abstract was seen, that is noted. Nothing from the unchecked AI chat that motivated the project (not included in this repository) is relied on.

## Summary ranking

| Rank | Opening | Feeds central goal | Free-resource feasibility | Already done? |
| --- | --- | --- | --- | --- |
| 1 | Hindcast benchmark for long-range plate forecasting methods, scored on paleolatitude | Defines "better"; prerequisite for everything else | High | Partly (convection models over 10–30 Myr; synthetic twin experiments). Not found for the scenario-building methods |
| 2 | Calibrated probabilistic forecast of Antarctica's latitude with a stated skill horizon | Directly is the goal | High once 1 exists | Not found |
| 3 | True polar wander as an explicit, calibrated component of Antarctica's latitude | Direct: TPW moves Antarctica's latitude without any plate motion | High | TPW history is well studied; not found folded into a future forecast |
| 4 | Subduction-initiation hazard model for Antarctica's margins | Direct: the scenarios' main free assumption | Medium | Mechanics and databases exist; no calibrated hazard for Antarctica found |
| 5 | Physical-plausibility audit of the existing scenarios | Indirect but cheap and publishable as a section | High | Not found for future scenarios; the method exists for past reconstructions |
| 6 | Predictability horizon and the long-horizon cutoff | Needed for "how far ahead it can be trusted" | Medium | Partly (one estimate for convection models) |
| 7 | Torque-balance account of what drives Antarctica | Supplies physical priors for 2 and 4 | Medium | Tools exist; Antarctica-specific forward use not found |
| 8 | Full mantle-convection or data-assimilation forecast | Direct in principle | Low on a laptop | Taken by specialist groups, with discouraging skill results |
| 9 | Reconciling present-day Antarctic motion estimates (GPS, geology, hotspot frames) | Initial condition only | High | Active field; small effect at 100 Myr scale |

The core argument for the top of the list: nobody appears to have measured whether any method used to build future-supercontinent scenarios has forecasting skill, and the one physics-based skill test that exists is discouraging beyond 10 Myr. A project that first builds that scorecard, then builds a forecast that beats simple baselines on it, would be offering something the field does not currently have.

## The constraints that shape every opening

These are the findings that most limit what any forecast can claim. They should frame Phase 2.

1. **Deterministic mantle-convection forecasts lose skill within about 100 Myr.** Evidence: twin experiments on 3D spherical convection models give a Lyapunov time of 136 ± 13 Myr in the most Earth-like, optimistic case, and with ~5% initial-condition error a predictability limit of about 95 Myr; the authors note error growth could produce unrealistic structures over timescales shorter than Pangea's dispersal (Bello et al. 2014, G-Cubed, doi:10.1002/2014GC005254).
2. **Free-running convection models already go wrong over 10 Myr when tested on real Earth history.** Evidence: Coltice & Shephard (2018, GJI, "Tectonic predictions with mantle convection models", HAL hal-02327174) ran fully dynamic models from 30 and 10 Ma to the present without imposed plates and found "errors in kinematic predictions are substantial", sensitive to rheology and initial temperature, although instantaneous flow calculations reproduced plate boundaries and velocities well. This is the closest thing to a hindcast of a physics-based plate forecaster that I found.
3. **The supercontinent cycle is not regular.** Evidence: convection models with plate-like behaviour show only a "statistical cyclicity" whose characteristic period is "hidden in immense fluctuations between different cycles that arise from the chaotic nature of mantle flow" (Rolf, Coltice & Tackley 2014, GRL, doi:10.1002/2014GL059595). Inference: a single-story scenario 200–250 Myr out is not a forecast in the statistical sense; at best it is one draw.
4. **Absolute (mantle-frame) motion is the least certain part of plate history.** Evidence: alternative absolute plate-motion models differ most between ~200/140 and 100 Ma (Shephard et al. 2012, EPSL, as described in its abstract); uncertain reference-frame motions propagate into kinematic reconstructions (Iaffaldano 2017, EPSL, abstract only). The 1-billion-year mantle frame of Müller et al. (2022, Solid Earth, doi:10.5194/se-13-1127-2022) is built by optimising "tectonic rules" (net rotation below 0.25°/Myr, trench motion within about ±2 cm/yr since 320 Ma). Inference: any hindcast that scores longitude against this frame partly scores the rules used to build it (see Opening 1).
5. **Latitude is the quantity that matters most for Antarctica, and paleomagnetism measures it independently of longitude.** Inference from the project goal (polar versus temperate Antarctica) plus standard paleomagnetic method. This is what makes Opening 1 feasible without the circularity in point 4.

## Opening 1: a hindcast benchmark for long-range plate forecasting

**What exists.** The future scenarios are constructed, not tested. Evidence: Davies, Green & Duarte (2018, Global and Planetary Change, doi:10.1016/j.gloplacha.2018.07.015; accepted manuscript at research.bangor.ac.uk) rebuilt Pangea Ultima, Novopangea, Aurica and Amasia "using GPlates, in a novel and standardised way" from a common present-day setup, and describe them as end-members, acknowledging that "modelling the future has limitations and assumptions". I found no paper that applies any of these construction methods (extrapolating present motions, adding subduction where rules suggest it, orthoversion, introversion, extroversion) from a past state and scores the result against what actually happened. The skill tests that do exist are for convection models: Coltice & Shephard (2018), 30 Myr and shorter, real Earth; Bello et al. (2014), synthetic twins; and a 2024 preprint (Forte et al., doi:10.21203/rs.3.rs-5397333/v1, abstract only) reporting that a tomography-based back-and-forth nudging convection model matches paleomagnetic constraints on Cenozoic TPW over 70 Myr.

**The edge.** Writing many forecasting methods as code and running them from dozens of start times is mechanical work at scale, which agents do well. Specialists have the reconstructions but have not, as far as I can find, framed them as a forecast-verification dataset.

**What a result looks like.** A table of skill scores (great-circle error and paleolatitude error versus lead time, 10–300 Myr) for a ladder of methods, starting with the baselines every forecast must beat:
- persistence of the present Euler pole (constant angular velocity);
- stationary (Antarctica does not move in the mantle frame), motivated by the classic observation that a plate bounded by ridges can be near-stationary over hotspots (Burke & Wilson 1972, Nature 239:387, for Africa);
- climatology (draw from the long-run distribution of continental latitudes);
- then the rule-based methods used in the published scenarios, and the project's own model.

Start states can be taken from the Merdith et al. (2021) 1-billion-year reconstruction and the Müller et al. (2022) mantle-frame model (availability to be confirmed in `data-and-tools.md`). Pangea's breakup at ~180 Ma (date as given in Rolf et al. 2014) is the hardest and most informative test case: could a method standing at 220 Ma have forecast the dispersal that followed?

**How it feeds the goal.** It is the project's definition of "better" (a forecast must be checked against something outside itself, such as hindcasting known plate motions), and it gives the forecast an empirical horizon.

**Checking against something outside itself.** Score paleolatitude against paleomagnetic apparent polar wander paths, which are measured independently of the mantle reference frame and of the tectonic rules. Evidence: Vaes et al. (2025, AGU Advances, doi:10.1029/2024AV001515) used a global APWP since 320 Ma "corrected for age bias and with improved uncertainty quantification". Score longitude only with the caveat in constraint 4, and preferably against several frames.

**Weaknesses to state honestly.** Inference: Earth provides only one history, so start times overlap and are not independent; the effective sample size for 200 Myr leads is small (roughly one Pangea cycle since 320 Ma, more with the less certain pre-Pangea record). The past may not represent the future (the oceanic lithosphere and mantle cool secularly; Huang et al. 2022 argue this changes how supercontinents assemble, see Opening 8). Reconstructions older than ~200 Ma lack preserved ocean floor (constraint noted in Bello et al. 2014 citing earlier work, and in the TEMPO project description, CORDIS 838535).

## Opening 2: a calibrated probabilistic forecast of Antarctica's latitude

**What exists.** Evidence: the published scenarios are narrative end-members (Davies et al. 2018). Antarctica's average speed differs by more than an order of magnitude across them in that paper's standardised versions (East Antarctica 3.7, 4.9, 2.9 and 0.2 cm/yr for Pangea Ultima, Novopangea, Aurica and Amasia; Davies et al. 2018 accepted manuscript, velocity table). I found no probabilistic forecast of Antarctica's position.

**The edge.** Uncertainty bookkeeping: combining several uncertain ingredients (motion persistence, the chance and timing of subduction attaching to the plate, TPW, frame uncertainty) into one ensemble and calibrating its spread on the Opening 1 benchmark.

**What a result looks like.** A probability distribution of Antarctica's centroid latitude (and coarser position) at, say, 50, 100, 200 and 500 Myr, with reliability diagrams from hindcasts, plus a statement of the lead time at which the forecast is no better than climatology. A headline like "probability Antarctica's centroid leaves the polar circle within 200 Myr" would be new. Speculation: the forecast may turn out to collapse to climatology quickly; that would itself be a publishable, honest result, because the current literature presents confident-looking maps 250 Myr out.

**Feasibility.** High. Kinematic ensembles in pyGPlates or plain spherical geometry run in minutes on a laptop.

**External check.** Calibration on Opening 1 hindcasts; agreement with independent paleomagnetic latitude history. Agreement with the published scenarios is not evidence.

## Opening 3: true polar wander in Antarctica's future latitude

**What exists.** Evidence: Vaes et al. (2025) find large (>10°) but slow TPW since 320 Ma, about two roughly orthogonal equatorial axes: a ~24° Triassic–Jurassic oscillation about an axis near 15°W ("close to the present-day TPW axis at ~10°E"), and a smaller (~6–10°) oscillation about ~85°E over the past ~80 Ma and between 260 and 320 Ma; they find no evidence for proposed fast (>1°/Myr) TPW events, and propose calibrating convection models against reconstructed TPW. Forte et al. (2024 preprint) report convection-driven TPW matching paleomagnetism over 70 Myr. Orthoversion links supercontinent position to the TPW axis and the subduction girdle (Mitchell, Kilian & Evans 2012, Nature 482:208).

**The edge.** Cross-field connection. Plate-forecast scenarios are built in a mantle or hotspot frame, but climate-relevant latitude is relative to the spin axis, so it equals plate motion plus TPW. Inference: TPW of 10–25° over 100+ Myr is comparable to Antarctica's whole plate motion over the same time at today's slow speed (about 1.5 cm/yr rms in the hotspot frame, Gripp & Gordon 2002, GJI 150:321, which lists Antarctica among the slowest plates; 1.5 cm/yr for 100 Myr is ~1,500 km, ~13.5° of arc). Whether each published scenario includes TPW is for `forecasts.md` to confirm; if they mostly do not, this is a concrete omission.

**What a result looks like.** A stochastic TPW component calibrated on the 320 Myr record (amplitude, rate, axis-switching statistics), added to the Opening 2 ensemble, plus a sensitivity result: how much of the spread in Antarctica's future latitude comes from TPW versus plate motion. Inference: because the TPW axis has stayed equatorial and near either ~0–15° or ~85°E, a polar Antarctica would be displaced along predictable meridians; that is a falsifiable structural prediction rather than a free parameter.

**Feasibility.** High: published APWPs and frames, plus arithmetic on rotations.

**External check.** Hindcast the TPW component on the paleomagnetic record (fit on part, test on the rest).

## Opening 4: a subduction-initiation hazard model for Antarctica

**What exists.** Evidence: about 85% of Antarctica's ~10,000 km of continental margin is rifted (passive), and ~1,200 km was converted from active to passive after ridge–trench collision along the Antarctic Peninsula (Gohl 2008, IGC abstract, AWI epic 18671). Small active pieces remain: the Antarctic plate subducts beneath South America south of the Chile Triple Junction (search-snippet level evidence from a figure caption, ResearchGate; to be confirmed), and at the South Shetland Trench the remnant Phoenix plate's subduction "appears to be ceasing" (USAP project p0010498 description). Passive-margin subduction initiation generally needs external forcing and is easiest for young lithosphere, according to the numerical literature (Nikolaeva et al. and review abstracts seen in search; Marques et al. 2013, Tectonophysics, argue topographic forcing is required). Subduction initiation has two recognised modes, spontaneous and induced (Stern & Gerya 2018, Tectonophysics 746:173). A community database of initiation events exists (Crameri et al. 2020, Nature Communications 11:3750), and a review analyses "70 Cenozoic sites" (title as seen; I believe this is Lallemand & Arcay 2021, Earth-Science Reviews, not verified). Subduction is spreading into the Atlantic from the Gibraltar and Scotia arcs (Duarte et al. 2013, Geology; Duarte et al. 2024, Geology, supplement seen; van de Lagemaat et al. 2021, Earth-Science Reviews, on Scotia initiation). Plume-induced initiation is another proposed route (Gerya et al. 2015, Nature 527:221; Baes et al. 2021).

**Why it matters.** Inference: the scenarios differ for Antarctica largely because they assume different subduction futures. In Davies et al. (2018), subduction "continue[s] to propagate along the Antarctic ... margins" in Aurica, a "large-scale subduction system" is "likely" along Antarctica's coasts in Amasia, and Antarctica drifts north in the others. Zahirovic et al. (2015, EPSL 418:40) found plates with more than 25% cratonic area have median rms speeds of ~2.8 cm/yr, the slowest plates have "little to no subducting part of plate perimeter", and the fastest are bounded by subduction zones. So whether and when a slab attaches to the Antarctic plate is plausibly the single biggest switch in its future.

**The edge.** Turning qualitative mechanics plus an event database into a calibrated hazard: rates of initiation per unit margin length as a function of lithosphere age, margin type, proximity to existing trenches (subduction tends to propagate along strike, as in the Scotia and Gibraltar cases), plume proximity and stress state. Reading across the mechanics, database and regional geology literatures is the agent strength here.

**What a result looks like.** A time-dependent probability that the Antarctic plate acquires a slab of a given length along each margin segment, with the most likely loci (Scotia arc propagation, the South Shetland remnant, the old Weddell Sea margin are candidates; speculation until analysed).

**Feasibility.** Medium. The database is public; the event count is small, so the hazard will be wide.

**External check.** Out-of-sample in time: fit on part of the Mesozoic–Cenozoic record of initiation events and check against the rest; compare predicted with reconstructed trench lengths in Opening 1 hindcasts.

## Opening 5: a physical-plausibility audit of the existing scenarios

**What exists.** Evidence: Clennett et al. (2023, Scientific Reports 13:10191) built an algorithm computing slab pull, ridge push and mantle drag for any topologically closed reconstruction and evaluating residual torques; residuals are tiny for the present day but can match driving torques back in time, flagging geodynamically implausible reconstructions. Zahirovic et al. (2015) and Müller et al. (2022) give empirical ranges for plate speed by continental fraction, net lithospheric rotation and trench migration. I found no application of these tests to future scenarios.

**The edge.** Cheap, mechanical and immediately quantitative. Inference from numbers already cited: in three of Davies et al.'s four standardised scenarios East Antarctica must average 2.9–4.9 cm/yr for ~250 Myr, roughly two to three times its present hotspot-frame rms speed (Gripp & Gordon 2002) and at or above the ~2.8 cm/yr median for strongly cratonic plates (Zahirovic et al. 2015), which those data associate with attached subduction. The reference frame of the Davies velocities needs confirming before this comparison is relied on.

**What a result looks like.** A scorecard showing which scenario elements violate empirical kinematic and force-balance constraints, and by how much. This is not a forecast, but it is a defensible, independent critique section for the paper, and it produces priors for Opening 2.

**Feasibility.** High, if the Davies et al. GPlates files or equivalent are obtainable (to be confirmed by `data-and-tools.md`).

**External check.** The constraints come from past reconstructions, not from the scenarios.

## Opening 6: the predictability horizon and the long-horizon cutoff

**What exists.** Evidence: the ~95 Myr predictability limit for convection models (Bello et al. 2014). For the far end, Earth's climate may stay safe from water loss and runaway greenhouse "for at least another 1.5 billion years and probably for much longer" (Wolf & Toon 2014, GRL, abstract), with a later estimate placing the relevant solar threshold ~2 Gyr out (Wolf & Toon 2015, JGR Atmospheres, discussion section). Whether plate tectonics continues as the mantle cools is model-dependent (Foley 2018 and related work appear in searches; not reviewed here).

**The edge.** Distinguishing two horizons the literature tends to merge: the horizon of *deterministic* skill (tens of Myr to ~100 Myr) and the horizon of *useful probabilistic* skill, beyond which the best forecast is climatology. Inference: a statistical forecast can still be informative past the Lyapunov time, for example in the probability Antarctica remains polar, provided it is calibrated.

**What a result looks like.** A curve of forecast skill versus lead time from Opening 1, with the crossover to climatology, plus a bounded statement of when plate-motion forecasting stops being meaningful because the regime may change (water loss ~1.5–2 Gyr; mantle cooling; speculative). This directly answers the README's "honest account of how far ahead it can be trusted".

**Feasibility.** Medium; the first half comes free with Opening 1, the second is a literature synthesis.

**External check.** The skill curve is measured on hindcasts; the far-horizon bound is cross-checked against independent climate and thermal-evolution literatures, not against the plate scenarios.

## Opening 7: what drives Antarctica, and in which frame

**What exists.** Evidence: Iaffaldano (2016, GRL, doi:10.1002/2016GL070276) inferred Late Neogene changes in Antarctic absolute motion from Mid-Atlantic and Southwest Indian Ridge spreading histories, on the principle that rapid absolute-motion changes link only to changes in torque. Eagles (2014, Global and Planetary Change) reports slab buoyancy from the Phoenix plate contributed to its driving torque. Clennett et al. (2023) provide a general torque calculator. Classic torque-balance work dates to Forsyth & Uyeda (1975; cited via secondary pages only).

**The edge.** Using force balance forward rather than as a check: given Antarctica's ridge-push and basal-drag balance, how much would a slab of length L at a given margin accelerate it, and in which direction? That converts Opening 4's hazard into motion.

**Feasibility.** Medium; needs present-day geometry, lithosphere age grids and a modest calculation.

**External check.** The rapid absolute-motion changes recovered from spreading histories and past episodes where slabs attached to or detached from plates (e.g. the Phoenix plate history around the Antarctic Peninsula).

## Opening 8: full mantle-convection or data-assimilation forecasts (mostly taken, low feasibility)

**What exists.** Evidence: Huang et al. (2022, National Science Review 9:nwac205) used "4D geodynamic modeling using realistic tectonic set-ups" and found oceanic-lithosphere strength decides introversion versus extroversion, predicting Amasia via Pacific closure. Yoshida & Santosh (2011, Terra Nova) and Yoshida (2016, Geology) produced Amasia-like futures from convection models (citations from prior knowledge; not re-read). Sequential data assimilation of plate velocities and seafloor age into convection models is developed (Bocher et al. 2016, GJI 204:200; Bocher et al. 2018, Nonlinear Processes in Geophysics 25:99). Physics-informed neural networks have been used to reconstruct mantle convection history (Nakao 2026, JGR Machine Learning and Computation, doi:10.1029/2026JH001310), and neural networks have been proposed for net-rotation constraints (TEMPO, CORDIS 838535).

**Assessment.** Inference: these are specialist, compute-heavy and already occupied, and the skill evidence (constraints 1 and 2) says deterministic forward runs do not hold up beyond ~10–100 Myr. The usable piece for this project is the statistical output of cheap, low-resolution convection runs (distributions of plate speeds, supercontinent intervals, subduction-initiation frequency) as priors, in the spirit of Rolf et al. (2014). Not recommended as a primary angle.

## Opening 9: reconciling present-day Antarctic motion estimates (low priority)

**What exists.** Antarctic GPS velocities have been used to estimate the plate's rotation since at least Bouin & Vigny (2000, JGR), and glacial isostatic adjustment contaminates Antarctic GPS (recent work finds GIA models overpredict uplift, AGU GRL 2025 doi:10.1029/2025GL119082, title and snippet only).

**Assessment.** Inference: differences between geodetic, geological and hotspot-frame estimates of Antarctica's present motion are real but small relative to the uncertainty from subduction initiation and TPW over 100 Myr. Worth handling correctly as the initial condition and as an uncertainty term, not as an angle.

## What already looks taken

- Building the four standard scenarios in a common GPlates framework (Davies et al. 2018), and their tidal and climate consequences (Davies et al. 2020, Earth System Dynamics 11:291; Pangea Ultima climate work by Farnsworth et al. 2023, Nature Geoscience, reported in press coverage).
- Measuring the predictability of convection models (Bello et al. 2014) and short real-Earth convection hindcasts (Coltice & Shephard 2018).
- Quantitative TPW history since 320 Ma (Vaes et al. 2025) and a 70 Myr convection-TPW validation (Forte et al. 2024 preprint).
- Physically based future-supercontinent modelling (Huang et al. 2022; Yoshida's papers).
- A 1-billion-year rule-optimised mantle frame (Müller et al. 2022).

None of these, as far as this search found, scores future-forecasting methods against history or produces a calibrated probability for Antarctica's position.

## Recommendation for Phase 2

Inference: pursue Openings 1 and 2 as one line (benchmark, then forecast that beats the baselines on it), with Openings 3 and 4 as the two physical components most likely to give the forecast skill beyond persistence, and Opening 5 as a cheap early deliverable that also tests the data pipeline. Opening 6 falls out of Opening 1. The main risk is that the honest answer is "little skill beyond ~100 Myr"; that is still a real result if it is measured, because the current scenarios do not measure it.

## Checks requested from the sibling reports

- `forecasts.md`: Do any published scenarios include TPW, and in which frame are their velocities expressed (needed for Openings 3 and 5)? Has anyone tested a scenario-building method against past plate history (the gap Opening 1 relies on)? Which scenarios keep Antarctica polar and what subduction assumption drives that?
- `data-and-tools.md`: Availability and licence of the Davies et al. (2018) GPlates files, the Merdith et al. (2021) and Müller et al. (2022) models, the Vaes et al. (2023/2025) APWP, the Crameri et al. (2020) initiation database, and whether the Clennett et al. (2023) torque code is public.

## Sources

- Baes, M. et al. 2021. Plume-induced subduction initiation: revisiting models and observations. Frontiers in Earth Science. doi:10.3389/feart.2021.766604 (title and snippet).
- Bello, L., Coltice, N., Rolf, T., Tackley, P. J. 2014. On the predictability limit of convection models of the Earth's mantle. G-Cubed 15:2319. doi:10.1002/2014GC005254. https://hal.science/hal-01355752
- Bocher, M. et al. 2016. A sequential data assimilation approach for the joint reconstruction of mantle convection and surface tectonics. GJI 204:200.
- Bocher, M. et al. 2018. Ensemble Kalman filter for the reconstruction of the Earth's mantle circulation. Nonlinear Processes in Geophysics 25:99.
- Bouin, M.-N., Vigny, C. 2000. New constraints on Antarctic plate motion and deformation from GPS data. JGR.
- Burke, K., Wilson, J. T. 1972. Is the African plate stationary? Nature 239:387.
- Clennett, E. J. et al. 2023. Assessing plate reconstruction models using plate driving force consistency tests. Scientific Reports 13:10191. doi:10.1038/s41598-023-37117-w
- Coltice, N., Shephard, G. E. 2018. Tectonic predictions with mantle convection models. GJI. https://hal.science/hal-02327174
- Crameri, F. et al. 2020. A transdisciplinary and community-driven database to unravel subduction zone initiation. Nature Communications 11:3750. doi:10.1038/s41467-020-17522-9
- Davies, H. S., Green, J. A. M., Duarte, J. C. 2018. Back to the future: testing different scenarios for the next supercontinent gathering. Global and Planetary Change. doi:10.1016/j.gloplacha.2018.07.015. Accepted manuscript: https://research.bangor.ac.uk/portal/files/20825293/Davies_et_al_Accepted.pdf
- Davies, H. S., Green, J. A. M., Duarte, J. C. 2020. Back to the future II: tidal evolution of four supercontinent scenarios. Earth System Dynamics 11:291.
- Duarte, J. C. et al. 2013. Are subduction zones invading the Atlantic? Evidence from the southwest Iberia margin. Geology.
- Duarte, J. C. et al. 2024. Gibraltar subduction zone is invading the Atlantic. Geology (supplement doi:10.1130/geol.s.25114559).
- Eagles, G. 2014. Plate convergence west of Patagonia and the Antarctic Peninsula since 61 Ma. Global and Planetary Change (abstract snippet).
- Forte, A. M. et al. 2024. Validating 70 million years of convection driven true polar wander and dynamic flattening with paleomagnetic data. Preprint, doi:10.21203/rs.3.rs-5397333/v1 (abstract).
- Gerya, T. V. et al. 2015. Plate tectonics on the Earth triggered by plume-induced subduction initiation. Nature 527:221.
- Gohl, K. 2008. Circum-Antarctic passive continental margins. 33rd International Geological Congress abstract. https://epic.awi.de/18671/
- Gripp, A. E., Gordon, R. G. 2002. Young tracks of hotspots and current plate velocities. GJI 150:321.
- Huang, C., Li, Z.-X., Zhang, N. et al. 2022. Will Earth's next supercontinent assemble through the closure of the Pacific Ocean? National Science Review 9:nwac205. https://pubmed.ncbi.nlm.nih.gov/36519070/
- Iaffaldano, G. 2016. Late Neogene changes in North America and Antarctica absolute plate motions inferred from the Mid-Atlantic and Southwest Indian Ridges spreading histories. GRL. doi:10.1002/2016GL070276 (abstract snippet).
- Iaffaldano, G. 2017. Impact of uncertain reference-frame motions in plate kinematic reconstructions: a theoretical appraisal. EPSL (abstract snippet).
- Marques, F. O. et al. 2013. Testing the influence of far-field topographic forcing on subduction initiation at a passive margin. Tectonophysics (abstract snippet).
- Mitchell, R. N., Kilian, T. M., Evans, D. A. D. 2012. Supercontinent cycles and the calculation of absolute palaeolongitude in deep time. Nature 482:208.
- Müller, R. D. et al. 2022. A tectonic-rules-based mantle reference frame since 1 billion years ago. Solid Earth 13:1127. doi:10.5194/se-13-1127-2022
- Nakao, A. 2026. Physics-informed machine learning framework to retroactively estimate mantle thermal convection from partial geophysical observations. JGR Machine Learning and Computation. doi:10.1029/2026JH001310
- Rolf, T., Coltice, N., Tackley, P. J. 2014. Statistical cyclicity of the supercontinent cycle. GRL 41:2351. doi:10.1002/2014GL059595. https://hal.science/hal-01349437
- Shephard, G. E. et al. 2012. Testing absolute plate reference frames and the implications for the generation of geodynamic mantle heterogeneity structure. EPSL (abstract snippet).
- Stern, R. J., Gerya, T. 2018. Subduction initiation in nature and models: a review. Tectonophysics 746:173.
- TEMPO project. Combining tectonics and machine learning to constrain plate reconstruction models through time. CORDIS 838535. https://cordis.europa.eu/project/id/838535
- USAP-DC project p0010498, Bransfield Strait back-arc rifting. https://www.usap-dc.org/view/project/p0010498
- Vaes, B., van Hinsbergen, D. J. J. et al. 2025. Slow true polar wander around varying equatorial axes since 320 Ma. AGU Advances 6. doi:10.1029/2024AV001515
- van de Lagemaat, S. H. A. et al. 2021. Subduction initiation in the Scotia Sea region and opening of the Drake Passage: when and why? Earth-Science Reviews.
- Wolf, E. T., Toon, O. B. 2014. Delayed onset of runaway and moist greenhouse climates for Earth. GRL 41:167 (abstract).
- Wolf, E. T., Toon, O. B. 2015. The evolution of habitable climates under the brightening Sun. JGR Atmospheres. doi:10.1002/2015JD023302 (discussion section snippet).
- Zahirovic, S., Müller, R. D., Seton, M., Flament, N. 2015. Tectonic speed limits from plate kinematic reconstructions. EPSL 418:40.
