# Antarctic Scenario Audit

Code, method notes and research records behind the preprint

> Joshua Blake Smith. *Auditing Future-Supercontinent Scenarios for Antarctica: Kinematic Discrepancies, Conditional Geometry, and Forecast-Validation Limits.* Preprint submitted to EarthArXiv (not peer reviewed). DOI: *[pending: added once EarthArXiv posts the preprint]*.

The paper checks the four published future-supercontinent scenarios of Davies et al. (2018, 2020) (Pangea Ultima, Novopangea, Aurica and Amasia), whose geometries were later used in tidal and climate simulations, against modern GPS, historical plate reconstructions and marine magnetic data. Its main results: all four archived scenarios start Australia–Antarctica opening more than 20 mm/yr slower than GPS measures today; the Novopangea and Pangea Ultima maps already disagree by about 1,220 km after 20 million years; Amasia's polar-land lead depends on the spin axis; and the historical record available today gives few independent tests of any long-range forecast. Negative results are reported as such.

The compiled preprint, with its Supporting Information appended, is [`paper/main.pdf`](paper/main.pdf). Version 1.0.0 of this repository is archived on Zenodo: [10.5281/zenodo.25508678](https://doi.org/10.5281/zenodo.25508678).

## Quick start

Requirements: [uv](https://docs.astral.sh/uv/) (it installs Python 3.12 and the locked dependencies, including pyGPlates), about 150 MB of disk for inputs, and a TeX distribution with `pdflatex` and `bibtex` if you want to rebuild the PDF.

1. **Create the environment.**

   ```sh
   uv sync --locked
   ```

2. **Fetch and verify the external inputs.** No third-party data is redistributed here. One command downloads every automatable input into `data/raw/` (git-ignored) and checks each against the SHA-256 digest pinned in [`data/inputs.toml`](data/inputs.toml):

   ```sh
   uv run --locked python -m antarctic_drift.fetch
   ```

   Two kinds of input need a step from you, and the command lists anything still missing:

   - **MGDS archives** (DeMets et al. Southwest Indian Ridge data). Review the [MGDS terms of use](https://www.marine-geo.org/about/terms_of_use.php) and the dataset licences in [`data/SOURCES.md`](data/SOURCES.md), then re-run with `--accept-mgds-terms`. The fetcher requests them with `purpose=Research`.
   - **Mendeley files** (the original Davies et al. GPlates rotation files, [doi:10.17632/342zcbtvw9.1](https://doi.org/10.17632/342zcbtvw9.1), CC BY-NC 3.0). Mendeley returns HTTP 403 to scripted downloads. Download `ReadMe.txt`, `1_Pangea_Ultima.rot`, `2_Novopangea.rot`, `3_Aurica.rot` and `4_Amasia.rot` in a browser into `data/raw/davies-check/`; the fetch output prints each expected path and URL.

   Re-run with `--verify-only` to check existing files offline, or `--skip-optional` to leave out optional inputs.

3. **Run the tests.** With all required inputs present the full suite takes under a minute on a laptop:

   ```sh
   uv run --locked pytest -q
   ```

   If you cannot obtain the Mendeley files, `uv run --locked pytest -q --ignore=tests/test_davies.py` runs everything else; the check of the original rotation files is then unverified, and Figure 1 cannot be regenerated.

4. **Rebuild the figures and the PDF.**

   ```sh
   uv run --locked --with matplotlib python paper/make_figures.py
   cd paper && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
   ```

Each analysis also has its own entry point (`uv run --locked python -m antarctic_drift.<module>`); see [Reproducing individual analyses](#reproducing-individual-analyses).

## Repository layout

| Path | Contents |
|---|---|
| `paper/` | Preprint source (`main.tex`, `supporting_information.tex`, `references.bib`), figure script and generated figures. See [`paper/README.md`](paper/README.md). |
| `src/antarctic_drift/` | Analysis code: one module per test, plus `fetch.py` for inputs. |
| `tests/` | Tests for every module. Most check published values or synthetic cases against the pinned inputs. |
| `docs/models/` | Design of each test: prediction, comparator, information available at forecast time and failure criterion, written before results where possible. |
| `docs/research/` | Results, literature reviews, data lineage and citation audit. Claims are labelled as observed, inference or speculation. |
| `data/SOURCES.md`, `data/inputs.toml` | Every external input: source, licence, local name and SHA-256 digest. |

The paper points to `docs/research/clock.md`, `docs/models/clock.md`, `docs/models/benchmark.md` and `docs/research/eligibility.md` for details beyond the Supporting Information. The research notes record the whole project, including tests that did not make it into the paper; early scouting notes (`forecasts.md`, `openings.md`, `data-and-tools.md`, `verification.md`) are kept as written and superseded in places by later results, which they link to.

## How this work was done

The paper's Acknowledgments and Declarations section describes how AI tools were used in this work. The paper's own calculations come from code in this repository run on public data, and the paper's citations were audited against the cited works (`docs/research/citation-audit.md`).

## Licences

- **Code** (`src/`, `tests/`, `paper/make_figures.py`): [MIT](LICENSE).
- **Paper, figures and documentation** (`paper/` except `paper/make_figures.py`, which is code; `docs/`, `data/*.md`, this README): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- **Third-party data** is not included and keeps its own terms. Fetching it means accepting them. In brief (details and citations in [`data/SOURCES.md`](data/SOURCES.md)):
  - Davies et al. tidal bathymetry grids (OSF): CC0 1.0.
  - Davies et al. original rotation files (Mendeley): CC BY-NC 3.0, noncommercial.
  - DeMets et al. Southwest Indian Ridge data (MGDS): CC BY-NC-SA 3.0 US, noncommercial, subject to MGDS terms.
  - Vaes et al. paleomagnetic data and Crameri et al. subduction-initiation database (Zenodo): CC BY 4.0.
  - Bird (2003) PB2002 plate model: Open Data Commons Attribution.
  - GSFML marine archives, NGL MIDAS station velocities, archived GPlates model copies and several others: licence unconfirmed, used locally only.
  - Publisher PDFs consulted during the work are not distributed and are not needed to run the code.

  Derived numbers and figures in the paper come from these inputs; cite the original datasets as listed in the paper when reusing them.

## Citation

Until the preprint has a DOI, please cite this repository's [Zenodo archive](https://doi.org/10.5281/zenodo.25508678). Its citation metadata is in [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button) and [`.zenodo.json`](.zenodo.json).

## Findings in more detail

The sections below summarise the project's results, including some beyond the paper's scope. Each links to its design and results notes.

### Do the scenarios start at today's speed?

**All four start too slowly** for East Antarctica and Australia. Across 25 pairs of GPS stations, the median measured separation rate is **70.4 mm/year**. The [original GPlates rotations](docs/research/clock.md) imply **48.5 mm/year** for Pangea Ultima, Aurica and Amasia and **1.0 mm/year** for Novopangea. Every pair falls short by over 20 mm/year. The geological model cited through Schellart comes within 2.62 mm/year at every pair.

Treat all four trajectories as changes of motion from the outset. After 20 million years they place an East Antarctic point **498 km or 1,734 km** from the position reached by continuing modern motion relative to Australia. The station measurements check only the starting velocity. They give no verdict on which future position Earth will reach.

### How far back does today's motion fit?

Run today's Australia–Antarctica motion backwards for 11 million years. Where both sides have observations, one magnetic stripe [overshoots its counterpart by 43 km](docs/research/gaps.md) (median across regions). Simulating the same gaps on a modern ridge shape gives less than 1 km of overshoot. But removing [one corridor surveyed by air](docs/research/replication.md) leaves too little coverage for the stricter test. The 20-million-year record fails that coverage test even with the corridor. The discrepancy challenges steady motion over the past 11 million years and gives no deadline for a future change.

### How soon do the scenarios disagree?

After just **20 million years**, the published Novopangea and Pangea Ultima tidal maps disagree by **about 1,220 km** on the distance between two points in East Antarctica and Australia. In Novopangea the points are closer together than today. In Pangea Ultima they are farther apart. Rotating the globe leaves this discrepancy unchanged.

The timing matters. If today's relative motion continues for 10 million years, reaching the Novopangea map in the remaining 10 million years would require the distance to shrink by **9.9 cm/year** on average. The maps share a source, and the original rotations independently confirm the reading of the map dates.

How early would Antarctica have to change course? Using the largest change of motion in two related reconstructions as a limit gives a [minimum departure of 220 km](docs/research/turns.md) from continued motion by 10 million years, relative to Australia. An [alternative reconstruction](docs/research/turn-scale.md) brings that minimum down to about 160 km. Varying speeds between the same dated rotations can erase the guarantee entirely. The historical record tested here cannot set a firm limit.

The Novopangea motion also [puts two patches of seafloor in the same place](docs/research/closure.md) if they move rigidly with their continents. Keeping specified parts of both plates rigidly attached at the surface forces the East Antarctic point to [miss the map position by at least 227 km](docs/research/footprint.md) relative to Australia, even if Antarctica turns freely. [Removing the West Antarctic sector](docs/research/limits.md) from this test lets the point reach the exact target. The [regional geology](docs/research/attachment.md) leaves too much uncertainty about attachment to use 227 km as a forecast limit.

A [test of the published velocities](docs/research/clock.md) finds that **13½ million years** of motion fits the relative geometry of the Pangea Ultima map within the tested errors. Novopangea misses by **over 250 km** at every time in the first 25 million years under the same assumptions. Both maps carry a 20 million year label.

See the [measurements and uncertainties](docs/research/scenarios.md), [source check](docs/research/tidal-sources.md) and [reproduction instructions](#reproduce-the-future-scenario-comparison).

### Would Antarctica stay near the South Pole?

On the Amasia map 200 million years from now, a pole shift of **about 13°** could take the East Antarctic point north of 66.5°S. Yet even a **21°** shift in any direction leaves more Antarctic mainland south of that line than any one of the other three maps has land of any kind there. At **23°**, Aurica can overtake Amasia in total polar land. These [thresholds](docs/research/polar.md) measure how much the maps depend on the spin axis. The [physical inputs](docs/research/polar-inputs.md) leave the future shift uncertain.

### How well can earlier motion predict today's direction?

An [opening forecast](docs/research/opening.md) comes within 13 km of the reconstructed increase in separation over 20 million years. But even allowing arbitrary nonnegative weights on six overlapping stages ending at 20.1 Ma and a [trench pull estimate](docs/research/slabs.md) misses the velocity of the East Antarctic point relative to Australia by at least **7.55 mm/year** against modern geodesy. Using consecutive stages cuts that minimum to 3.21 mm/year. Reassigning trenches with later knowledge can erase it. The test offers no verified improvement over continuing modern motion.

### Evidence by forecast question

The [historical benchmark](docs/research/benchmark.md) compares five forecasts over 10, 20 and 50 million years. Adding changes in estimated slab pull lowers the average 50-million-year error for East Antarctica relative to Australia. Removing one of six starting dates reverses its advantage over the better continuation.

No experiment here has verified a gain over a simple continuation of motion on independent Antarctic positions. The strongest quantitative limits apply to particular maps or assumptions. The table links each comparison to the evidence that limits its interpretation.

**What can still test a forecast?** The [GPS comparison](docs/research/clock.md) verifies the initial mismatch at ten sites. Other geodetic targets and magnetic targets younger than 100 Ma remain reserved. [Magnetic coverage](docs/research/coverage.md) limits the number of independent dates. The [marine inventory](docs/research/eligibility.md) identifies exposed systems, including the Atlantic histories in the [Vaes circuit](docs/research/india-lineage.md). Target fits can share ship tracks or even include younger picks through [smoothing](docs/research/demets.md). The [survey split](docs/research/surveys.md) shows why a gain must survive switching the survey groups. [Survival bias](docs/research/fossil-ridges.md) limits transfer to closing oceans.

| Question | What the checks support |
|---|---|
| Absolute latitude | [Reconstruction sensitivity](docs/research/latitude-results.md) is measurable. [Direct poles](docs/research/magnetic-results.md) and [noise simulations](docs/research/pole-noise.md) cannot select a damping time. |
| True polar wander | [Physical inputs](docs/research/polar-inputs.md) depend on the reconstructed history. Amasia's lead in [total southern polar land](docs/research/polar.md) survives a 21° shift, but can reverse at 23°. |
| Speed of a turn | The [220 km early departure](docs/research/turns.md) falls to 160 km with another reconstruction and can [vanish between dated rotations](docs/research/turn-scale.md). |
| Motion relative to hotspots | [Pacific chains](docs/research/pacific.md) disagree. A common plume drift remains possible. |
| Persistence of spreading | [Ridge hindcasts](docs/research/ridge.md) and [survey splits](docs/research/surveys.md) give different answers across intervals and inputs. [Opening](docs/research/opening.md) beats stopping on four surviving pairs. |
| Independent tests at 10 Myr | The [marine archive screen](docs/research/eligibility.md) found only one candidate window after exclusions, itself partly exposed. |
| Change of boundary | [Past ridge loss](docs/research/cohorts.md) can coexist with continued opening. [Adare](docs/research/adare.md) gives no early warning under the tested rule. [Greenland](docs/research/greenland.md) cannot distinguish the alternatives. |
| Fault compression | [Nine mapped transform runs](docs/research/compression.md) reach 5 mm/year. All nine depend on endpoint and rate precision. [Atlantic thrusts](docs/research/atlantic-thrusts.md) leave cumulative convergence before first slip unresolved. |
| Seafloor direction | Two forecasts end 81 km apart yet predict [hill directions](docs/research/fabric.md) within 1.14° of each other across the survey region. |
| Opening rate history | On the Southwest Indian Ridge, the gain from [averaging about 10 Myr](docs/research/windows.md) can be smaller than the disagreement between surveys. |
| End of spreading | [Phoenix and West Scotia](docs/research/cessation.md) lack a clean separation between historical velocity estimates and cessation evidence. |
| Seafloor attachment | [Dropping the West Antarctic sector](docs/research/limits.md) erases a 227 km miss. [Ridge flank tests](docs/research/retention.md) depend on mapped boundaries. A [single polygon](docs/research/transfer.md) can contain pieces moving differently. |
| Early reversal | [Original rotations](docs/research/clock.md) put the change at the start. The [overlap constraint](docs/research/closure.md) requires accommodation, while [trench proximity](docs/research/trenches.md) gives no reliable mechanism. |
| Direction of relative motion | [Slab geometry](docs/research/slabs.md) fails the four-pair test. A [small rotation change](docs/research/direction.md) can erase the short-stage direction error. |

## Reproducing individual analyses

`uv run --locked python -m antarctic_drift.fetch` fetches every input below. The `curl` commands are kept to show where each file comes from.

### Reproduce the latitude pilot

Use `uv sync --locked` to create the Python environment. Save the two linked `.rot` files in `data/SOURCES.md` under `data/raw/` using the listed local names. Run `uv run --locked pytest -q tests/test_latitude_pilot.py` and `uv run --locked python -m antarctic_drift.latitude_pilot`. The pilot verifies both file hashes. See `docs/models/latitude-pilot.md` for the test, `docs/research/latitude-results.md` for the scores, and `docs/research/coverage.md` for the limits on independent tests. These experiments measure extrapolation within past reconstructions.

### Reproduce the magnetic hindcasts

See [input licences and checksums](data/SOURCES.md) before downloading. These commands fetch four inputs and a reference helper for the parity test into an empty `data/raw/` and print the [development comparisons](docs/research/magnetic-results.md).

```sh
mkdir -p data/raw
archive=https://zenodo.org/records/10727855/files
models=https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS
curl -fSL --parallel --no-clobber \
  -o data/raw/Table_S2.xlsx "$archive/Table_S2.xlsx?download=1" \
  -o data/raw/APWP_functions.py "$archive/APWP_functions.py?download=1" \
  -o data/raw/Euler_poles_plate_circuit.csv "$archive/Euler_poles_plate_circuit.csv?download=1" \
  -o data/raw/merdith.rot "$models/MERDITH2021/1000_0_rotfile_Merdith_et_al.rot" \
  -o data/raw/matthews.rot "$models/MATTHEWS2016_pmag_ref/Matthews_etal_PMAG_PacificCorrected_fixed_crossovers.rot"
uv sync --locked
uv run --locked pytest -q
uv run --locked python -m antarctic_drift.magnetic
uv run --locked python -m antarctic_drift.pole_noise
```

The last command repeats the 40 Myr comparison with uncertainty in the velocity estimate and runs the [simulated histories](docs/models/pole-noise.md). See [results](docs/research/pole-noise.md).

### Reproduce the Southwest Indian Ridge experiment

From a clean checkout with `uv`:

```sh
curl -fsSL --create-dirs -o data/raw/swir.zip 'https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Cande+Patriat_2015_GJI.hellinger.zip'
uv sync --locked
uv run --locked pytest -q tests/test_hellinger.py tests/test_ridge.py
uv run --locked python -m antarctic_drift.ridge
```

See [sources](data/SOURCES.md), [fits](docs/models/hellinger.md), [hindcast protocol](docs/models/ridge.md) and [results](docs/research/ridge.md).

### Reproduce the split-survey test

The full suite also requires the three DeMets MGDS files. Follow the [download and licence instructions](data/SOURCES.md). With those files and `swir.zip` in place:

```sh
uv run --locked pytest -q tests/test_demets_ages.py tests/test_spreading.py
uv run --locked python -m antarctic_drift.demets_ages
uv run --locked python -m antarctic_drift.surveys
uv run --locked python -m antarctic_drift.spreading
```

These commands check [ages and offset](docs/research/demets-ages.md), compare rotation fits on different surveys and run the [local spreading test](docs/models/surveys.md) and simulations. See [results](docs/research/surveys.md).

### Reproduce the Pacific volcanic chain test

With `matthews.rot` as above and the [source terms](data/SOURCES.md) reviewed:

```sh
curl -fsSL --create-dirs -o data/raw/pacific.xlsx 'https://raw.githubusercontent.com/Rice-Tectonics-Group/Quantification-of-PacificPlate-Hotspot-Tracks/07735ea57005f468cb6df88786e629b7216a727c/data/pa_seamount_ages_subareal_included.xlsx'
uv sync --locked
uv run --locked pytest -q tests/test_pacific.py
uv run --locked python -m antarctic_drift.pacific
```

See [design](docs/models/pacific.md), [plate circuit](docs/research/pacific-circuit.md) and [results](docs/research/pacific.md).

### Reproduce the future scenario comparison

With `matthews.rot` above and the [source terms](data/SOURCES.md#future-scenarios) reviewed:

```sh
curl -fsSL --create-dirs -o data/raw/davies-grids.zip https://osf.io/download/k6cbj/
uv sync --locked
uv run --locked pytest -q tests/test_scenarios.py tests/test_polar.py
uv run --locked python -m antarctic_drift.scenarios
uv run --locked python -m antarctic_drift.polar
```

See [method](docs/models/scenarios.md), [map provenance and optional animation check](docs/research/tidal-sources.md), [results](docs/research/scenarios.md) and [spin axis sensitivity](docs/models/polar.md). The full test suite requires the archive but no videos.

### Reproduce the opening hindcast and GPS check

With both rotation files as above and the [station source terms](data/SOURCES.md#station-velocities) reviewed:

```sh
curl -fsSL --create-dirs -o data/raw/midas.IGS14.txt https://geodesy.unr.edu/velocities/midas.IGS14.txt
uv sync --locked
uv run --locked pytest -q tests/test_opening.py
uv run --locked python -m antarctic_drift.opening
uv run --locked python -m antarctic_drift.stations
```

See [design](docs/models/opening.md), [shared evidence](docs/research/opening-lineage.md) and [results](docs/research/opening.md). The full suite needs the station file.

### Reproduce the clock test

The Mendeley file links below have returned HTTP 403. If the original files are unavailable, `uv run --locked pytest -q --ignore=tests/test_davies.py` runs the remaining suite with its other inputs in place. The original scenario comparison then remains unverified in that run.

Use the inputs from the two preceding sections. The [published geological rates](data/SOURCES.md#geological-angular-velocities) are included. Review the [original file terms](data/SOURCES.md#original-supercontinent-scenarios). The four rotation files below are also required for the full test suite. See the [bounds](docs/models/clock.md) and [results](docs/research/clock.md).

```sh
base=https://data.mendeley.com/public-files/datasets/342zcbtvw9/files
dir=data/raw/davies-check
curl -fsSL --parallel --create-dirs --no-clobber \
  -o "$dir/ReadMe.txt" "$base/d8bee235-0db7-47ab-b032-2d7164868f88/file_downloaded" \
  -o "$dir/1_Pangea_Ultima.rot" "$base/0455c014-afb8-4a49-bb94-6bf1efd91056/file_downloaded" \
  -o "$dir/2_Novopangea.rot" "$base/be0cffce-7963-4c29-83d0-2251e1e06932/file_downloaded" \
  -o "$dir/3_Aurica.rot" "$base/379f9124-a115-4652-b267-741645e805cc/file_downloaded" \
  -o "$dir/4_Amasia.rot" "$base/04ffea3e-4e39-4e89-9425-4caada6ca759/file_downloaded"
uv run --locked pytest -q tests/test_clock.py tests/test_davies.py
uv run --locked python -m antarctic_drift.davies
uv run --locked python -m antarctic_drift.clock
```

### Reproduce the past ridge inventory

With `matthews.rot` as above and the [source terms](data/SOURCES.md#reconstruction-proxies) reviewed:

```sh
model=https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MATTHEWS2016_pmag_ref
curl -fsSL --parallel --no-clobber \
  -o data/raw/matthews.gpmlz "$model/Matthews_etal_GPC_2016_MesozoicCenozoic_PlateTopologies_PMAG.gpmlz" \
  -o data/raw/matthews-static.gpmlz "$model/Muller_etal_AREPS_2016_StaticPolygons.gpmlz"
uv sync --locked
uv run --locked pytest -q tests/test_cohorts.py tests/test_jan_mayen.py tests/test_retention.py
uv run --locked python -m antarctic_drift.cohorts
uv run --locked python -m antarctic_drift.jan_mayen
uv run --locked python -m antarctic_drift.retention
```

See [design](docs/models/cohorts.md), [inventory](docs/research/cohorts.md), [transport comparison](docs/research/transfer.md) and [retention test](docs/models/retention.md). The full suite needs both polygon and topology files.

### Reproduce the Adare forecast and Balleny archive check

With the MIDAS file above and the [archive terms](data/SOURCES.md#ross-sea) reviewed, download the four additional inputs required by the full suite:

```sh
base=https://www.soest.hawaii.edu/PT/GSFML
curl -fsSL --parallel --no-clobber \
  -o data/raw/granot13.zip "$base/HELL/DATA/GSFML.Granot++_2013_GRL.hellinger.zip" \
  -o data/raw/granot18.zip "$base/HELL/DATA/GSFML.Granot+Dyment_2018_NatComms.hellinger.zip" \
  -o data/raw/granot18.gmt "$base/ML/DATA/IndianOcean/GSFML.Granot+Dyment_2018_NatComms.picks.gmt" \
  -o data/raw/cande04.gmt "$base/ML/DATA/IndianOcean/GSFML.Cande+Stock_2004_GJI.picks.gmt"
uv run --locked pytest -q tests/test_adare.py
uv run --locked python -m antarctic_drift.adare
uv run --locked python -m antarctic_drift.balleny
```

See the [forecast design](docs/models/adare.md), [results and archive overlap](docs/research/adare.md) and [geological evidence](docs/research/ross-sea.md).

### Reproduce the Greenland comparison

Review [archive terms](data/SOURCES.md#greenland). The full suite needs the Gaina archive. The [two forecasts](docs/models/greenland.md) tie before GPS scoring; see [results](docs/research/greenland.md).

```sh
curl -fsSL --create-dirs -o data/raw/gaina02.zip https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_2002_EPSL.hellinger.zip
uv sync --locked
uv run --locked pytest -q tests/test_greenland.py
uv run --locked python -m antarctic_drift.greenland
```

### Reproduce the trench and plate overlap tests

Review the [input terms](data/SOURCES.md#subduction-initiation). The full suite needs these four files. The [overlap test](docs/models/closure.md) uses the three Müller files and `davies-grids.zip` above. The [exposure test](docs/models/trenches.md) uses the four below.

```sh
model=https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MULLER2016/Global_EarthByte_230-0Ma_GK07_AREPS
curl -fsSL --parallel --no-clobber --create-dirs \
  -o data/raw/muller.rot "$model.rot" \
  -o data/raw/muller.gpmlz "${model}_PlateBoundaries.gpmlz" \
  -o data/raw/muller-blocks.gpmlz "${model}_Topology_BuildingBlocks.gpmlz" \
  -o data/raw/SZIdatabase1.zip 'https://zenodo.org/records/3756716/files/SZIdatabase1.zip?download=1'
uv sync --locked
uv run --locked pytest -q tests/test_trenches.py tests/test_closure.py
uv run --locked python -m antarctic_drift.trenches
uv run --locked python -m antarctic_drift.closure
```

### Reproduce the position test

Use the three Müller files and `davies-grids.zip` from the [overlap test](#reproduce-the-trench-and-plate-overlap-tests). The [position test](docs/models/footprint.md) needs [Bird's plate outlines](data/SOURCES.md#plate-footprints). The [attachment checks](docs/research/limits.md) also use `granot18.zip` from the [Adare test](#reproduce-the-adare-forecast-and-balleny-archive-check).

```sh
curl -fsSL --no-clobber -o data/raw/PB2002_plates.dig.txt https://raw.githubusercontent.com/fraxen/tectonicplates/339b0c56563c118307b1f4542703047f5f698fae/original/PB2002_plates.dig.txt
uv run --locked pytest -q tests/test_footprint.py tests/test_attachment.py
uv run --locked python -m antarctic_drift.footprint
uv run --locked python -m antarctic_drift.attachment
```

### Reproduce the slab test

Use the three Müller files above, both rotation files and the MIDAS file from the [opening check](#reproduce-the-opening-hindcast-and-gps-check). No new downloads. See [method](docs/models/slabs.md), [sources](docs/research/slab-lineage.md) and [results](docs/research/slabs.md).

```sh
uv run --locked pytest -q tests/test_slabs.py
uv run --locked python -m antarctic_drift.slabs
uv run --locked python -m antarctic_drift.slab_rates
```

### Reproduce the rotation tests

Use `matthews.rot`, `merdith.rot`, `davies-grids.zip` and `swir.zip` from the comparisons above for the [early map test](docs/research/turns.md). The [historical sensitivity](docs/research/turn-scale.md) and full suite also need `Euler_poles_plate_circuit.csv` and Table S1. Use `muller.rot` and `cande04.gmt` for the [direction sensitivity](docs/research/direction.md). See [sources and terms](data/SOURCES.md).

```sh
curl -fsSL --no-clobber -o data/raw/Table_S1.xlsx 'https://zenodo.org/records/10727855/files/Table_S1.xlsx?download=1'
uv run --locked pytest -q tests/test_turns.py tests/test_turn_scale.py tests/test_direction.py tests/test_pick_shifts.py
uv run --locked python -m antarctic_drift.turns
uv run --locked python -m antarctic_drift.turn_scale
uv run --locked python -m antarctic_drift.direction
uv run --locked python -m antarctic_drift.pick_shifts
```

### Reproduce the seafloor rewind

Use both rotation files and the MIDAS file from the [opening check](#reproduce-the-opening-hindcast-and-gps-check), and `cande04.gmt` from the [Adare comparison](#reproduce-the-adare-forecast-and-balleny-archive-check). See the [design](docs/models/rewind.md) and [results](docs/research/rewind.md). The [hill orientation check](docs/research/fabric.md#reproduce-the-direction-bounds) uses only the two rotation files.

```sh
uv run --locked pytest -q tests/test_rewind.py tests/test_pick_shifts.py
uv run --locked python -m antarctic_drift.rewind
```

For the [bracketed comparison and simulations](docs/models/gaps.md), add the [Bird outlines](#reproduce-the-position-test) and [steps](#reproduce-the-fault-and-opening-resolution-checks). These checks need neither geological rotation file. The separate [flight path check](docs/research/replication.md#reproduction) uses live NOAA metadata.

```sh
uv run --locked pytest -q tests/test_gaps.py
uv run --locked python -m antarctic_drift.gaps
```

### Reproduce the historical forecast benchmark

Use the three Müller files from the [overlap test](#reproduce-the-trench-and-plate-overlap-tests) and `Euler_poles_plate_circuit.csv` from the [magnetic hindcasts](#reproduce-the-magnetic-hindcasts). The benchmark reads only the relative circuit from the latter archive. See the [design](docs/models/benchmark.md) and [results](docs/research/benchmark.md).

```sh
uv run --locked pytest -q tests/test_benchmark.py
uv run --locked python -m antarctic_drift.benchmark
```

### Reproduce the fault and opening resolution checks

The [fault screen](docs/models/compression.md) needs the three Müller files from the [overlap test](#reproduce-the-trench-and-plate-overlap-tests) and the [Bird steps](data/SOURCES.md#plate-footprints) below. The [opening test](docs/models/windows.md) uses the [split-survey inputs](#reproduce-the-split-survey-test). Only the optional [Atlantic identifier counts](docs/research/windows.md#could-the-atlantic-supply-other-surveys) require the additional MGDS tar file.

```sh
curl -fsSL --no-clobber -o data/raw/PB2002_steps.csv https://raw.githubusercontent.com/fraxen/tectonicplates/339b0c56563c118307b1f4542703047f5f698fae/original/PB2002_steps.csv
uv run --locked pytest -q tests/test_compression.py tests/test_windows.py
uv run --locked python -m antarctic_drift.compression
uv run --locked python -m antarctic_drift.windows
```
