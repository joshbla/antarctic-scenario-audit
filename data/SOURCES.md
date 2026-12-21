# Data for Antarctic motion tests

Fetch and verify all pinned inputs into `data/raw/` with `uv run --locked python -m antarctic_drift.fetch` (manifest in `data/inputs.toml`, cross-checked by `tests/test_fetch.py`). Pass `--accept-mgds-terms` after reviewing [MGDS terms](https://www.marine-geo.org/about/terms_of_use.php) to fetch the MGDS tar archives with `purpose=Research`; Mendeley files return HTTP 403 to scripted downloads and must be retrieved manually. Use `--verify-only` to check existing files offline and `--skip-optional` to omit optional inputs.

## Future scenarios

[Davies et al. tidal grids](https://doi.org/10.17605/OSF.IO/8NEQ4), CC0 1.0 per [OSF metadata](https://api.osf.io/v2/nodes/8neq4/). Save [Grid files.zip](https://osf.io/download/k6cbj/) as `data/raw/davies-grids.zip`, SHA-256 `222a5bbdc8a73f47d8b5163f8d807bc0c2724af0f586d5b4776cc4b384f019ba`. [Readme](https://osf.io/download/c8h7y/) and [MATLAB reader](https://osf.io/download/ep5ut/). Header inspection: 1440 × 721; Amasia (`amn`) and Pangea Ultima (`pun`) use −180 to 180°, Novopangea (`novon`) and Aurica (`aurn`) use 0 to 360°. `amn` and `novon` end at 200 Myr, the others at 250 Myr. These are tidal model inputs based on the [scenario maps](https://doi.org/10.1016/j.gloplacha.2018.07.015); do not assume exact plate outlines.

For the [early separation check](../docs/research/scenarios.md) also use `matthews.rot` below and the two angular velocities from Altamimi et al., [ITRF2014 plate motion model](https://doi.org/10.1093/gji/ggx136), via [MintPy's transcription, lines 45–65](https://github.com/insarlab/MintPy/blob/7ff149b7a99ece61f0fee33482f969a6540ba279/src/mintpy/objects/euler_pole.py#L45-L65) ([GPL v3 or later](https://github.com/insarlab/MintPy/blob/7ff149b7a99ece61f0fee33482f969a6540ba279/LICENSE)). Numerical facts only. Cartesian mas/yr: ANTA (−0.248, −0.324, 0.675); AUST (1.510, 1.182, 1.215).

Optional [animation check](../docs/research/tidal-sources.md): the 2018 paper's [supplementary MP4s](https://ars.els-cdn.com/content/image/1-s2.0-S0921818118302054-mmc2.mp4) have no identified reuse licence; do not redistribute. Retrieve with `curl -fsSL --parallel -o 'data/raw/mmc#1.mp4' 'https://ars.els-cdn.com/content/image/1-s2.0-S0921818118302054-mmc[1-4].mp4'`. SHA-256 in order:

```text
b936d37e26fcbd32ee5cfe954dcc8ee115f3997e35306c459135f82a6616a639
9717e613817f3993a00ca20d9fe3dfd5f0cd7ddb38f9aea1939b99456a05e2d5
00f1ebd543e16bc051a8faecf1561d9737b35b155a2d4144d5f9ff4288b39e9f
a6ca1b2a1828da32a90cd89919871ac7886af5e2f8b90e05a643f07b3815ec2f
```

## Original supercontinent scenarios

Davies, Green & Duarte, [Back to the Future, Mendeley Data v1](https://doi.org/10.17632/342zcbtvw9.1), [CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/). Attribute the authors and observe the noncommercial restriction. See [download URLs and local names](../README.md#reproduce-the-clock-test). SHA-256 in order: readme, Pangea Ultima, Novopangea, Aurica, Amasia. Preserve the downloaded line endings.

```text
bc6f9ace41706dc75eb801a22acd7c05911ae7bddc400de18591da1a122e220e
2341f9d5010c635c670a7969a2fbc2607b7d2a2c4a510528ce5be2ee4fa14460
8cea95e52e76967687a9c6ea16a65d48840bd90ba044dd9e5b7a7d18ac10d0b2
46b1211c9190e938be7e443aa9b14060cdd11bc3642e2d13742a1d14cad446b0
206fdfe41d15700db532860e480fa663a32eff350ef9cf03d628e10e4b244a05
```

## Geological angular velocities

The [clock test](../docs/models/clock.md) uses the published Australia relative to Antarctica row at printed precision. Both give 13.2°N, 38.2°E. Positive rotation is counterclockwise viewed from above the pole. The tests cross-check the later value against the two Pacific-fixed Cartesian rows. Author-hosted scans, reuse licence unconfirmed; do not redistribute. No PDFs needed at runtime.

* DeMets, Gordon, Argus & Stein, [Current plate motions](https://doi.org/10.1111/j.1365-246X.1990.tb06579.x), Table 2(a), p. 427, 0.68°/Myr. [Scan](https://sites.northwestern.edu/sethstein/files/2017/05/cpm-2mwlmwm.pdf) `nuvel1.pdf`, SHA-256 `4f8005c93349777249493ade70e5d737cbf4f87326a21411a53fd602a7942952`.
* Same authors, [recalibration](https://doi.org/10.1029/94GL02118), Tables 1–2, p. 2193, 0.65°/Myr. [Scan](https://sites.northwestern.edu/sethstein/files/2017/05/nuvel1a-2kn7rxb.pdf) `nuvel1a.pdf`, SHA-256 `643eff35644bfa6b7198c5dbc562fb0533ac2edef19e027a1531863a7275b156`.

## Station velocities

[Nevada Geodetic Laboratory](https://geodesy.unr.edu/PlugNPlayPortal.php), [IGS14 MIDAS](https://geodesy.unr.edu/velocities/midas.IGS14.txt), `data/raw/midas.IGS14.txt`, SHA-256 `0e3ac38650780a517b142c07bf21be9cda8c426b37c20940d6db693c7fe9a036`. [Format](https://geodesy.unr.edu/velocities/midas.readme.txt). Use this archived release for reproducibility; [IGS20 supersedes it](https://geodesy.unr.edu/velocities/README.txt). Cite Blewitt et al. [MIDAS](https://doi.org/10.1002/2015JB012552) and [NGL](https://doi.org/10.1029/2018EO104623). Licence unconfirmed; do not redistribute, check individual station acknowledgments before publication. The opening experiment also uses the [MintPy transcription above](#future-scenarios) for six ITRF2014-PMM velocities and both [rotation files](#reconstruction-proxies).

## Pacific hotspot tracks

Gaastra, Gordon & Woodworth, [paper](https://doi.org/10.1029/2021TC006772), [v2.0 archive](https://doi.org/10.5281/zenodo.6412744). Download [workbook at 07735ea](https://raw.githubusercontent.com/Rice-Tectonics-Group/Quantification-of-PacificPlate-Hotspot-Tracks/07735ea57005f468cb6df88786e629b7216a727c/data/pa_seamount_ages_subareal_included.xlsx) as `data/raw/pacific.xlsx`, SHA-256 `27186b36b13f6d4cf7808ad27da038bc4f13a6a0a32892cd12f6b1f5d3db9b0f`. Zenodo says `other-open`; [repository licence](https://github.com/Rice-Tectonics-Group/Quantification-of-PacificPlate-Hotspot-Tracks/blob/07735ea57005f468cb6df88786e629b7216a727c/LICENSE) BSD 3-Clause, Rice Global Tectonics. Rights to underlying compilations not checked. Do not redistribute. Also needs `matthews.rot` below.

## Marine relative motion

For the articles below, `uv run --no-project --with pymupdf python` and `pymupdf.open(path)[page_index].get_text()` extract individual pages without loading every figure.

DeMets, C. (2021), Southwest Indian Ridge Chrons 1–23 plate reconstruction data: Southern ocean basin, [MGDS](https://doi.org/10.26022/IEDA/330177), [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). Cite DeMets and MGDS if publishing. See [audit](../docs/research/demets.md). The [download](https://www.marine-geo.org/tools/datasets/30177) requires reviewing the terms and selecting a purpose. The research download used the site's `POST https://api.marine-geo.org/services/download/download_accept.php` (`purpose=Research&client=DataLink&force_download=1&data_uids=2414476,2414477,2414478`). Unpack the returned tar under `data/raw/demets/`; timestamps may vary. SHA-256 for decompressed files in `MGDS_Download/PlateReconstructions_DeMets/`:

- `Nb_An_Data_2021.txt.gz`: `59b31eb12e93efd632153f8996b50757d397bb6735131e17e782ec38fba5ff54`
- `Lw_An_Data_2021.txt.gz`: `7356330c950f3433d892209efc1f40824b175fe205a8ac41cc56954bec23068f`
- `Sm_An_Data_2021.txt.gz`: `000ad075812067f0dbe5a2709ea4894e659fc36b331fb6a9595e4990caf6c686`

[DeMets, Merkouriev and Sauter full text](https://hal.science/hal-03551495v1/file/DeMets_etal_2021_SWIR_GJI.pdf), `data/raw/demets/demets-2021-hal.pdf`, SHA-256 `240b07621e27145aad32904daacc16424330c76da38449d7adb93302b735af83`, OUP copyright, no redistribution.

The [age check](../docs/research/demets-ages.md) uses Tables 1 and 8 and the GTS12 boundary values from [PmagPy pmag.py](https://github.com/PmagPy/PmagPy/blob/acd1ed5a786564d30fc5d7f653aa9cc27de803eb/pmagpy/pmag.py) ([BSD 3-Clause](https://github.com/PmagPy/PmagPy/blob/acd1ed5a786564d30fc5d7f653aa9cc27de803eb/license.txt)). Only numerical facts were transcribed.

Save the [Cande and Patriat archive](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Cande+Patriat_2015_GJI.hellinger.zip) locally as `data/raw/swir.zip`, SHA-256 `4d90cdb21d73d920b61586dc1f3a361dca272c471d0c0155632811285b69930f`. [GSFML repository](https://www.soest.hawaii.edu/PT/GSFML/HELL/index.html), [Seton et al.](https://doi.org/10.1002/2013GC005176), [source paper](https://doi.org/10.1093/gji/ggu392). Archive licence unconfirmed; exclude from redistribution. See [audit](../docs/research/marine-lineage.md).

[Cande and Patriat full text](https://insu.hal.science/insu-03580035v1/file/ggu392.pdf), consulted as `ggu392.pdf`, SHA-256 `90cfaf14728fb18e7e30ba06d7953d422de960a2f17efe6c189eb8006ee127d9`, rights retained by the publisher/authors, no redistribution. Table 1 ages and Table 2 identifications. Ages cross-checked against [GMT GSFML at 45f21ec](https://github.com/GenericMappingTools/gmt/tree/45f21ec825627ec881c3e7dd590b53e2d20d28e5/src/gsfml), `Chron_Normal.h` aligned row-wise with `GST2012n.h`, `GST2004n.h` and `CK1995n.h` (GMT LGPL, factual boundaries transcribed only). Young edge of first normal subchron for y, old edge of last normal subchron for o; C32Ay uses C32n.1n, C32y uses C32n.2n.

Additional [eligibility screen archives and checksums](../docs/research/eligibility.md#reproduce) from [GSFML HELL/DATA](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/): [Müller 1999](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Muller++_1999_SedBasinWorld.hellinger.zip), [Cande 2010](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Cande++_2010_GJI.hellinger.zip), [Gaina 1998](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_1998_JGR.hellinger.zip), [Gaina 1999](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_1999_JGR.hellinger.zip), [Williams 2011](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Williams++_2011_Tectonics.hellinger.zip). Archive licences unconfirmed. Local inventory and profile checks only, no redistribution.

Australia–Antarctica candidates (file inventories only). GSFML, archive licences unconfirmed; exclude from redistribution:

- [Whittaker et al., Science](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Whittaker++_2007_Science.hellinger.zip), `whittaker07.zip`, SHA-256 `c60454434070858ccac14658b7ae07bc954c5edb568559d45541645a24b4f3d3`, [paper](https://doi.org/10.1126/science.1143769).
- [Whittaker et al., G3](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Whittaker++_2013_G3.hellinger.zip), `whittaker13.zip`, SHA-256 `fdc4f617a9e0ad10923945423b4c5ebbbade704ed866ef2bbb1705a4f9de430b`, [paper](https://doi.org/10.1002/ggge.20120).

## Abyssal hill literature

[Survey screen](../docs/research/fabric.md). Reference copies only, no licence for redistribution verified. No bathymetry downloads. Swath metadata are linked by DOI in the screen. The numerical comparison uses the existing Matthews rotations.

* [Goff et al. scan](https://academiccommons.columbia.edu/doi/10.7916/d8-eejd-0a27/download), `data/raw/goff.pdf`, SHA-256 `bf147d4b452a5af3fdb7762d1723ac1e22016ad2c96b10fc12315bda5149e44c`.
* [Downey & Clayton](https://authors.library.caltech.edu/records/kd6zs-53138/files/Downey2007b.pdf), `data/raw/downey.pdf`, SHA-256 `6d13c82d7fd9bc602c5d0bd882285cc77963342c0428e8645a810b5956e4b8c3`.

## Paleomagnetic coverage

Vaes et al., [global apparent polar wander path data and software](https://doi.org/10.5281/zenodo.10727855), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), supporting [Earth-Science Reviews 104547](https://doi.org/10.1016/j.earscirev.2023.104547). The coverage calculation selects records and groups them by age. Source attributes and original values remain with the authors.

- [Table_S1.xlsx](https://zenodo.org/records/10727855/files/Table_S1.xlsx?download=1), SHA-256 `b8c445d21afd4ca3684c6d908aef4721d3ddfba85b5c9fea11cfc724490a783f`. Direct rotation sources and dates for the [historical comparison](../docs/research/turn-scale.md). Save under `data/raw/`. This comparison also uses the CSV below, [Cande and Patriat Table 3 and the GMT time scales](#marine-relative-motion) for the extra C30y rotation and chronology checks, respectively. Clock ties use S1 rows 102, 223–242, 277 and 279–282, and the corresponding edges from GMT `GST2012n.h` and `CK1995n.h`.
- [Table_S2.xlsx](https://zenodo.org/records/10727855/files/Table_S2.xlsx?download=1), SHA-256 `ee9c657935d75e2bf103efe0da313c0704ced346670d04a2aba4b63af6d2b3e9`. Source of plate IDs, age ranges, quality flags, study labels and south poles. The [hindcast](../docs/models/magnetic-hindcast.md) rotates selected poles, averages by study and derives latitudes.
- [Global_APWP.ipynb](https://zenodo.org/records/10727855/files/Global_APWP.ipynb?download=1), SHA-256 `2380b94a25786d1f0331ae5193d705a78ec24bbd29ac7989b50ed463bcb8d453`, inspected for selection and window definitions.
- [APWP_functions.py](https://zenodo.org/records/10727855/files/APWP_functions.py?download=1), SHA-256 `4e15010cc8c667868d1e53fb3090fd1747455fda77042027a5571c0a14a7d9cd`. The parity test runs two functions from this verified copy using local Cartesian conversions.
- [Euler_poles_plate_circuit.csv](https://zenodo.org/records/10727855/files/Euler_poles_plate_circuit.csv?download=1), SHA-256 `3e5f9687c6c8e55fb05d69e62d7609f5633cc8ffe5966be3651029a8e135ff90`. See [transfer conventions and verification](../docs/models/transfer.md).

## Ross Sea

[GSFML](https://www.soest.hawaii.edu/PT/GSFML/), [Seton et al.](https://doi.org/10.1002/2013GC005176). Archive licences unconfirmed. Keep local, exclude from redistribution. Filenames under `data/raw/` and SHA-256:

- [granot13.zip](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Granot++_2013_GRL.hellinger.zip), `7d061cb9a8b4558348697d131a8d5886e8a8c9fe9c89864f2e5ae5fbf1ca0ce5`, [Granot et al.](https://doi.org/10.1029/2012GL054181).
- [granot18.zip](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Granot+Dyment_2018_NatComms.hellinger.zip), `157a4817c9670307558cda480b31bfe3075973131da6b58fd3c3bc7a7faf1454`, and [granot18.gmt](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/IndianOcean/GSFML.Granot+Dyment_2018_NatComms.picks.gmt), `693334071d471cd423aa2ea57009571e9326648a334631e47263cb55312d3682`, [Granot & Dyment](https://doi.org/10.1038/s41467-018-05270-w). Also consulted [Figure 2](https://media.springernature.com/lw1200/springer-static/image/art%3A10.1038%2Fs41467-018-05270-w/MediaObjects/41467_2018_5270_Fig2_HTML.png) (`balleny.png`, `f03c78e8e25e399cf65b1da12f5f71874ec7eb0e8b69ae4898fc6a6a8a50b25f`, article [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), subject to third-party exceptions).
- [cande04.gmt](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/IndianOcean/GSFML.Cande+Stock_2004_GJI.picks.gmt), `f447fa4645859863d156d746f9271823cfd9540ed6b1f282d22f5381e68153e2`, [Cande & Stock](https://doi.org/10.1111/j.1365-246X.2004.02224.x).

## Greenland

[GSFML](https://www.soest.hawaii.edu/PT/GSFML/), [Seton et al.](https://doi.org/10.1002/2013GC005176). Archive licences unconfirmed; keep local and exclude from redistribution. Filenames in `data/raw/` with SHA-256:

- [gaina02.zip](https://www.soest.hawaii.edu/PT/GSFML/HELL/DATA/GSFML.Gaina++_2002_EPSL.hellinger.zip), `16c267c259b20003b187f3fdd048241a0779b0c14741377ee2147e6dd345bb82`, [Gaina, Roest & Müller](https://doi.org/10.1016/S0012-821X(02)00499-5). Only required input for the comparison.
- [atlantic.gmt](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/AtlanticOcean/GSFML.AtlanticOcean.picks.gmt), `ba89f06cc26a321fb927e6e8f7aa0a174c2416aefa2e6a116650009b2cf1e830`, coverage and chron check.
- Coverage only: [st86.gmt](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/AtlanticOcean/GSFML.Srivastava+Tapscott_1986_GeolNAm.picks.gmt), `7591a6dab60d7d701b0658fa01f9ad53862071b02bf613fd228ba9a6572dbd02`; [gaina09.gmt](https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/AtlanticOcean/GSFML.Gaina++_2009_JGeolSoc.picks.gmt), `d7386eebfbede8c29d0538700d5fb32c9a3e025300549496c7c34ac22b080042`.

Also inspected the file inventory of [hosseinpour.zip](https://se.copernicus.org/articles/4/461/2013/se-4-461-2013-supplement.zip), `d8b5b306824a4fb99d5f9b7f82059e0a0ed3e4bb4402869ffaa588a5b0ea2710` ([article](https://doi.org/10.5194/se-4-461-2013) CC BY 3.0; separate supplement terms unconfirmed). [IGS station logs](https://files.igs.org/pub/station/log/) consulted for [monument metadata](../docs/research/greenland-gps.md), terms unconfirmed. No redistribution.

## Subduction initiation

[Crameri et al.](https://doi.org/10.1038/s41467-020-17522-9), [database v1.0.0](https://doi.org/10.5281/zenodo.3756716), CC BY 4.0. Calculations use interpreted and reconstruction fields in the individual event spreadsheets. The accompanying UserGuide and boundary analyses document their definitions. Keep the original archive local. [Müller et al.](https://doi.org/10.1146/annurev-earth-060115-012211) are represented by the deprecated GPlates web service copy below. Its [metadata](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MULLER2016/MULLER2016_metadata.xml) leave rights empty and do not establish version equivalence to the paper's v1.14. Local analysis only, no redistribution. The event points and topology share model ancestry.

| Local name | Download | SHA-256 |
|---|---|---|
| `SZIdatabase1.zip` | [Zenodo](https://zenodo.org/records/3756716/files/SZIdatabase1.zip?download=1) | `128af3bf5d4a6b4d550171c108d06640ac52f4d5f13686a7f0d1b884ecf80f44` |
| `muller.rot` | [Rotations](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MULLER2016/Global_EarthByte_230-0Ma_GK07_AREPS.rot) | `f9c168d68f181bb2ff6b4ca969629b99108d44b80a5dbe7624c68a61433551a7` |
| `muller.gpmlz` | [Plate boundaries](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MULLER2016/Global_EarthByte_230-0Ma_GK07_AREPS_PlateBoundaries.gpmlz) | `f9285885224e0f6902c8c2e2e22908a90d37d17d61a5312294d28f935307dbe1` |
| `muller-blocks.gpmlz` | [Building blocks](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MULLER2016/Global_EarthByte_230-0Ma_GK07_AREPS_Topology_BuildingBlocks.gpmlz) | `0511222b700384969d35676885cad9390993dd1c7a6230d28c67eebdab6f4144` |

## Ridge cessation

[Archive screen and combined checksum](../docs/research/cessation.md#reproduce-the-metadata-screen). Store the following files in `data/raw/cessation/`. [GSFML magnetic lineations](https://www.soest.hawaii.edu/PT/GSFML/ML/index.html), licence unconfirmed, local metadata checks only. For each listed stem append `directory/GSFML.stem.picks.gmt` to `https://www.soest.hawaii.edu/PT/GSFML/ML/DATA/`. For stems marked with an asterisk omit the asterisk and also retrieve `directory/readme.stem.txt`.

* `PacificOcean`: `Eagles_2003_EPSL`, `Larter+Barker_1991_JGR`, `Larter++_2002_JGR`, `Croon++_2008_G3`, `Cande++_1995_Science`, `Tebbens++_1997_JGR`, `Tebbens+Cande_1997_JGR`, `Wilder_2003_Thesis*`, `DeMets+Traylen_2000_Tectonophys*`.
* `AtlanticOcean`: `Eagles+Scott_2014_GPC*`, `Livermore++_2005_EPSL`.
* `Marginal_BackarcBasins`: `Eagles++_2005_JGR`, `Barker+Burrell_1977_MarGeol`, `Barker_1972_EPSL`.
* `IndianOcean`: `Fournier++_2010_JGR`, `Merkouriev+DeMets_2006_G3`, `DeMets++_2005_GJI`.

The two articles in the checksum are AWI copies [eagles03.pdf](https://epic.awi.de/id/eprint/9442/1/Eag2003c.pdf) and [eagles05.pdf](https://epic.awi.de/id/eprint/10701/1/Eag2004a.pdf). Copyright retained, no redistribution.

## Atlantic surveys

[Survey identifier counts only](../docs/research/windows.md). Charles DeMets and Sergey Merkouriev via the Marine Geoscience Data System, [CC BY-NC-SA 3.0 US](https://creativecommons.org/licenses/by-nc-sa/3.0/us/). See the [associated papers and shared histories](../docs/research/eligibility.md#atlantic-follow-up-exposure-before-any-pick-fits). Review [MGDS terms](https://www.marine-geo.org/about/terms_of_use.php) and each dataset before downloading. The [research procedure above](#marine-relative-motion) used `data_uids=1782991,1782992,1782993` for the three datasets below. Save the response as `data/raw/atlantic.tar`. SHA-256 after gzip decompression:

* [Eurasia–North America](https://doi.org/10.26022/IEDA/329892), [download](https://www.marine-geo.org/tools/datasets/29892), `Eu_Na_Data.txt.gz` `313691de11cc8d1474f78a768698dcd32b511d0402ab1595a2a5edbf3ef69e8f`
* [Nubia–North America](https://doi.org/10.26022/IEDA/329893), [download](https://www.marine-geo.org/tools/datasets/29893), `Nb_Na_Data.txt.gz` `014b16d9bfbf774dfd61ad34e6e43bd07e90d28975d84e08a7e3a98745c62521`
* [Nubia–South America](https://doi.org/10.26022/IEDA/329894), [download](https://www.marine-geo.org/tools/datasets/29894), `Nb_Sa_Data.txt.gz` `291321ea05e50ccebf8775bc4d364a871bdbafed366615bfbd9d3518948e5527`

## Plate footprints

The [fault screen](../docs/research/compression.md) uses [PB2002_steps.csv](https://raw.githubusercontent.com/fraxen/tectonicplates/339b0c56563c118307b1f4542703047f5f698fae/original/PB2002_steps.csv), SHA-256 `840dd47195723826ad5c918925edf66734e5227d776a6f027bcb02d28cb5865a`. [PB2002_boundaries.dig.txt](https://raw.githubusercontent.com/fraxen/tectonicplates/339b0c56563c118307b1f4542703047f5f698fae/original/PB2002_boundaries.dig.txt), `d75631c5c85a1ccf42ba4714902d9bee973069e162403e3467b5855fb9b3efba`, helped identify sectors. Both have the same attribution and licence below. The [format description](https://github.com/fraxen/tectonicplates/blob/339b0c56563c118307b1f4542703047f5f698fae/original/README.md) defines oceanic transforms using a 20° motion tolerance. Use only step identifiers, plate codes, coordinates and classes. Rates come from the three Müller inputs above.

The [position test](../docs/models/footprint.md) uses the three Müller inputs above, the Davies grids and [PB2002_plates.dig.txt](https://raw.githubusercontent.com/fraxen/tectonicplates/339b0c56563c118307b1f4542703047f5f698fae/original/PB2002_plates.dig.txt), SHA-256 `ff7e25dbf29658d4330b38e95e876533c5cdfd292ef71fa806e2340edfa3abc0`. Contains information from [World tectonic plates and boundaries](https://github.com/fraxen/tectonicplates/tree/339b0c56563c118307b1f4542703047f5f698fae), Hugo Ahlenius, Nordpil and Peter Bird, available under the [Open Data Commons Attribution License](https://opendatacommons.org/licenses/by/1-0/). Use the original AN and AU outlines from [Bird](https://doi.org/10.1029/2001GC000252) as supplied in this collection, with [great-circle edges](https://github.com/fraxen/tectonicplates/blob/339b0c56563c118307b1f4542703047f5f698fae/original/README.md). Keep the input local.

## Reconstruction proxies

The recent rotations for four opening tests [share inputs across Matthews and Merdith](../docs/research/opening-lineage.md). See [opening.py](../src/antarctic_drift/opening.py) for the six transcribed ITRF2014-PMM vectors and stage calculation.

These are small archived copies from the [GPlates web service data tree](https://github.com/GPlates/gplates-web-service/tree/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS). The directory is labelled deprecated. The immutable links and SHA-256 digests below identify the exact files, independent of the service's current defaults. Data-specific licence for these archived copies unconfirmed; use locally in `data/raw/`, exclude from redistribution. Do not assume the software licence covers these inputs. Verify current author releases and their terms before external use.

| Local file | Source | SHA-256 |
| --- | --- | --- |
| `merdith.rot` | [Merdith paleomagnetic frame](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MERDITH2021/1000_0_rotfile_Merdith_et_al.rot) | `ffee2bcffb99b5fe8600a8b96635b01a8e8cf243e188b49a9f32cd42134e25da` |
| `matthews.rot` | [Matthews paleomagnetic frame](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MATTHEWS2016_pmag_ref/Matthews_etal_PMAG_PacificCorrected_fixed_crossovers.rot) | `fd28f7f413da390538cc3bb62770328af3ea929123670cac938c20122138f2ed` |
| `matthews.gpmlz` | [Matthews Mesozoic and Cenozoic topologies](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MATTHEWS2016_pmag_ref/Matthews_etal_GPC_2016_MesozoicCenozoic_PlateTopologies_PMAG.gpmlz) | `829fe8e52b195dba960e4c2ba85c13002386f5b14dfebe741298ed58464b38be` |
| `matthews-static.gpmlz` | [Müller static polygons in the Matthews archive](https://raw.githubusercontent.com/GPlates/gplates-web-service/6b50643209b111843875b6d8b6c2adea22d6836a/django/GWS/data/deprecated/MODELS/MATTHEWS2016_pmag_ref/Muller_etal_AREPS_2016_StaticPolygons.gpmlz) | `e5c814c9ef0a6e08f065594cdf542e5cb5c5d56728e154118aee32f9c7cfcd42` |

Inspect the records for Antarctica (802) relative to Africa (701) at 10.9, 20.1 and 33.1 Ma. They have the same rotations and cite the same Royer et al. work in both files. The African rotations use different polar wander paths (see each 701 sequence). This pair can check sensitivity, with substantial shared ancestry. The [model catalogue](https://github.com/GPlates/plate-model-manager/blob/master/config/models_raw_data.json) describes Merdith's paleomagnetic frame and its unconstrained longitudes. Its [Zenodo entry](https://doi.org/10.5281/zenodo.10346399) is a candidate for a release comparison; byte equivalence to this archive has not been checked.
