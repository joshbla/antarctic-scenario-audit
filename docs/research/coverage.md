# How many direct tests can the magnetic record support?

**Decision.** Treat the reconstruction pilot as a test of methods. Direct magnetic observations in the Vaes compilation are too concentrated in time to measure the reliability of a long-range forecast of Antarctica alone. A possible next test combines global magnetic observations with relative plate rotations, with explicit uncertainty about those rotations. Distinguish that result from evidence on Antarctica itself.

## Count from primary data

Source: Vaes et al., [versioned archive](https://doi.org/10.5281/zenodo.10727855), CC BY 4.0. File hashes and links in `data/SOURCES.md`. To reproduce, use row 3 of Table S2 as headers. The workbook has 14 records with `plateID = 802`. Apply the selection in `Global_APWP.ipynb`: `excl == 0`, `Deenen != False`, and `max_age − min_age <= 20`. Preserve the text codes A and B in Deenen; the boolean false entries are the ones removed. Of 408 rows with zero exclusion flag, 58 have false in that field. The joint filter retains 350 rows globally, **seven on plate 802**. Grouping those seven by the reported age ranges gives:

| Ages covered (Ma) | Records | Table S2 names or localities |
|---|---:|---|
| 0–3 | 3 | OlivaUrcia16, Baraldo03, Camps01 |
| 24–30 | 1 | Kerguelen islands |
| 179–187 | 3 | Kirkpatrick basalts at Northern Victoria Land and Gair Mesa; Ferrar dolerites at Northern Prince Albert Mountains |

Each row spans the minimum and maximum reported ages in that cluster, including any gaps. Plate membership includes islands. The result does not imply exactly seven independent observations or completeness beyond this specific compilation. Multiple records around the same event cannot produce multiple independent tests of a 100 Myr forecast. The coverage audit used metadata only; no reserved latitude errors were evaluated.

## Global coverage and leakage

Additional calculation on the same filtered rows: for a bin starting at `t`, keep only rows with `t <= min_age <= max_age < t+20`. For starts 0, 20, …, 300 Ma the row counts are `84, 24, 15, 25, 15, 12, 17, 5, 4, 8, 6, 4, 18, 7, 14, 1`. This strict split drops records spanning edges; age uncertainty makes apparent coverage sensitive to the bin definition. It identifies the sparsest intervals before choosing any model.

`Global_APWP.ipynb` sets `window_length = 20`; `running_mean_APWP` in `APWP_functions.py` uses a centred age window except for the youngest endpoint treatment. A pole labelled 100 Ma can use information as young as 90 Ma. This is appropriate for estimating a past path. Using it unaltered as a state available at 100 Ma risks looking ahead. This observation concerns the Vaes implementation. The rotation files in the pilot require their own audit.

**Implication for validation.** Split original observations before fitting paths. For a forecast issued at age `t`, a training row must have `min_age >= t`; reserve younger non-overlapping rows for scoring. Keep study groups intact and track shared plate circuits. A result using reconstructed future relative motion to express the score in the Antarctic frame must identify it as target-side information and quantify transfer error. Never pass those younger rotations to the forecast. If the usable windows are few, report individual errors and withhold calibration claims.

## Can direct observations from other plates supply a velocity benchmark?

**Development sample.** Count opportunities to estimate motion from two older windows and predict the next younger one, all on a single plate with no circuit transfer. For 20 Myr bins, only Eurasia (301) qualifies, with target bins starting at 180 and 240 Ma. Requiring two study labels in each window leaves only 240 Ma. For 40 Myr bins, seven triples qualify with one label and none with two. Several triples share observations. The wider bins also admit a final partial period beyond 300 Ma. These counts apply to one alignment of the bins and to nominal plate IDs. Neither distinct labels nor plate IDs guarantee independent motion histories.

Reproduce from [Table S2](../../data/SOURCES.md#paleomagnetic-coverage) using the [development filter](../../src/antarctic_drift/magnetic.py). Keep only studies appearing in exactly one of a triple's windows on that plate:

```sh
uv run --locked python - <<'PY'
from antarctic_drift.magnetic import development_records
records = development_records()
for width in (20, 40):
    for n in (1, 2):
        cases = []
        for plate in sorted({r.plate for r in records}):
            bins = [{r.study for r in records if r.plate == plate and t <= r.low <= r.high < t + width}
                    for t in range(100, 320, width)]
            for j, (a, b, c) in enumerate(zip(bins, bins[1:], bins[2:])):
                if min(len(a-b-c), len(b-a-c), len(c-a-b)) >= n:
                    cases.append((plate, 100+j*width))
        print(width, n, cases)
PY
```

**Decision.** A multi-plate score based on these windows would depend on very few histories. The counts give no reason to spend the reserved observations on this design.
