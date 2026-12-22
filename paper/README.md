# Scenario-Audit Preprint

This directory holds a solo-authored research preprint by Joshua Blake Smith (Independent Researcher, Utah, USA). It is being prepared for posting on EarthArXiv as a non-peer-reviewed preprint, with the code and data release archived on Zenodo. The licence is CC BY 4.0.

> *Auditing Future-Supercontinent Scenarios for Antarctica: Kinematic Discrepancies, Conditional Geometry, and Forecast-Validation Limits*

EarthArXiv accepts a single PDF, so `main.pdf` contains the manuscript followed by its Supporting Information. Every page carries a header identifying the paper as a non-peer-reviewed EarthArXiv preprint.

## Contents

- `main.tex` / `main.pdf`: the preprint. It contains:
  - Key Points, Abstract, and Plain Language Summary;
  - Sections 1–6, with Table 1 and Figures 1–3;
  - Open Research, and Acknowledgments and Declarations;
  - References;
  - the appended Supporting Information.
- `supporting_information.tex`: the Supporting Information body, included by `main.tex` after the references. It has Texts S1–S4, Tables S1–S7, and Figures S1–S2:
  - cross-product consistency checks and continuous clock-shift sensitivity bounds (Tables S1–S2);
  - rigid-seafloor, turn-rate, and $+200$\,Myr spin-axis sensitivity tables plus TPW-model look-ahead audit (Tables S3–S5);
  - negative forecasting attempts: rolling historical benchmark proxy and 11\,Myr SEIR seafloor rewind (Table S6, Figure S1);
  - precursor screens and paleomagnetic/marine archive validation limits (Table S7, Figure S2).

  It doesn't compile on its own.
- `references.bib`: the bibliography. Entries were checked against Crossref, DataCite, OpenAlex and publisher DOI records. Each citation's support for its claim was then checked against the full text where available, and otherwise against the abstract. The audit is recorded in `docs/research/citation-audit.md`.
- `make_figures.py`: generates all five figures in `figures/` (vector PDF plus PNG preview) from local `data/raw/` inputs and `src/antarctic_drift/` (including Figure 1a's Davies et al. initial vectors, computed directly from the original GPlates rotation files in `data/raw/davies-check/` via `src/antarctic_drift/davies.py`). One input is transcribed and documented:
  - the marine holdout counts in Supporting Information Figure S2b (`fig5_validation_limits`), from Supporting Information Table S7 and `docs/research/eligibility.md`.
- `figures/`: the generated figures (`fig1_gps_clock`, `fig2_maps_overlap`, `fig3_polar_tpw` for Main Figures 1–3; `fig4_benchmark_rewind`, `fig5_validation_limits` for Supporting Information Figures S1–S2).

## Build

1. Download the free primary inputs listed in the root `README.md` into `data/raw/` (including the manual Mendeley Data download of the Davies et al. rotation files into `data/raw/davies-check/`), then sync the Python environment (`uv sync --locked`).
2. Regenerate the figures from the repository root:
   ```sh
   uv run --locked --with matplotlib python paper/make_figures.py
   ```
3. Compile the preprint from `paper/`:
   ```sh
   pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
   ```
