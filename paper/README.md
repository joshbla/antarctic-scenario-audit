# Scenario-Audit Preprint

This directory holds a solo-authored research preprint by Joshua Blake Smith (Independent Researcher, Utah, USA). It is being prepared for posting on EarthArXiv as a non-peer-reviewed preprint, with the code and data release archived on Zenodo. The licence is CC BY 4.0.

> *Auditing Future-Supercontinent Scenarios for Antarctica: Kinematic Discrepancies, Conditional Geometry, and Forecast-Validation Limits*

EarthArXiv accepts a single PDF, so `main.pdf` contains the manuscript followed by its Supporting Information. Every page carries a header identifying the paper as a non-peer-reviewed EarthArXiv preprint.

## Contents

- `main.tex` / `main.pdf`: the preprint. It contains:
  - Key Points, Abstract and Plain Language Summary;
  - Sections 1–6, with Tables 1–4 and Figures 1–5;
  - Open Research, and Acknowledgments and Declarations;
  - References;
  - the appended Supporting Information.
- `supporting_information.tex`: the Supporting Information body, included by `main.tex` after the references. It has Texts S1–S4 and Tables S1–S5:
  - cross-product consistency checks;
  - rigid-seafloor and turn-rate sensitivity tables;
  - 20.1 Ma historical-stage alternatives;
  - precursor screens;
  - paleomagnetic, TPW and marine archive inventories.

  It doesn't compile on its own.
- `references.bib`: the bibliography. Entries were checked against Crossref, DataCite, OpenAlex and publisher DOI records. Each citation's support for its claim was then checked against the full text where available, and otherwise against the abstract. The audit is recorded in `docs/research/citation-audit.md`.
- `make_figures.py`: generates all five figures in `figures/` (vector PDF plus PNG preview) from local `data/raw/` inputs and `src/antarctic_drift/` (including Figure 1a's Davies et al. initial vectors, computed directly from the original GPlates rotation files in `data/raw/davies-check/` via `src/antarctic_drift/davies.py`). One input is transcribed and documented:
  - the marine holdout counts in Figure 5b, from Supporting Information Table S5 and `docs/research/eligibility.md`.
- `figures/`: the generated figures (`fig1_gps_clock`, `fig2_maps_overlap`, `fig3_polar_tpw`, `fig4_benchmark_rewind`, `fig5_validation_limits`).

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
