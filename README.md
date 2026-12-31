# Climate policy uncertainty and New Zealand agriculture

Code, results and paper draft for the effects of a newspaper-based New Zealand Climate Policy
Uncertainty (CPU) index on agricultural expectations and output, 2000Q1–2025Q4.

## Method

The responses are estimated with lag-augmented local projections (Montiel Olea & Plagborg-Møller, 2021):
- **Lags:** 5 lags of CPU, NZ EPU, world dairy price growth, GDP growth, inflation, the OCR and the outcome.
- **Drought:** a soil-dryness index enters contemporaneously and with 5 lags.
- **Inference:** HC3 standard errors with 90% and 68% bands, for horizons h = 0–12.

Two versions are reported:
- **Full sample:** no COVID control.
- **Baseline:** adds the COVID-19 alert-level 3–4 dummy, aligned with the outcome date.

## Layout

| Path | Contents |
|---|---|
| `R/00_run_all.R` | Runs the whole pipeline; run it from this folder with `Rscript R/00_run_all.R` |
| `R/01_build_panel.R` | Builds the quarterly panels from the raw files |
| `R/02_replicate.R` | Replicates the original dissertation estimates; cross-checks `lp_la()` against `dynlm` |
| `R/03_gating.R` | First-round checks on the interim specification |
| `R/04_phaseB.R` | Main model, robustness checks, pooled h = 2–5 estimates |
| `R/05_fig_covid_control.R` | Full-sample vs baseline figures (CPU first and CPU last) |
| `R/06_fig_cpu_index.R` | CPU index figure |
| `R/19_fig_cpu_epu.R` | CPU index against EPU |
| `R/23_fig_cpu_basaglia.R` | CPU index against the Basaglia et al. (2025) New Zealand index |
| `R/24_basaglia_appendix.R` | Appendix results using the Basaglia et al. (2025) index |
| `R/lp_functions.R`, `R/plot_functions.R` | Local-projection estimator and plotting helpers |
| `R/extract_rbnz_fig3.py` | Recovers the soil-dryness series from Figure 3 of RBNZ Analytical Note AN2026/08 |
| `data/raw_new/` | Soil-dryness and drought-episode series extracted from that figure |
| `output/tables/`, `output/figures/` | Estimates and figures |
| `paper/` | LaTeX draft (`main.tex`, `references.bib`, `figures/`) |

## Data

The estimation panels (`data/panel.csv`, `data/panel_b.csv`) are **not included**, because they contain licensed ANZ data. `R/01_build_panel.R` rebuilds them from raw files placed outside this repository:
- `../final/Climate Policy Dissertation/*.xlsx`: CPU index (own construction from Newztext), Stats NZ macro series, RBNZ OCR and agricultural lending, and the ANZ Business Outlook agricultural sub-indices.
- `../final/sector_gdp.csv`: Stats NZ GDP(P) by industry, seasonally adjusted, quarter-on-quarter %.
- `../final/commodity prices.csv`: ANZ Commodity Price Index, monthly (world-price and NZD terms).
- `../final/New_Zealand_EPU_Data (1).xlsx`: NZ Economic Policy Uncertainty from policyuncertainty.com.

`data/raw_new/basaglia_cpu_nz_monthly.csv` is the monthly New Zealand climate policy uncertainty series of Basaglia et al. (2025), *Climate policy uncertainty and firms' and investors' behavior*, from policyuncertainty.com.

The soil-dryness index is from Chipeniuk, Jacob & Turnip (2026), *El Niño, droughts and the New Zealand business cycle*, RBNZ Analytical Note AN2026/08, Figure 3.

## Requirements

- R 4.5 with readxl, dynlm, sandwich, lmtest, zoo, ggplot2 and patchwork.
- Python 3 for the figure extractor only.
