# STURLA Global

Companion code and data for the article:

> Kremer, P. (2026). *Scaling urban structure-temperature analysis: Global application of the STURLA classification to 11,214 urban areas.* Urban Climate. <https://doi.org/10.1016/j.uclim.2026.103096>

This repository contains the Google Earth Engine processing script and R analysis pipeline used to apply the **STURLA** (Structure of Urban Landscapes) classification to global urban areas and quantify class-level land surface temperature signatures.

## Overview

The pipeline has two stages:

1. **Earth Engine processing** (`STURLA_Global_GEE.js`) — for each urban centre in the GHS Urban Centre Database, computes the eight STURLA components (T, G, B, W, P, L, M, H) at 500 m resolution from ESA WorldCover and GHS-BUILT-C, computes a per-pixel QA-masked Landsat surface temperature composite, and exports per-cell CSV files to Google Drive.
2. **R analysis** (`R/`) — loads the GEE-exported CSVs, deduplicates and cleans, computes class statistics, ANOVA/Tukey, cross-city Spearman consistency, matched-pair component effects, climate stratification, sensitivity, and main + supplementary figures.

## Repository structure

```
.
├── STURLA_Global_GEE.js              Earth Engine script (run first)
├── R/                                R analysis pipeline
│   ├── 00_run_all.R                  orchestrator
│   ├── 01_load_clean.R               load CSVs, dedupe, save RDS
│   ├── 02_main_analysis.R            class stats + ANOVA + Spearman + components
│   ├── 04_climate_stratification.R   tree + height effects by climate
│   ├── 05_figures.R                  Figs 1-5 + Extended Figs 1-4
│   ├── 06_sensitivity.R              resolution + threshold sensitivity
│   ├── 07_water_aridity_figure.R     Supplementary Fig 5
│   ├── 08_revision_threshold_global.R    threshold sensitivity, all 11,214 cities (Supp Table 9)
│   ├── 09_revision_strongsignal.R        consistency excluding strong-signal classes (Supp Table 10)
│   ├── 10_revision_representativeness.R  sensitivity-subset representativeness (Supp Table 8)
│   └── 11_revision_suppfig2.R            Supplementary Fig 2
├── data/                             user-provided inputs (see below)
├── output/                           created by R scripts (not committed)
├── results/                          released processed outputs of the published analysis
├── LICENSE                           MIT
└── CITATION.cff                      machine-readable citation metadata
```

The `results/` folder contains the processed tables and figures underlying the
published article, including the urban-area-level dataset
(`results/supplementary/Table_City_Diversity_with_Aridity.csv`); see
[results/README.md](results/README.md) for a map from files to manuscript
tables and figures. Scripts `08`-`11` were added during peer review to address
reviewer requests (global threshold sensitivity, strong-signal exclusion, and
sensitivity-subset representativeness).

## Requirements

**Earth Engine.** A free, non-commercial Earth Engine account is sufficient. Concurrent task limits will spread the run over 1–3 days for the full global dataset.

**R 4.3+** with the following packages:

```r
install.packages(c(
  "tidyverse", "vroom", "vegan", "scales", "viridis",
  "patchwork", "ggrepel", "broom", "here"
))
```

## Step 1 — Earth Engine processing

### 1a. Build the urban-centre asset

The script reads city centroid points from a Feature​Collection asset whose path is set in `CONFIG.UCDB_ASSET`. The asset is built from the public **GHS Urban Centre Database (GHS-UCDB) R2019A** release:

1. Download GHS-UCDB R2019A from the GHSL portal: <https://ghsl.jrc.ec.europa.eu/download.php>
2. Filter to urban centres with population ≥ 50,000 (field `P15` or equivalent).
3. Compute the centroid of each polygon and keep the original attribute fields, in particular: `F_GC_UCN_M` (city name), `F_GC_CNT_G` (country), `F_GC_DEV_U` (UN region), `F_GC_POP_T` (population).
4. Upload the resulting point Feature​Collection as a private Earth Engine asset (e.g. `projects/YOUR_GEE_PROJECT/assets/GHS_UCDB_centroids`).
5. Update `CONFIG.UCDB_ASSET` in `STURLA_Global_GEE.js` to point at this asset.

Field-name customisations can be made in `CONFIG.FIELDS`.

### 1b. Run exports

In the Earth Engine Code Editor, paste `STURLA_Global_GEE.js` into a new file. Scroll to the **RUN PLAN** block at the bottom and uncomment one or more lines, then click *Run*. Each line creates a Drive export task that you launch from the *Tasks* panel.

The full global dataset is exported as ~140 separate CSV files (one per region or per country chunk) to a Drive folder named in `CONFIG.exportFolder`. Plan for 1–3 days of cumulative export time on a non-commercial account.

Download the CSVs to the `data/` folder of this repository.

## Step 2 — R analysis

### 2a. Optional: build the per-city aridity-index file

Supplementary Fig 5 and the climate-dependent water-cooling analysis (Section 3.5.2) require a per-city aridity index. Generate `data/city_aridity_index.csv` with these columns:

| column | description |
|---|---|
| `city_id` | `<city_name>_<country>` (must match the city_id constructed in `01_load_clean.R`) |
| `aridity_index` | CGIAR Global Aridity Index v3 value at the city centroid |
| `aridity_class` | one of: `Hyper-arid`, `Arid`, `Semi-arid`, `Sub-humid`, `Humid` (UNEP boundaries: <0.03, <0.20, <0.50, <0.65, ≥0.65) |

The CGIAR Global Aridity Index v3 is available at <https://csidotinfo.wordpress.com/data/global-aridity-and-pet-database/> and is also accessible in Earth Engine as `projects/sat-io/open-datasets/global_aridity_index_v3/aridity_index_annual`. Sample at city centroids using `image.reduceRegions(collection: cityCentroids, reducer: ee.Reducer.first(), scale: 1000)` and export.

If `data/city_aridity_index.csv` is not present, scripts skip the aridity steps and other analyses still run.

### 2b. Run the pipeline

```bash
# from project root
Rscript R/00_run_all.R
```

Expected wall-clock time on a typical desktop:

- `01_load_clean.R`: ~2 minutes (~5 M rows from ~140 CSVs)
- `02_main_analysis.R`: ~90 minutes (ANOVA/Tukey on 5 M rows; Spearman matrix on ~500 cities)
- `04_climate_stratification.R`: <1 minute
- `05_figures.R`: ~5 minutes
- `06_sensitivity.R`: <1 minute
- `07_water_aridity_figure.R`: <1 minute

Outputs are written to `output/`:

- `output/main/` — Figures 1–5 and main-text tables
- `output/extended/` — Extended Data figures
- `output/supplementary/` — Supplementary tables
- `output/new_analytics/` — Climate stratification and other supporting tables
- `output/df_clean.rds` — cleaned analytical sample (cached for re-use)

## Reproducing key manuscript numbers

| Metric | Value | Produced by |
|---|---|---|
| Total cells | 5.16 M | `01_load_clean.R` |
| Total cities | 11,214 | `01_load_clean.R` |
| Unique STURLA classes | 220 | `02_main_analysis.R` (Table 0) |
| Classes for 90% coverage | 27 | `02_main_analysis.R` |
| Cell-level η² | 0.36 | `02_main_analysis.R` |
| Mean cross-city Spearman | 0.71 | `02_main_analysis.R` (Table 3) |
| Tree-presence cooling (matched mean) | 3.0°C | `02_main_analysis.R` |
| Tree-presence cooling (with bare) | 4.9°C | `02_main_analysis.R` |
| Tree-presence cooling (with water) | 0.08°C | `02_main_analysis.R` |
| Water cooling in arid climates | 9.6°C | `07_water_aridity_figure.R` |
| Water cooling in humid climates | 3.4°C | `07_water_aridity_figure.R` |
| W × aridity interaction β | 4.10 | `02_main_analysis.R` |
| Highrise matched pair (PL vs PLH) | 2.3°C cooler with highrise | `02_main_analysis.R` |
| Midrise matched pairs (L→LM, n=15) | +0.6°C | `02_main_analysis.R` |

## Data sources (all public)

- **ESA WorldCover 2021 v200**: land cover. Zanaga et al. (2022). <https://worldcover2021.esa.int>
- **GHS-BUILT-C R2023A (2018)**: building characteristics, 10 m. Pesaresi & Politis (2023). <https://ghsl.jrc.ec.europa.eu>
- **GHS-SMOD R2022A (2020 epoch)**: settlement model. Schiavina et al. (2022). <https://ghsl.jrc.ec.europa.eu>
- **GHS-UCDB R2019A**: urban centre database. Florczyk et al. (2019). <https://ghsl.jrc.ec.europa.eu>
- **Landsat 8/9 Collection 2 Level-2**: surface temperature, 30 m delivered. USGS EROS Center (2020).
- **CGIAR Global Aridity Index v3**: aridity. Zomer et al. (2022).
- **Köppen-Geiger present-day climate**: 1 km. Beck et al. (2018).

## License

Code: MIT (see [LICENSE](LICENSE)). Data products from the sources above carry their own licenses.

## Citation

If you use this code, please cite the manuscript. A machine-readable citation file is in [CITATION.cff](CITATION.cff).
