#' ============================================================================
#' STURLA - ORCHESTRATOR
#' ============================================================================
#'
#' Runs the full R analysis pipeline in order. Assumes the GEE-exported CSVs
#' have been placed in the project's `data/` folder (see project README for
#' details on running the Earth Engine script and downloading the CSVs).
#'
#' Pipeline:
#'   1. 01_load_clean.R              - load CSVs, dedupe, clean, save RDS
#'   2. 02_main_analysis.R           - class statistics, ANOVA/Tukey,
#'                                     cross-city consistency, component effects
#'   3. 04_climate_stratification.R  - tree + height effects by climate
#'   4. 05_figures.R                 - main and extended-data figures
#'   5. 06_sensitivity.R             - resolution and threshold sensitivity
#'   6. 07_water_aridity_figure.R    - Supplementary Fig 5
#'   7. 08_threshold_sensitivity_global.R - threshold sensitivity, all cities
#'                                          (Supplementary Table 9)
#'   8. 09_consistency_robustness.R       - consistency excluding strong-signal
#'                                          classes (Supplementary Table 10)
#'   9. 10_subset_representativeness.R    - sensitivity-subset representativeness
#'                                          (Supplementary Table 8)
#'  10. 11_threshold_sensitivity_figure.R - Supplementary Fig 2
#'
#' Run from the project root:
#'   Rscript R/00_run_all.R
#'
#' Or source individual scripts in an interactive R session.
#' ============================================================================

cat("\n", strrep("#", 70), "\n", sep = "")
cat("# STURLA - FULL ANALYSIS PIPELINE\n")
cat("# Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("#", 70), "\n\n", sep = "")

t0 <- Sys.time()

script_dir <- here::here("R")

source(file.path(script_dir, "01_load_clean.R"))
source(file.path(script_dir, "02_main_analysis.R"))
source(file.path(script_dir, "04_climate_stratification.R"))
source(file.path(script_dir, "05_figures.R"))
source(file.path(script_dir, "06_sensitivity.R"))
source(file.path(script_dir, "07_water_aridity_figure.R"))
source(file.path(script_dir, "08_threshold_sensitivity_global.R"))
source(file.path(script_dir, "09_consistency_robustness.R"))
source(file.path(script_dir, "10_subset_representativeness.R"))
source(file.path(script_dir, "11_threshold_sensitivity_figure.R"))

t1 <- Sys.time()
elapsed <- round(as.numeric(difftime(t1, t0, units = "mins")), 1)

cat("\n", strrep("#", 70), "\n", sep = "")
cat("# PIPELINE COMPLETE\n")
cat("# Elapsed:", elapsed, "min\n")
cat("# Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("#", 70), "\n", sep = "")
