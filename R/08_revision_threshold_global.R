#' ============================================================================
#' REVISION 1 - Threshold sensitivity on the FULL global dataset (11,214 cities)
#' Reviewer 3 concern: sensitivity based on only 44 cities. Threshold sensitivity
#' does NOT require GEE re-export: the cleaned data stores per-cell cover
#' fractions at 500 m, so class membership can be recomputed at any presence
#' threshold locally. This extends threshold sensitivity from 44 -> all cities.
#' (Resolution sensitivity still needs GEE re-aggregation; not done here.)
#'
#' Run after 01_load_clean.R (requires output/df_clean.rds).
#' Produces Supplementary Table 9.
#' ============================================================================

suppressPackageStartupMessages({ library(tidyverse) })

out_dir <- "output/revision1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df <- readRDS("output/df_clean.rds")
cat("Loaded", format(nrow(df), big.mark = ","), "cells,",
    n_distinct(df$city_id), "cities\n\n")

comps <- c("T","G","B","W","P","L","M","H")
frac  <- as.matrix(df[, comps])   # cover fractions per cell
city_id <- df$city_id
LST <- df$LST

# Build class string for a given threshold (vectorized over cells)
class_at <- function(thr) {
  present <- frac > thr
  out <- character(nrow(present))
  for (j in seq_along(comps)) {
    hit <- present[, j]
    out[hit] <- paste0(out[hit], comps[j])
  }
  out
}

thresholds <- c(0.01, 0.05, 0.10, 0.15, 0.20)

tree_cooling_at <- function(cls) {
  d <- tibble(city_id = city_id, sturla_class = cls, LST = LST) %>%
    filter(sturla_class != "")
  cs <- d %>%
    group_by(city_id, sturla_class) %>%
    summarize(mean_LST = mean(LST), n_cells = n(), .groups = "drop") %>%
    filter(n_cells >= 30) %>%
    group_by(sturla_class) %>%
    summarize(n_cities = n(), mean_LST_city = mean(mean_LST), .groups = "drop") %>%
    filter(n_cities >= 5)
  pairs <- cs %>%
    filter(!str_detect(sturla_class, "T")) %>%
    mutate(with_T = paste0("T", sturla_class)) %>%
    inner_join(cs %>% select(sturla_class, mean_LST_T = mean_LST_city),
               by = c("with_T" = "sturla_class")) %>%
    mutate(tree_effect = mean_LST_city - mean_LST_T)
  list(n_classes = length(unique(cls[cls != ""])),
       n_stable_classes = nrow(cs),
       n_pairs = nrow(pairs),
       tree_cooling = if (nrow(pairs) > 0) mean(pairs$tree_effect) else NA_real_)
}

res <- map_dfr(thresholds, function(thr) {
  cat("Threshold", thr, "...\n")
  cls <- class_at(thr)
  r <- tree_cooling_at(cls)
  tibble(threshold = thr, n_classes = r$n_classes,
         n_stable_classes = r$n_stable_classes,
         n_tree_pairs = r$n_pairs, tree_cooling_C = r$tree_cooling)
}) %>% mutate(across(where(is.numeric), ~round(.x, 3)))

cat("\n== Global threshold sensitivity (all 11,214 cities) ==\n")
print(res)
write_csv(res, file.path(out_dir, "Table_Threshold_Sensitivity_GLOBAL.csv"))
cat("\nDONE. Output in:", out_dir, "\n")
