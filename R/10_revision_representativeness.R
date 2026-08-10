#' ============================================================================
#' REVISION 1 - Representativeness of the sensitivity-subset cities
#' Reviewer 3: "selection criteria for these cities should be described and their
#' representativeness demonstrated w.r.t. city size, region, climate, morphology."
#'
#' Compares the sensitivity-subset cities against the full global set on:
#'   region, climate, population (size), morphology (component fractions),
#'   thermal level (mean LST), and structural richness.
#'
#' Run after 01_load_clean.R (requires output/df_clean.rds and the
#' sensitivity-sample export data/STURLA_Sensitivity_n5perRegion.csv).
#' Produces Supplementary Table 8.
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vroom)
})

out_dir <- "output/revision1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

strip_bom <- function(x) if (is.character(x)) gsub("﻿", "", x) else x

# ---- Full global set (city-level attributes) --------------------------------
df <- readRDS("output/df_clean.rds")

city_attr <- df %>%
  group_by(city_id, city_name, country, region, climate) %>%
  summarize(
    population = first(population),
    n_cells    = n(),
    richness   = n_distinct(sturla_class),
    mean_LST   = mean(LST),
    frac_T = mean(T), frac_G = mean(G), frac_B = mean(B),
    frac_W = mean(W), frac_P = mean(P),
    frac_L = mean(L), frac_M = mean(M), frac_H = mean(H),
    .groups = "drop"
  ) %>%
  mutate(log_pop = log10(population + 1))

cat("Full set: ", nrow(city_attr), "cities\n")

# ---- Sensitivity-subset city ids --------------------------------------------
s <- vroom("data/STURLA_Sensitivity_n5perRegion.csv",
           show_col_types = FALSE, progress = FALSE, altrep = FALSE) %>%
  mutate(across(where(is.character), strip_bom),
         city_id = paste(city_name, country, sep = "_"))

subset_ids <- sort(unique(s$city_id))
cat("Sensitivity subset:", length(subset_ids), "unique cities\n")

matched <- subset_ids[subset_ids %in% city_attr$city_id]
unmatched <- subset_ids[!subset_ids %in% city_attr$city_id]
cat("Matched to main df:", length(matched), "\n")
if (length(unmatched) > 0) {
  cat("UNMATCHED (not in main df):\n"); print(unmatched)
}

city_attr <- city_attr %>% mutate(in_subset = city_id %in% subset_ids)
subset_attr <- city_attr %>% filter(in_subset)

# Save the subset city table (for a supplementary table)
subset_out <- subset_attr %>%
  select(city_name, country, region, climate, population, n_cells,
         richness, mean_LST, frac_T, frac_G, frac_B, frac_W, frac_P,
         frac_L, frac_M, frac_H) %>%
  arrange(region, desc(population)) %>%
  mutate(across(starts_with("frac_"), ~round(.x, 3)),
         mean_LST = round(mean_LST, 1))
write_csv(subset_out, file.path(out_dir, "Table_Sensitivity_Subset_Cities.csv"))

# ---- Categorical representativeness: region & climate -----------------------
region_tab <- city_attr %>%
  group_by(region) %>%
  summarize(full_n = n(), full_pct = 100 * n() / nrow(city_attr),
            subset_n = sum(in_subset), .groups = "drop") %>%
  mutate(subset_pct = 100 * subset_n / sum(subset_n)) %>%
  arrange(desc(full_n))
write_csv(region_tab, file.path(out_dir, "Table_Repr_Region.csv"))
cat("\n== Region ==\n"); print(region_tab)

climate_tab <- city_attr %>%
  group_by(climate) %>%
  summarize(full_n = n(), full_pct = 100 * n() / nrow(city_attr),
            subset_n = sum(in_subset), .groups = "drop") %>%
  mutate(subset_pct = 100 * subset_n / sum(subset_n)) %>%
  arrange(desc(full_n))
write_csv(climate_tab, file.path(out_dir, "Table_Repr_Climate.csv"))
cat("\n== Climate ==\n"); print(climate_tab)

# ---- Continuous representativeness: distribution comparison + KS -------------
cont_vars <- c("log_pop", "population", "mean_LST", "richness",
               "frac_T", "frac_G", "frac_B", "frac_W", "frac_P",
               "frac_L", "frac_M", "frac_H")

cont_compare <- map_dfr(cont_vars, function(v) {
  full_v   <- city_attr[[v]]
  subset_v <- subset_attr[[v]]
  ks <- suppressWarnings(ks.test(subset_v, full_v))
  tibble(
    variable   = v,
    full_median = median(full_v, na.rm = TRUE),
    full_p05    = quantile(full_v, 0.05, na.rm = TRUE),
    full_p95    = quantile(full_v, 0.95, na.rm = TRUE),
    subset_median = median(subset_v, na.rm = TRUE),
    subset_min    = min(subset_v, na.rm = TRUE),
    subset_max    = max(subset_v, na.rm = TRUE),
    ks_D = as.numeric(ks$statistic),
    ks_p = ks$p.value
  )
}) %>% mutate(across(where(is.numeric), ~round(.x, 4)))
write_csv(cont_compare, file.path(out_dir, "Table_Repr_Continuous.csv"))
cat("\n== Continuous (subset vs full, KS test) ==\n")
print(cont_compare)

# Coverage of the population size range: which global percentile does each
# subset city fall in?
pop_ecdf <- ecdf(city_attr$population)
subset_pct_rank <- pop_ecdf(subset_attr$population)
cat("\nPopulation percentile coverage of subset cities:\n")
cat("  min pct-rank:", round(100 * min(subset_pct_rank), 1),
    " max pct-rank:", round(100 * max(subset_pct_rank), 1), "\n")
cat("  n subset cities below global median pop:",
    sum(subset_pct_rank < 0.5), "/", length(subset_pct_rank), "\n")

cat("\nDONE. Outputs in:", out_dir, "\n")
