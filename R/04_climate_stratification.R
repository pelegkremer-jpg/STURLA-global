#' ============================================================================
#' STURLA - CLIMATE STRATIFICATION
#' ============================================================================
#'
#' stratifies the matched-pair component effects (tree cooling and
#' building height) by Koppen-Geiger climate zone (Tropical, Subtropical,
#' Temperate, Continental). Directly addresses the implicit critique that
#' structure-temperature relationships might not generalize across climates.
#'
#' Outputs:
#'   - new_analytics/Table_Tree_Cooling_by_Climate.csv
#'   - new_analytics/Table_Tree_Cooling_by_Climate_Surface.csv
#'   - new_analytics/Table_Building_Height_by_Climate.csv
#'   - new_analytics/Table_Climate_Sensitivity_Summary.csv
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

config <- list(
  output_folder = here::here("output"),
  presence_threshold = 0.05,
  min_cells_per_city_class = 30,
  min_cities_for_comparison = 5
)

cat("\n", strrep("=", 70), "\n", sep = "")
cat("CLIMATE STRATIFICATION\n")
cat(strrep("=", 70), "\n\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

df <- readRDS(file.path(config$output_folder, "df_clean.rds"))
cat("Loaded df_clean.rds:", format(nrow(df), big.mark = ","), "rows\n\n")

climates <- sort(unique(df$climate))
cat("Climate zones:", paste(climates, collapse = ", "), "\n\n")

# Helper: compute class-level city-level temperature stats for a subset
compute_city_class_stats <- function(d, label) {
  city_means <- d %>%
    group_by(city_id, sturla_class) %>%
    summarize(mean_LST = mean(LST), n_cells = n(), .groups = "drop") %>%
    filter(n_cells >= config$min_cells_per_city_class)

  city_means %>%
    group_by(sturla_class) %>%
    summarize(n_cities = n(),
              mean_LST_city = mean(mean_LST),
              sd_LST_city = sd(mean_LST),
              .groups = "drop") %>%
    filter(n_cities >= config$min_cities_for_comparison) %>%
    mutate(climate = label)
}

# ============================================================================
# 1. TREE COOLING BY CLIMATE
# ============================================================================
cat("[1/3] Tree cooling by climate...\n")

tree_by_climate <- map_dfr(climates, function(cl) {
  d <- df %>% filter(climate == cl)
  if (nrow(d) < 1000) return(NULL)
  cs <- compute_city_class_stats(d, cl)

  # Matched pairs: base classes (no T) vs T-added counterparts
  pairs <- cs %>%
    filter(!str_detect(sturla_class, "T")) %>%
    mutate(with_T = paste0("T", sturla_class)) %>%
    inner_join(cs %>% select(sturla_class, mean_LST_T = mean_LST_city),
               by = c("with_T" = "sturla_class")) %>%
    mutate(tree_effect = mean_LST_city - mean_LST_T)

  if (nrow(pairs) == 0) return(NULL)

  tibble(
    climate = cl,
    n_pairs = nrow(pairs),
    mean_cooling_C = mean(pairs$tree_effect, na.rm = TRUE),
    median_cooling_C = median(pairs$tree_effect, na.rm = TRUE),
    sd_cooling_C = sd(pairs$tree_effect, na.rm = TRUE),
    min_cooling_C = min(pairs$tree_effect, na.rm = TRUE),
    max_cooling_C = max(pairs$tree_effect, na.rm = TRUE),
    pct_pairs_practically_significant = 100 * mean(pairs$tree_effect >= 1)
  )
}) %>%
  mutate(across(where(is.numeric), ~round(.x, 2)))

print(tree_by_climate)
write_csv(tree_by_climate,
          file.path(config$output_folder, "new_analytics",
                    "Table_Tree_Cooling_by_Climate.csv"))

# ============================================================================
# 2. TREE COOLING BY CLIMATE x SURFACE CONTEXT
# ============================================================================
cat("\n[2/3] Tree cooling by climate x surface context...\n")

tree_by_climate_surface <- map_dfr(climates, function(cl) {
  d <- df %>% filter(climate == cl)
  if (nrow(d) < 1000) return(NULL)
  cs <- compute_city_class_stats(d, cl)

  pairs <- cs %>%
    filter(!str_detect(sturla_class, "T")) %>%
    mutate(with_T = paste0("T", sturla_class)) %>%
    inner_join(cs %>% select(sturla_class, mean_LST_T = mean_LST_city),
               by = c("with_T" = "sturla_class")) %>%
    mutate(tree_effect = mean_LST_city - mean_LST_T,
           has_bare = str_detect(sturla_class, "B"),
           has_water = str_detect(sturla_class, "W"))

  contexts <- list(
    "All matched"       = pairs,
    "With bare"         = pairs %>% filter(has_bare),
    "Without bare"      = pairs %>% filter(!has_bare),
    "With water"        = pairs %>% filter(has_water),
    "Without water"     = pairs %>% filter(!has_water)
  )

  map_dfr(names(contexts), function(ctx) {
    p <- contexts[[ctx]]
    if (nrow(p) == 0) return(NULL)
    tibble(climate = cl, context = ctx, n_pairs = nrow(p),
           mean_cooling_C = mean(p$tree_effect, na.rm = TRUE),
           sd_cooling_C  = sd(p$tree_effect, na.rm = TRUE))
  })
}) %>%
  mutate(across(where(is.numeric), ~round(.x, 2)))

print(tree_by_climate_surface, n = 30)
write_csv(tree_by_climate_surface,
          file.path(config$output_folder, "new_analytics",
                    "Table_Tree_Cooling_by_Climate_Surface.csv"))

# ============================================================================
# 3. BUILDING HEIGHT EFFECTS BY CLIMATE
# ============================================================================
cat("\n[3/3] Building height effects by climate...\n")

bh_by_climate <- map_dfr(climates, function(cl) {
  d <- df %>% filter(climate == cl)
  if (nrow(d) < 1000) return(NULL)
  cs <- compute_city_class_stats(d, cl)

  # H-only vs L-only (cross-sectional comparison)
  h_only <- cs %>% filter(str_detect(sturla_class, "H") &
                          !str_detect(sturla_class, "L") &
                          !str_detect(sturla_class, "M"))
  l_only <- cs %>% filter(str_detect(sturla_class, "L") &
                          !str_detect(sturla_class, "M") &
                          !str_detect(sturla_class, "H"))

  h_vs_l <- if (nrow(h_only) > 0 && nrow(l_only) > 0) {
    mean(h_only$mean_LST_city) - mean(l_only$mean_LST_city)
  } else NA_real_

  # L -> LH matched pairs
  h_pairs <- cs %>%
    filter(str_detect(sturla_class, "L") &
           !str_detect(sturla_class, "H") &
           !str_detect(sturla_class, "M")) %>%
    mutate(with_H = str_replace(sturla_class, "L", "LH")) %>%
    inner_join(cs %>% select(sturla_class, mean_LST_H = mean_LST_city),
               by = c("with_H" = "sturla_class")) %>%
    mutate(h_effect = mean_LST_H - mean_LST_city)

  # L -> LM matched pairs
  m_pairs <- cs %>%
    filter(str_detect(sturla_class, "L") &
           !str_detect(sturla_class, "M") &
           !str_detect(sturla_class, "H")) %>%
    mutate(with_M = str_replace(sturla_class, "L", "LM")) %>%
    inner_join(cs %>% select(sturla_class, mean_LST_M = mean_LST_city),
               by = c("with_M" = "sturla_class")) %>%
    mutate(m_effect = mean_LST_M - mean_LST_city)

  tibble(
    climate = cl,
    n_H_only_classes = nrow(h_only),
    n_L_only_classes = nrow(l_only),
    H_vs_L_overall_C = h_vs_l,
    n_LH_pairs = nrow(h_pairs),
    LH_effect_C = if (nrow(h_pairs) > 0) mean(h_pairs$h_effect, na.rm = TRUE) else NA_real_,
    n_LM_pairs = nrow(m_pairs),
    LM_effect_C = if (nrow(m_pairs) > 0) mean(m_pairs$m_effect, na.rm = TRUE) else NA_real_
  )
}) %>%
  mutate(across(where(is.numeric), ~round(.x, 2)))

print(bh_by_climate)
write_csv(bh_by_climate,
          file.path(config$output_folder, "new_analytics",
                    "Table_Building_Height_by_Climate.csv"))

# ============================================================================
# 4. SUMMARY: HEADLINE COMPARISON ACROSS CLIMATES
# ============================================================================
cat("\nClimate-sensitivity summary...\n")

climate_summary <- tree_by_climate %>%
  select(climate, tree_pairs = n_pairs,
         tree_cooling_mean = mean_cooling_C,
         tree_cooling_pct_practically_sig = pct_pairs_practically_significant) %>%
  left_join(
    bh_by_climate %>% select(climate, H_vs_L_overall_C,
                             LH_effect_C, LM_effect_C),
    by = "climate"
  )

print(climate_summary)
write_csv(climate_summary,
          file.path(config$output_folder, "new_analytics",
                    "Table_Climate_Sensitivity_Summary.csv"))

cat("\nFinished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 70), "\n", sep = "")
