#' ============================================================================
#' STURLA - MAIN ANALYSIS (class statistics, ANOVA/Tukey, cross-city consistency, component effects)
#' ============================================================================
#'
#' Reads df_clean.rds (produced by 01_load_clean.R) and runs:
#'   - Global class statistics (Tables 0, 1, 2)
#'   - Cross-city Spearman consistency (Table 3)
#'   - Climate/region cross-tabs (Tables 4, 5)
#'   - City-level diversity (Shannon, Simpson, evenness)
#'   - Component effects: tree, water-aridity, building heights
#'   - regional stratification of cross-city consistency
#'   - climate x region cross-tabulation
#'   - aridity-index merge
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})

config <- list(
  output_folder = "output",
  v12_supp      = here::here("data"),
  presence_threshold = 0.05,
  min_cells_per_class      = 100,
  min_cells_per_city_class = 30,
  min_cities_for_comparison = 5,
  min_classes_for_cor      = 10
)

cat("\n", strrep("=", 70), "\n", sep = "")
cat("MAIN ANALYSIS\n")
cat(strrep("=", 70), "\n\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

df <- readRDS(file.path(config$output_folder, "df_clean.rds"))
cat("Loaded df_clean.rds:", format(nrow(df), big.mark = ","), "rows\n\n")

n_cells     <- nrow(df)
n_cities    <- n_distinct(df$city_id)
n_countries <- n_distinct(df$country)
n_regions   <- n_distinct(df$region)

# ============================================================================
# 1. GLOBAL CLASS STATISTICS
# ============================================================================
cat("[1/8] Global class statistics...\n")
global_class_dist <- df %>%
  count(sturla_class) %>%
  arrange(desc(n)) %>%
  mutate(
    pct = 100 * n / sum(n),
    cumulative_pct = cumsum(pct),
    rank = row_number()
  )
n_classes_total <- nrow(global_class_dist)
n_classes_90 <- sum(global_class_dist$cumulative_pct <= 90) + 1

cat("  Total classes:   ", n_classes_total, "\n")
cat("  Classes for 90%: ", n_classes_90, "\n")
cat("  Top 5 classes:\n")
print(global_class_dist %>% slice_head(n = 5) %>% select(sturla_class, n, pct))

write_csv(global_class_dist,
          file.path(config$output_folder, "supplementary", "TableS1_AllClasses.csv"))

# ============================================================================
# 2. TABLE 0 - OVERALL SUMMARY
# ============================================================================
cat("\n[2/8] Table 0 - overall summary...\n")
table0_overall <- tibble(
  Metric = c("Total urban cells", "Total cities", "Total countries", "Total regions",
             "Unique STURLA classes", "Classes for 90% coverage", "Mean LST (C)",
             "SD LST (C)", "Min LST (C)", "Max LST (C)",
             "Presence threshold", "Resolution (m)"),
  Value = c(format(n_cells, big.mark = ","), n_cities, n_countries, n_regions,
            n_classes_total, n_classes_90,
            round(mean(df$LST), 2), round(sd(df$LST), 2),
            round(min(df$LST), 1), round(max(df$LST), 1),
            "5%", "500")
)
write_csv(table0_overall, file.path(config$output_folder, "main", "Table0_Overall_Summary.csv"))

table0_region <- df %>%
  group_by(region) %>%
  summarize(n_cities = n_distinct(city_id), n_cells = n(),
            mean_LST = round(mean(LST), 2), sd_LST = round(sd(LST), 2),
            n_classes = n_distinct(sturla_class), .groups = "drop") %>%
  arrange(desc(n_cities))
write_csv(table0_region, file.path(config$output_folder, "main", "Table0_Summary_by_Region.csv"))

# ============================================================================
# 3. TABLES 1 & 2 - CLASS TEMPERATURE STATISTICS + ANOVA/TUKEY
# ============================================================================
cat("\n[3/8] Class temperature stats and ANOVA...\n")
class_temp_stats <- df %>%
  group_by(sturla_class) %>%
  summarize(n = n(), pct_area = 100 * n() / n_cells, n_cities = n_distinct(city_id),
            mean_LST = mean(LST), sd_LST = sd(LST), median_LST = median(LST),
            min_LST = min(LST), max_LST = max(LST),
            mean_T = mean(T) * 100, mean_G = mean(G) * 100, mean_B = mean(B) * 100,
            mean_W = mean(W) * 100, mean_P = mean(P) * 100, mean_L = mean(L) * 100,
            mean_M = mean(M) * 100, mean_H = mean(H) * 100, .groups = "drop") %>%
  filter(n >= config$min_cells_per_class, n_cities >= 50) %>%
  arrange(mean_LST)
write_csv(class_temp_stats, file.path(config$output_folder, "main", "Table1_Class_Temperature_Stats.csv"))
cat("  Major classes (n>=", config$min_cells_per_class, ", cities>=50):", nrow(class_temp_stats), "\n")

class_temp_stats_all <- df %>%
  group_by(sturla_class) %>%
  summarize(n = n(), pct_area = 100 * n() / n_cells, n_cities = n_distinct(city_id),
            mean_LST = mean(LST), sd_LST = sd(LST),
            mean_T = mean(T)*100, mean_G = mean(G)*100, mean_B = mean(B)*100,
            mean_W = mean(W)*100, mean_P = mean(P)*100, mean_L = mean(L)*100,
            mean_M = mean(M)*100, mean_H = mean(H)*100, .groups = "drop") %>%
  arrange(mean_LST)
write_csv(class_temp_stats_all,
          file.path(config$output_folder, "supplementary", "Table_AllClasses_TempStats.csv"))

# ANOVA on cell-level data (major classes)
major_classes <- class_temp_stats$sturla_class
df_major <- df %>% filter(sturla_class %in% major_classes)
aov_cell <- aov(LST ~ sturla_class, data = df_major)
ss <- summary(aov_cell)[[1]][, "Sum Sq"]
eta_sq <- ss[1] / sum(ss)
cat("  Cell-level eta-squared:", round(eta_sq, 3), "\n")

tukey_cell <- TukeyHSD(aov_cell)
tukey_df <- as.data.frame(tukey_cell$sturla_class) %>%
  rownames_to_column("comparison") %>% as_tibble() %>%
  mutate(practically_significant = abs(diff) >= 1)
write_csv(tukey_df, file.path(config$output_folder, "main", "Table2_Tukey_Pairwise.csv"))

# City-level ANOVA (proper unit of replication)
city_class_means <- df %>%
  group_by(city_id, sturla_class) %>%
  summarize(mean_LST = mean(LST), n_cells = n(), .groups = "drop") %>%
  filter(n_cells >= config$min_cells_per_city_class)

class_stats_city_level <- city_class_means %>%
  group_by(sturla_class) %>%
  summarize(n_cities = n(), mean_LST_city = mean(mean_LST),
            sd_LST_city = sd(mean_LST), .groups = "drop") %>%
  filter(n_cities >= config$min_cities_for_comparison)
write_csv(class_stats_city_level,
          file.path(config$output_folder, "main", "Table1c_Class_Stats_CityLevel.csv"))

# Filter city-class means to classes with sufficient cities
city_class_means_filt <- city_class_means %>%
  filter(sturla_class %in% class_stats_city_level$sturla_class)

aov_city <- aov(mean_LST ~ sturla_class, data = city_class_means_filt)
tukey_city <- TukeyHSD(aov_city)
tukey_city_df <- as.data.frame(tukey_city$sturla_class) %>%
  rownames_to_column("comparison") %>% as_tibble() %>%
  mutate(practically_significant = abs(diff) >= 1,
         direction = case_when(diff > 1 ~ "warmer", diff < -1 ~ "cooler", TRUE ~ "similar"))
write_csv(tukey_city_df, file.path(config$output_folder, "main", "Table2b_Tukey_CityLevel.csv"))

n_pairs <- nrow(tukey_city_df)
n_practically_sig <- sum(tukey_city_df$practically_significant)
pct_practically_sig <- 100 * n_practically_sig / n_pairs
cat("  City-level Tukey pairs:", n_pairs, "\n")
cat("  Practically significant (>=1C):", n_practically_sig,
    sprintf("(%.1f%%)\n", pct_practically_sig))

# ============================================================================
# 4. TABLE 3 - CROSS-CITY SPEARMAN CONSISTENCY
# ============================================================================
cat("\n[4/8] Cross-city Spearman consistency...\n")
city_class_matrix <- city_class_means_filt %>%
  select(city_id, sturla_class, mean_LST) %>%
  pivot_wider(names_from = sturla_class, values_from = mean_LST)

city_class_counts <- rowSums(!is.na(city_class_matrix[, -1]))
cities_for_cor <- city_class_matrix$city_id[city_class_counts >= config$min_classes_for_cor]
city_mat_filt <- city_class_matrix %>% filter(city_id %in% cities_for_cor)
n_cities_cor <- nrow(city_mat_filt)
cat("  Cities meeting >=", config$min_classes_for_cor, "classes:", n_cities_cor, "\n")

if (n_cities_cor >= 50) {
  cor_mat <- cor(t(city_mat_filt[, -1]), use = "pairwise.complete.obs", method = "spearman")
  rownames(cor_mat) <- city_mat_filt$city_id
  colnames(cor_mat) <- city_mat_filt$city_id

  pairs_lower <- cor_mat[lower.tri(cor_mat)]
  pairs_lower <- pairs_lower[!is.na(pairs_lower)]

  mean_cor <- mean(pairs_lower)
  median_cor <- median(pairs_lower)
  n_pairs_total <- length(pairs_lower)
  pct_above_05 <- 100 * mean(pairs_lower > 0.5)
  pct_above_08 <- 100 * mean(pairs_lower > 0.8)
  pct_below_03 <- 100 * mean(pairs_lower < 0.3)

  cat(sprintf("  Mean Spearman:   %.3f\n", mean_cor))
  cat(sprintf("  Median Spearman: %.3f\n", median_cor))
  cat(sprintf("  N pairs:         %s\n", format(n_pairs_total, big.mark = ",")))
  cat(sprintf("  pct r>0.5:       %.1f%%\n", pct_above_05))
  cat(sprintf("  pct r>0.8:       %.1f%%\n", pct_above_08))
  cat(sprintf("  pct r<0.3:       %.1f%%\n", pct_below_03))

  consistency_summary <- tibble(
    Metric = c("Cities with >=10 classes", "Total city pairs",
               "Mean Spearman correlation", "Median Spearman correlation",
               "% pairs r > 0.5", "% pairs r > 0.8", "% pairs r < 0.3"),
    Value = c(n_cities_cor, format(n_pairs_total, big.mark = ","),
              round(mean_cor, 3), round(median_cor, 3),
              sprintf("%.1f%%", pct_above_05),
              sprintf("%.1f%%", pct_above_08),
              sprintf("%.1f%%", pct_below_03))
  )
  write_csv(consistency_summary,
            file.path(config$output_folder, "main", "Table3_Consistency_Summary.csv"))

  # === regional stratification of cross-city Spearman ===
  cat("\n  Regional stratification of cross-city consistency...\n")
  city_region <- df %>% distinct(city_id, region)
  city_region_lookup <- setNames(city_region$region, city_region$city_id)

  # Within-region and between-region pair correlations
  city_ids_in_mat <- rownames(cor_mat)
  city_regions_in_mat <- city_region_lookup[city_ids_in_mat]
  unique_regions <- sort(unique(city_regions_in_mat))

  region_consistency <- map_dfr(unique_regions, function(r) {
    idx <- which(city_regions_in_mat == r)
    if (length(idx) < 2) return(NULL)
    sub_mat <- cor_mat[idx, idx]
    pairs <- sub_mat[lower.tri(sub_mat)]
    pairs <- pairs[!is.na(pairs)]
    tibble(region = r, n_cities = length(idx),
           n_pairs = length(pairs),
           mean_r = mean(pairs), median_r = median(pairs))
  })
  write_csv(region_consistency,
            file.path(config$output_folder, "new_analytics",
                      "Table_Regional_Spearman_Consistency.csv"))
  cat("  Within-region mean Spearman by region:\n")
  print(region_consistency %>% mutate(across(c(mean_r, median_r), ~round(.x, 3))))
} else {
  mean_cor <- NA
  consistency_summary <- NULL
}

# ============================================================================
# 5. TABLES 4 & 5 - CLIMATE / REGION CROSS-TABS
# ============================================================================
cat("\n[5/8] Climate and region cross-tabs...\n")
table4_climate <- df %>%
  group_by(climate, sturla_class) %>%
  summarize(n = n(), n_cities = n_distinct(city_id), mean_LST = mean(LST),
            .groups = "drop") %>%
  filter(n >= config$min_cells_per_class)
write_csv(table4_climate, file.path(config$output_folder, "main", "Table4_Climate_Class_Stats.csv"))

table5_region <- df %>%
  group_by(region, sturla_class) %>%
  summarize(n = n(), n_cities = n_distinct(city_id), mean_LST = mean(LST),
            sd_LST = sd(LST), .groups = "drop") %>%
  filter(n >= config$min_cells_per_class)
write_csv(table5_region, file.path(config$output_folder, "main", "Table5_Region_Class_Stats.csv"))

# === climate x region cross-tab ===
table_climate_region <- df %>%
  group_by(climate, region) %>%
  summarize(n_cities = n_distinct(city_id), n_cells = n(),
            mean_LST = round(mean(LST), 2), sd_LST = round(sd(LST), 2),
            n_classes = n_distinct(sturla_class), .groups = "drop")
write_csv(table_climate_region,
          file.path(config$output_folder, "new_analytics",
                    "Table_Climate_x_Region_Summary.csv"))
cat("  Climate x Region summary saved (",
    nrow(table_climate_region), "non-empty cells)\n")

# ============================================================================
# 6. CITY-LEVEL DIVERSITY
# ============================================================================
cat("\n[6/8] City diversity (Shannon, Simpson, evenness)...\n")
city_diversity <- df %>%
  group_by(city_id, city_name, country, region, climate, population) %>%
  summarize(
    n_classes = n_distinct(sturla_class),
    shannon = diversity(table(sturla_class), index = "shannon"),
    simpson = diversity(table(sturla_class), index = "simpson"),
    n_cells = n(),
    mean_LST = mean(LST),
    .groups = "drop"
  ) %>%
  mutate(
    log_pop = log10(population + 1),
    evenness = shannon / log(pmax(n_classes, 2))
  )
write_csv(city_diversity,
          file.path(config$output_folder, "supplementary", "Table_City_Diversity.csv"))

div_by_climate <- city_diversity %>%
  group_by(climate) %>%
  summarize(n_cities = n(), mean_shannon = round(mean(shannon, na.rm = TRUE), 3),
            sd_shannon = round(sd(shannon, na.rm = TRUE), 3),
            mean_simpson = round(mean(simpson, na.rm = TRUE), 3),
            mean_evenness = round(mean(evenness, na.rm = TRUE), 3),
            mean_richness = round(mean(n_classes, na.rm = TRUE), 1),
            .groups = "drop")
write_csv(div_by_climate,
          file.path(config$output_folder, "extended",
                    "ExtendedData_Table1_Diversity_Metrics.csv"))
cat("  Shannon diversity by climate zone:\n")
print(div_by_climate)

cor_pop <- cor.test(city_diversity$log_pop, city_diversity$shannon,
                    use = "complete.obs", method = "pearson")
cat(sprintf("  Pearson(log_pop, Shannon): r = %.3f (p = %.3g)\n",
            cor_pop$estimate, cor_pop$p.value))

# ============================================================================
# 7. COMPONENT EFFECTS (TREE, BUILDING HEIGHTS)
# ============================================================================
cat("\n[7/8] Component effects: tree cooling and building heights...\n")

# Tree cooling - matched pairs
tree_pairs <- class_stats_city_level %>%
  filter(!str_detect(sturla_class, "T")) %>%
  mutate(with_T = paste0("T", sturla_class)) %>%
  inner_join(class_stats_city_level %>% select(sturla_class, mean_LST_T = mean_LST_city),
             by = c("with_T" = "sturla_class")) %>%
  mutate(tree_effect = mean_LST_city - mean_LST_T,
         base_class = sturla_class) %>%
  select(base_class, with_T, mean_LST_base = mean_LST_city, mean_LST_T,
         tree_effect, n_cities)
write_csv(tree_pairs,
          file.path(config$output_folder, "building_heights", "Table_Tree_Pairs.csv"))

mean_tree_cooling <- mean(tree_pairs$tree_effect, na.rm = TRUE)
cat(sprintf("  Tree cooling (matched pairs, n=%d): %.2f C\n",
            nrow(tree_pairs), mean_tree_cooling))

# Surface-context tree cooling
tree_pairs_with_bare <- tree_pairs %>% filter(str_detect(base_class, "B"))
tree_pairs_no_bare   <- tree_pairs %>% filter(!str_detect(base_class, "B"))
tree_pairs_water     <- tree_pairs %>% filter(str_detect(base_class, "W"))
tree_pairs_no_water  <- tree_pairs %>% filter(!str_detect(base_class, "W"))

tree_context_summary <- tibble(
  Context = c("All matched pairs", "With bare", "Without bare",
              "With water", "Without water"),
  N_pairs = c(nrow(tree_pairs), nrow(tree_pairs_with_bare),
              nrow(tree_pairs_no_bare),
              nrow(tree_pairs_water), nrow(tree_pairs_no_water)),
  Mean_cooling_C = c(round(mean(tree_pairs$tree_effect, na.rm = TRUE), 2),
                     round(mean(tree_pairs_with_bare$tree_effect, na.rm = TRUE), 2),
                     round(mean(tree_pairs_no_bare$tree_effect, na.rm = TRUE), 2),
                     round(mean(tree_pairs_water$tree_effect, na.rm = TRUE), 2),
                     round(mean(tree_pairs_no_water$tree_effect, na.rm = TRUE), 2))
)
write_csv(tree_context_summary,
          file.path(config$output_folder, "main", "Table_Tree_Cooling_by_Context.csv"))
cat("  Tree cooling by context:\n")
print(tree_context_summary)

# Building height - matched pairs
h_pairs <- class_stats_city_level %>%
  filter(str_detect(sturla_class, "L") &
         !str_detect(sturla_class, "H") &
         !str_detect(sturla_class, "M")) %>%
  mutate(with_H = str_replace(sturla_class, "L", "LH")) %>%
  inner_join(class_stats_city_level %>% select(sturla_class, mean_LST_H = mean_LST_city),
             by = c("with_H" = "sturla_class")) %>%
  mutate(h_effect = mean_LST_H - mean_LST_city, base_class = sturla_class)
write_csv(h_pairs,
          file.path(config$output_folder, "building_heights", "Table_Highrise_Pairs.csv"))

m_pairs <- class_stats_city_level %>%
  filter(str_detect(sturla_class, "L") &
         !str_detect(sturla_class, "M") &
         !str_detect(sturla_class, "H")) %>%
  mutate(with_M = str_replace(sturla_class, "L", "LM")) %>%
  inner_join(class_stats_city_level %>% select(sturla_class, mean_LST_M = mean_LST_city),
             by = c("with_M" = "sturla_class")) %>%
  mutate(m_effect = mean_LST_M - mean_LST_city, base_class = sturla_class)
write_csv(m_pairs,
          file.path(config$output_folder, "building_heights", "Table_Midrise_Pairs.csv"))

mean_h_effect <- if (nrow(h_pairs) > 0) mean(h_pairs$h_effect, na.rm = TRUE) else NA
mean_m_effect <- if (nrow(m_pairs) > 0) mean(m_pairs$m_effect, na.rm = TRUE) else NA
cat(sprintf("  Highrise effect (L->LH, n=%d): %.2f C\n", nrow(h_pairs), mean_h_effect))
cat(sprintf("  Midrise effect  (L->LM, n=%d): %.2f C\n", nrow(m_pairs), mean_m_effect))

# Highrise vs Lowrise overall
h_only <- class_stats_city_level %>%
  filter(str_detect(sturla_class, "H") &
         !str_detect(sturla_class, "L") &
         !str_detect(sturla_class, "M"))
l_only <- class_stats_city_level %>%
  filter(str_detect(sturla_class, "L") &
         !str_detect(sturla_class, "M") &
         !str_detect(sturla_class, "H"))
h_vs_l <- if (nrow(h_only) > 0 && nrow(l_only) > 0) {
  mean(h_only$mean_LST_city) - mean(l_only$mean_LST_city)
} else NA
cat(sprintf("  Highrise-only vs Lowrise-only: %.2f C\n", h_vs_l))

bh_summary <- tibble(
  comparison = c("H-only vs L-only", "L->LH (matched)", "L->LM (matched)"),
  n_pairs = c(min(nrow(h_only), nrow(l_only)), nrow(h_pairs), nrow(m_pairs)),
  mean_effect_C = round(c(h_vs_l, mean_h_effect, mean_m_effect), 2)
)
write_csv(bh_summary,
          file.path(config$output_folder, "building_heights",
                    "Table_Height_Effects_Summary.csv"))

# ============================================================================
# 8. EFFECTS SUMMARY + ARIDITY-INDEX MERGE
# ============================================================================
cat("\n[8/8] Effects summary + aridity merge...\n")
effects_summary <- tibble(
  effect_type = c("Tree cooling (matched)", "Tree cooling (with bare)",
                  "Tree cooling (with water)",
                  "Highrise vs Lowrise (overall)",
                  "L->LH matched", "L->LM matched",
                  "Cross-city Spearman (mean)",
                  "Cross-city Spearman (median)",
                  "Eta-squared (cell-level)"),
  value = round(c(mean_tree_cooling,
                  mean(tree_pairs_with_bare$tree_effect, na.rm = TRUE),
                  mean(tree_pairs_water$tree_effect, na.rm = TRUE),
                  h_vs_l, mean_h_effect, mean_m_effect,
                  ifelse(exists("mean_cor"), mean_cor, NA),
                  ifelse(exists("median_cor"), median_cor, NA),
                  eta_sq), 3),
  n = c(nrow(tree_pairs), nrow(tree_pairs_with_bare), nrow(tree_pairs_water),
        min(nrow(h_only), nrow(l_only)), nrow(h_pairs), nrow(m_pairs),
        ifelse(exists("n_pairs_total"), n_pairs_total, NA),
        ifelse(exists("n_pairs_total"), n_pairs_total, NA),
        sum(class_temp_stats$n))
)
write_csv(effects_summary,
          file.path(config$output_folder, "main", "Table_Effects_Summary.csv"))
cat("  Effects summary written.\n")

# Aridity-index merge (per-city aridity from CGIAR Global Aridity Index v3)
v12_aridity_path <- file.path(config$v12_supp, "Table_City_Aridity.csv")
if (file.exists(v12_aridity_path)) {
  cat("\n  Merging per-city aridity index from data/city_aridity_index.csv...\n")
  v12_aridity <- read_csv(v12_aridity_path, show_col_types = FALSE) %>%
    select(city_id, aridity_index, aridity_class, is_arid)

  city_summary_with_aridity <- city_diversity %>%
    left_join(v12_aridity, by = "city_id")
  write_csv(city_summary_with_aridity,
            file.path(config$output_folder, "supplementary",
                      "Table_City_Diversity_with_Aridity.csv"))

  matched <- sum(!is.na(city_summary_with_aridity$aridity_index))
  cat(sprintf("    %d / %d cities matched to aridity index\n",
              matched, nrow(city_summary_with_aridity)))

  # Water cooling by aridity (cell-level)
  df_aridity <- df %>%
    left_join(v12_aridity, by = "city_id") %>%
    filter(!is.na(aridity_index))

  if (nrow(df_aridity) > 0) {
    water_aridity <- df_aridity %>%
      mutate(has_water = W >= config$presence_threshold) %>%
      group_by(aridity_class, has_water) %>%
      summarize(n_cells = n(), mean_LST = round(mean(LST), 2), .groups = "drop") %>%
      pivot_wider(names_from = has_water, values_from = c(n_cells, mean_LST),
                  names_prefix = "")

    write_csv(water_aridity,
              file.path(config$output_folder, "supplementary",
                        "Table_Water_by_Aridity.csv"))
    cat("    Water cooling by aridity table saved\n")

    # Linear regression with water x aridity interaction
    df_arid_sample <- df_aridity %>%
      sample_n(size = min(500000, nrow(df_aridity)))   # for speed
    lm_water <- lm(LST ~ W * aridity_index + T + P + L + M + H,
                   data = df_arid_sample)
    lm_summary <- broom::tidy(lm_water) %>%
      mutate(across(where(is.numeric), ~round(.x, 4)))
    write_csv(lm_summary,
              file.path(config$output_folder, "supplementary",
                        "Table_Water_Aridity_Model.csv"))
    cat("    Water x Aridity regression saved (sampled n =",
        nrow(df_arid_sample), ")\n")
  }
} else {
  cat("  city_aridity_index.csv not found - skipping aridity merge (see README to generate)\n")
}

cat("\nFinished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 70), "\n", sep = "")
