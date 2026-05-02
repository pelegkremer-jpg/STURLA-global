#' ============================================================================
#' STURLA - SENSITIVITY ANALYSIS
#' ============================================================================
#'
#' Loads the GEE-exported sensitivity CSV (5 cities/region across 9 regions x
#' 5 resolutions x 5 thresholds = 1,125 city-parameter combinations) and
#' computes resolution and threshold sensitivity.
#'
#' Outputs:
#'   supplementary/Table_Resolution_Sensitivity.csv
#'   supplementary/Table_Threshold_Sensitivity.csv
#'   supplementary/Table_TreeCooling_by_Threshold.csv
#'   extended/ExtFig_Resolution_Sensitivity.png
#'   extended/ExtFig_Threshold_Sensitivity.png
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vroom)
  library(patchwork)
})

config <- list(
  data_folder   = here::here("data"),
  output_folder = here::here("output"),
  fig_dpi = 300
)

theme_pub <- function() {
  theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = "gray70"),
          axis.ticks = element_line(color = "gray70"),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11))
}

cat("\n", strrep("=", 70), "\n", sep = "")
cat("SENSITIVITY ANALYSIS\n")
cat(strrep("=", 70), "\n\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

sens_file <- file.path(config$data_folder, "STURLA_Sensitivity_n5perRegion.csv")

if (!file.exists(sens_file)) {
  stop("Sensitivity file not found at: ", sens_file)
}

cat("Loading sensitivity file...\n")
t0 <- Sys.time()
sens <- vroom(sens_file, delim = ",", show_col_types = FALSE,
              progress = FALSE, altrep = FALSE)
sens <- sens %>% mutate(across(where(is.character), ~ sub("^﻿", "", .x)))
cat(sprintf("  %s rows loaded in %.1fs\n",
            format(nrow(sens), big.mark = ","),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat("  Resolutions:", paste(sort(unique(sens$resolution_m)), collapse = ", "), "m\n")
cat("  Thresholds: ", paste(sort(unique(sens$threshold)), collapse = ", "), "\n\n")

# Compute sturla_class from sturla_code (vectorized)
code_to_class_vec <- function(code) {
  components <- c("T", "G", "B", "W", "P", "L", "M", "H")
  bits <- c(1, 2, 4, 8, 16, 32, 64, 128)
  out <- character(length(code))
  for (i in seq_along(bits)) {
    has_bit <- bitwAnd(as.integer(code), bits[i]) > 0
    out[has_bit] <- paste0(out[has_bit], components[i])
  }
  out[out == ""] <- "Empty"
  out
}

sens <- sens %>%
  mutate(sturla_class = code_to_class_vec(sturla_code),
         city_id = paste(city_name, country, sep = "_")) %>%
  filter(sturla_class != "Empty",
         !is.na(LST), LST > 0, LST < 70)

cat("After cleaning:", format(nrow(sens), big.mark = ","), "valid rows\n\n")

# ============================================================================
# 1. THRESHOLD SENSITIVITY (at 500m resolution)
# ============================================================================
cat("[1/2] Threshold sensitivity at 500m...\n")

sens_500 <- sens %>% filter(resolution_m == 500)

threshold_summary <- sens_500 %>%
  group_by(threshold) %>%
  summarize(
    n_classes = n_distinct(sturla_class),
    n_cells = n(),
    n_cities = n_distinct(city_id),
    mean_LST = mean(LST),
    sd_LST = sd(LST),
    .groups = "drop"
  ) %>% arrange(threshold)

# Tree cooling at each threshold (city-level matched pairs)
tree_cooling_by_threshold <- map_dfr(sort(unique(sens_500$threshold)), function(thr) {
  d <- sens_500 %>% filter(threshold == thr)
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

  tibble(threshold = thr, n_pairs = nrow(pairs),
         tree_cooling = if (nrow(pairs) > 0) mean(pairs$tree_effect) else NA_real_)
})

threshold_summary <- threshold_summary %>%
  left_join(tree_cooling_by_threshold, by = "threshold") %>%
  mutate(across(where(is.numeric), ~round(.x, 3)))

print(threshold_summary)
write_csv(threshold_summary,
          file.path(config$output_folder, "supplementary",
                    "Table_Threshold_Sensitivity.csv"))
write_csv(tree_cooling_by_threshold,
          file.path(config$output_folder, "supplementary",
                    "Table_TreeCooling_by_Threshold.csv"))

# ============================================================================
# 2. RESOLUTION SENSITIVITY (at 5% threshold)
# ============================================================================
cat("\n[2/2] Resolution sensitivity at 5% threshold...\n")

sens_5pct <- sens %>% filter(threshold == 0.05)

resolution_summary <- sens_5pct %>%
  group_by(resolution_m) %>%
  summarize(
    n_classes = n_distinct(sturla_class),
    n_cells = n(),
    n_cities = n_distinct(city_id),
    mean_LST = mean(LST),
    sd_LST = sd(LST),
    .groups = "drop"
  ) %>% arrange(resolution_m)

tree_cooling_by_resolution <- map_dfr(sort(unique(sens_5pct$resolution_m)), function(res) {
  d <- sens_5pct %>% filter(resolution_m == res)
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

  tibble(resolution_m = res, n_pairs = nrow(pairs),
         tree_cooling = if (nrow(pairs) > 0) mean(pairs$tree_effect) else NA_real_)
})

resolution_summary <- resolution_summary %>%
  left_join(tree_cooling_by_resolution, by = "resolution_m") %>%
  mutate(across(where(is.numeric), ~round(.x, 3)))

print(resolution_summary)
write_csv(resolution_summary,
          file.path(config$output_folder, "supplementary",
                    "Table_Resolution_Sensitivity.csv"))

# ============================================================================
# FIGURES
# ============================================================================
cat("\nGenerating sensitivity figures...\n")

main_tree_cooling <- 3.02   # reference value for the main matched-pair tree-cooling estimate (set from 02_main_analysis.R output)

f_thr_a <- ggplot(threshold_summary, aes(x = threshold * 100, y = n_classes)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 5, color = "red", linetype = "dashed") +
  annotate("text", x = 5, y = max(threshold_summary$n_classes) * 0.95,
           label = "Main analysis", color = "red", hjust = -0.1) +
  labs(x = "Presence threshold (%)", y = "Number of classes",
       title = "Class count vs threshold") +
  theme_pub()

f_thr_b <- ggplot(threshold_summary %>% filter(!is.na(tree_cooling)),
                  aes(x = threshold * 100, y = tree_cooling)) +
  geom_line(color = "#228B22", linewidth = 1) +
  geom_point(size = 3, color = "#228B22") +
  geom_hline(yintercept = main_tree_cooling, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 5, color = "red", linetype = "dashed") +
  annotate("text", x = 15, y = main_tree_cooling + 0.3,
           label = sprintf("Main analysis: %.1f C", main_tree_cooling),
           color = "red") +
  labs(x = "Presence threshold (%)", y = "Tree cooling (C)",
       title = "Tree cooling vs threshold") +
  theme_pub()

f_thr <- f_thr_a / f_thr_b +
  plot_annotation(tag_levels = 'a',
                  title = "Sensitivity to component-presence threshold")
ggsave(file.path(config$output_folder, "extended",
                 "ExtFig_Threshold_Sensitivity.png"),
       f_thr, width = 8, height = 8, dpi = config$fig_dpi)

f_res_a <- ggplot(resolution_summary, aes(x = resolution_m, y = n_classes)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 500, color = "red", linetype = "dashed") +
  scale_x_log10() +
  labs(x = "Grid resolution (m, log)", y = "Number of classes",
       title = "Class count vs resolution") +
  theme_pub()

f_res_b <- ggplot(resolution_summary %>% filter(!is.na(tree_cooling)),
                  aes(x = resolution_m, y = tree_cooling)) +
  geom_line(color = "#228B22", linewidth = 1) +
  geom_point(size = 3, color = "#228B22") +
  geom_hline(yintercept = main_tree_cooling, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 500, color = "red", linetype = "dashed") +
  scale_x_log10() +
  labs(x = "Grid resolution (m, log)", y = "Tree cooling (C)",
       title = "Tree cooling vs resolution") +
  theme_pub()

f_res <- f_res_a / f_res_b +
  plot_annotation(tag_levels = 'a',
                  title = "Sensitivity to grid resolution")
ggsave(file.path(config$output_folder, "extended",
                 "ExtFig_Resolution_Sensitivity.png"),
       f_res, width = 8, height = 8, dpi = config$fig_dpi)

cat("\nFinished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 70), "\n", sep = "")
