#' ============================================================================
#' STURLA - SUPPLEMENTARY FIGURE 5: Water-aridity cooling
#' ============================================================================
#'
#' Generates Supp Fig 5 from cleaned cell-level data joined to per-city
#' aridity index (CGIAR Global Aridity Index v3, Zomer et al. 2022).
#' Produces a two-panel figure matching manuscript references:
#'   (a) Bar chart: water cooling effect (LST without minus with water) by aridity class
#'   (b) Lines: mean LST by water coverage category across aridity index bins
#'
#' Outputs:
#'   - output/extended/SuppFig5_Water_Aridity_Combined.png
#'   - output/new_analytics/Table_Water_Cooling_by_Aridity.csv
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(patchwork)
})

config <- list(
  output_folder = here::here("output"),
  aridity_file  = here::here("data", "city_aridity_index.csv"),
  presence_threshold = 0.05,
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
cat("SUPP FIG 5 - WATER x ARIDITY\n")
cat(strrep("=", 70), "\n\n", sep = "")

df <- readRDS(file.path(config$output_folder, "df_clean.rds"))
cat("Loaded df_clean.rds:", format(nrow(df), big.mark = ","), "rows\n")

city_aridity <- read_csv(config$aridity_file, show_col_types = FALSE) %>%
  select(city_id, aridity_index, aridity_class)

df_arid <- df %>%
  left_join(city_aridity, by = "city_id") %>%
  filter(!is.na(aridity_index))
cat("Joined to aridity:", format(nrow(df_arid), big.mark = ","), "cells\n\n")

# ============================================================================
# PANEL A: water cooling by aridity class
# ============================================================================
cat("Panel A: water cooling effect by aridity class...\n")

aridity_levels <- c("Hyper-arid", "Arid", "Semi-arid", "Sub-humid", "Humid")

panel_a_data <- df_arid %>%
  mutate(has_water = W >= config$presence_threshold,
         aridity_class = factor(aridity_class, levels = aridity_levels)) %>%
  filter(!is.na(aridity_class)) %>%
  group_by(aridity_class, has_water) %>%
  summarize(n = n(), mean_LST = mean(LST), .groups = "drop") %>%
  pivot_wider(names_from = has_water, values_from = c(n, mean_LST)) %>%
  mutate(cooling_C = mean_LST_FALSE - mean_LST_TRUE) %>%
  arrange(aridity_class)

print(panel_a_data %>% select(aridity_class, n_FALSE, n_TRUE, mean_LST_FALSE, mean_LST_TRUE, cooling_C))

write_csv(panel_a_data,
          file.path(config$output_folder, "new_analytics",
                    "Table_Water_Cooling_by_Aridity.csv"))

fig_a <- ggplot(panel_a_data, aes(x = aridity_class, y = cooling_C, fill = aridity_class)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", cooling_C)),
            vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = c("Hyper-arid" = "#8B0000", "Arid" = "#D2691E",
                               "Semi-arid" = "#DAA520", "Sub-humid" = "#9ACD32",
                               "Humid" = "#1E90FF"),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Water cooling effect (°C)",
       title = "(a) Water-related cooling weakens in wetter climates",
       subtitle = "Mean LST in cells without water minus mean LST in cells with water (W ≥ 5%)") +
  theme_pub()

# ============================================================================
# PANEL B: continuous water-coverage x aridity-index lines
# ============================================================================
cat("\nPanel B: continuous water-coverage x aridity-index relationship...\n")

water_bins <- df_arid %>%
  mutate(W_bin = cut(W,
                     breaks = c(-Inf, 0.05, 0.25, 0.50, 1.001),
                     labels = c("<5% (water-absent)", "5-25%", "25-50%", ">50%"),
                     include.lowest = TRUE),
         aridity_bin = cut(aridity_index,
                           breaks = c(-Inf, 0.20, 0.50, 0.65, 1.00, 1.50, Inf),
                           labels = c("<0.20", "0.20-0.50", "0.50-0.65",
                                      "0.65-1.00", "1.00-1.50", ">1.50"),
                           include.lowest = TRUE)) %>%
  filter(!is.na(W_bin), !is.na(aridity_bin)) %>%
  group_by(W_bin, aridity_bin) %>%
  summarize(n = n(), mean_LST = mean(LST), .groups = "drop")

aridity_bin_centers <- c("<0.20" = 0.10, "0.20-0.50" = 0.35, "0.50-0.65" = 0.575,
                         "0.65-1.00" = 0.825, "1.00-1.50" = 1.25, ">1.50" = 1.80)
panel_b_data <- water_bins %>%
  mutate(aridity_x = aridity_bin_centers[as.character(aridity_bin)])

print(panel_b_data %>% arrange(W_bin, aridity_x))

fig_b <- ggplot(panel_b_data, aes(x = aridity_x, y = mean_LST,
                                  color = W_bin, group = W_bin)) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  scale_x_continuous(breaks = unname(aridity_bin_centers),
                     labels = names(aridity_bin_centers),
                     expand = expansion(mult = 0.04)) +
  scale_color_manual(values = c("<5% (water-absent)" = "#8B0000",
                                "5-25%" = "#D2691E",
                                "25-50%" = "#4169E1",
                                ">50%" = "#000080"),
                     name = "Water coverage") +
  labs(x = "Aridity index (lower = drier)",
       y = "Mean LST (°C)",
       title = "(b) Mean LST by water coverage and aridity",
       subtitle = "Lines converge as aridity index increases (wetter climates)") +
  theme_pub() +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 30, hjust = 1))

# ============================================================================
# COMBINE
# ============================================================================
fig <- fig_a / fig_b
out_path <- file.path(config$output_folder, "extended",
                     "SuppFig5_Water_Aridity_Combined.png")
ggsave(out_path, fig, width = 9, height = 9, dpi = config$fig_dpi)
cat("\nFigure saved:", out_path, "\n")

# Echo headline numbers
cat("\nWater cooling effect by aridity class:\n")
panel_a_data %>%
  select(aridity_class, cooling_C) %>%
  mutate(cooling_C = round(cooling_C, 2)) %>%
  print()

cat("\nDone:", format(Sys.time(), "%H:%M:%S"), "\n")
