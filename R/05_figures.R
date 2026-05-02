#' ============================================================================
#' STURLA - FIGURES (Main 1-5 + Extended)
#' ============================================================================
#'
#' Generates publication figures using df_clean.rds and the tables
#' produced by 02_main_analysis.R.
#'
#' Outputs:
#'   main/Fig1_Global_Structure.png
#'   main/Fig2_Diversity.png
#'   main/Fig3_Temperature_Signatures.png
#'   main/Fig4_Cross_City_Consistency.png
#'   main/Fig5_Component_Effects.png
#'   extended/ExtFig1_Regional_RankAbundance.png
#'   extended/ExtFig2_Diversity_Metrics.png
#'   extended/ExtFig3_Top_Countries.png
#'   extended/ExtFig4_Tree_Cooling_by_Climate.png   
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(viridis)
  library(patchwork)
  library(vegan)
})

config <- list(
  output_folder = here::here("output"),
  presence_threshold = 0.05,
  min_cells_per_class      = 100,
  min_cells_per_city_class = 30,
  min_cities_for_comparison = 5,
  min_classes_for_cor      = 10,
  fig_dpi = 300,
  fig_width_full = 180 / 25.4,
  fig_width_half = 88  / 25.4
)

theme_pub <- function() {
  theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = "gray70"),
          axis.ticks = element_line(color = "gray70"),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11),
          strip.text = element_text(face = "bold"))
}

component_colors <- c(
  "T" = "#228B22", "G" = "#90EE90", "B" = "#DEB887", "W" = "#4169E1",
  "P" = "#808080", "L" = "#FFD700", "M" = "#FFA500", "H" = "#FF4500"
)

cat("\n", strrep("=", 70), "\n", sep = "")
cat("FIGURES\n")
cat(strrep("=", 70), "\n\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

df <- readRDS(file.path(config$output_folder, "df_clean.rds"))
cat("Loaded df_clean.rds:", format(nrow(df), big.mark = ","), "rows\n\n")

# Load tables saved by 02_main_analysis.R
class_temp_stats <- read_csv(file.path(config$output_folder, "main",
                                       "Table1_Class_Temperature_Stats.csv"),
                             show_col_types = FALSE)
class_stats_city_level <- read_csv(file.path(config$output_folder, "main",
                                             "Table1c_Class_Stats_CityLevel.csv"),
                                   show_col_types = FALSE)
city_diversity <- read_csv(file.path(config$output_folder, "supplementary",
                                     "Table_City_Diversity.csv"),
                           show_col_types = FALSE)
tree_pairs <- read_csv(file.path(config$output_folder, "building_heights",
                                 "Table_Tree_Pairs.csv"),
                       show_col_types = FALSE)
h_pairs <- read_csv(file.path(config$output_folder, "building_heights",
                              "Table_Highrise_Pairs.csv"),
                    show_col_types = FALSE)
m_pairs <- read_csv(file.path(config$output_folder, "building_heights",
                              "Table_Midrise_Pairs.csv"),
                    show_col_types = FALSE)
tree_climate <- read_csv(file.path(config$output_folder, "new_analytics",
                                   "Table_Tree_Cooling_by_Climate.csv"),
                         show_col_types = FALSE)

# Recompute global class distribution
global_class_dist <- df %>%
  count(sturla_class) %>%
  arrange(desc(n)) %>%
  mutate(pct = 100 * n / sum(n),
         cumulative_pct = cumsum(pct),
         rank = row_number())

n_classes_total <- nrow(global_class_dist)
n_classes_90 <- sum(global_class_dist$cumulative_pct <= 90) + 1

cat("Loaded", nrow(class_temp_stats), "major classes,",
    nrow(class_stats_city_level), "city-level classes\n\n")

# ============================================================================
# FIGURE 1 - Global structure patterns (3 panels: world map + rank + comp)
# ============================================================================
cat("Figure 1: Global structure patterns...\n")
suppressPackageStartupMessages({
  library(sf); library(rnaturalearth); library(ggrepel)
})

# --- PANEL A: World map of dominant STURLA class per city ---
city_summary <- df %>%
  group_by(city_id, city_name, country, region, city_lat, city_lon) %>%
  summarize(
    n_cells = n(),
    dominant_class = names(sort(table(sturla_class), decreasing = TRUE))[1],
    .groups = "drop"
  )

dominant_class_counts <- city_summary %>% count(dominant_class, sort = TRUE)
top_dominant <- dominant_class_counts %>% slice_head(n = 8) %>% pull(dominant_class)

city_summary <- city_summary %>%
  mutate(dominant_display = factor(
    ifelse(dominant_class %in% top_dominant, dominant_class, "Other"),
    levels = c(top_dominant, "Other")
  ))

class_colors_map <- c(
  setNames(
    c("#1E88E5", "#43A047", "#8E24AA", "#FDD835",
      "#00ACC1", "#7CB342", "#26A69A", "#FF8F00")[seq_along(top_dominant)],
    top_dominant
  ),
  "Other" = "#BDBDBD"
)

world <- ne_countries(scale = "medium", returnclass = "sf")

fig1a <- ggplot() +
  geom_sf(data = world, fill = "gray95", color = "gray70", linewidth = 0.1) +
  geom_point(data = city_summary,
             aes(x = city_lon, y = city_lat, color = dominant_display),
             size = 0.5, alpha = 0.8) +
  scale_color_manual(values = class_colors_map, name = "Dominant class", drop = FALSE) +
  coord_sf(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  labs(title = "Geographic distribution of dominant STURLA classes",
       subtitle = paste0(format(n_distinct(city_summary$city_id), big.mark = ","),
                         " urban areas in ",
                         n_distinct(city_summary$country), " countries")) +
  theme_pub() +
  theme(axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        legend.position = "bottom",
        legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 7),
        legend.spacing.x = unit(0.1, "cm"),
        plot.margin = margin(2, 2, 2, 2)) +
  guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1)))

# --- PANEL B: Rank-abundance ---
top5 <- global_class_dist %>% filter(rank <= 5)

fig1b <- ggplot(global_class_dist, aes(x = rank, y = pct)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(data = global_class_dist %>% filter(rank <= 30),
             aes(color = cumulative_pct <= 90), size = 2) +
  geom_text_repel(data = top5, aes(label = sturla_class),
                  size = 3, nudge_x = 0.15, nudge_y = 1,
                  segment.size = 0.3, segment.color = "gray50",
                  min.segment.length = 0, box.padding = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = n_classes_90, linetype = "dotted", color = "red") +
  annotate("text", x = n_classes_90 + 5, y = 15,
           label = paste0(n_classes_90, " classes\n= 90% area"),
           color = "red", hjust = 0, size = 3) +
  scale_color_manual(values = c("TRUE" = "steelblue", "FALSE" = "gray70"), guide = "none") +
  scale_x_log10() +
  labs(x = "Class rank", y = "Percentage of total area (%)",
       title = "Rank-abundance distribution") +
  theme_pub() +
  theme(plot.margin = margin(5, 5, 5, 5))

# --- PANEL C: Composition of top-27 classes (two-tone: defining vs subthreshold) ---
component_colors_gray <- c(
  "T" = "#C8D6C8", "G" = "#D8E8D8", "B" = "#E8DED4", "W" = "#C8D0E8",
  "P" = "#D0D0D0", "L" = "#E8E0C0", "M" = "#E8D8C0", "H" = "#E8D0C8"
)

top27_classes <- global_class_dist %>%
  filter(rank <= n_classes_90) %>% pull(sturla_class)

top27_comp <- df %>%
  filter(sturla_class %in% top27_classes) %>%
  group_by(sturla_class) %>%
  summarize(across(c(T, G, B, W, P, L, M, H), mean), .groups = "drop")

top27_long <- top27_comp %>%
  pivot_longer(cols = c(T, G, B, W, P, L, M, H),
               names_to = "component", values_to = "fraction") %>%
  mutate(
    is_defining = mapply(function(cls, comp) grepl(comp, cls, fixed = TRUE),
                         sturla_class, component),
    fill_category = paste(component, ifelse(is_defining, "defining", "subthreshold"), sep = "_")
  )

class_order <- global_class_dist %>%
  filter(sturla_class %in% top27_classes) %>%
  arrange(rank) %>% pull(sturla_class)

top27_long$sturla_class <- factor(top27_long$sturla_class, levels = class_order)
top27_long$component <- factor(top27_long$component,
                               levels = c("T","G","B","W","P","L","M","H"))

fill_colors <- c()
for (comp in c("T","G","B","W","P","L","M","H")) {
  fill_colors[paste0(comp, "_defining")]     <- component_colors[comp]
  fill_colors[paste0(comp, "_subthreshold")] <- component_colors_gray[comp]
}

fig1c <- ggplot(top27_long, aes(x = sturla_class, y = fraction * 100,
                                fill = fill_category)) +
  geom_col(position = "stack", color = NA) +
  scale_fill_manual(values = fill_colors, guide = "none") +
  labs(x = "STURLA Class", y = "Mean Cover (%)",
       title = paste0("Top ", n_classes_90, " classes (90% of area)"),
       subtitle = "Saturated = defining (>=5%); faded = sub-threshold") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        plot.subtitle = element_text(size = 8, color = "gray40"),
        plot.title = element_text(size = 10),
        panel.grid.major.x = element_blank(),
        plot.margin = margin(5, 5, 5, 5))

fig1 <- fig1a / (fig1b + fig1c) +
  plot_layout(heights = c(0.9, 1)) +
  plot_annotation(tag_levels = 'a')
ggsave(file.path(config$output_folder, "main", "Fig1_Global_Structure.png"),
       fig1, width = config$fig_width_full, height = 9, dpi = config$fig_dpi)

# ============================================================================
# FIGURE 2 - Structural diversity
# ============================================================================
cat("Figure 2: Structural diversity...\n")

fig2a <- ggplot(city_diversity, aes(x = climate, y = shannon, fill = climate)) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_viridis_d(option = "plasma") +
  labs(x = NULL, y = "Shannon diversity",
       title = "Diversity by climate") +
  theme_pub() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1))

cor_test <- cor.test(city_diversity$log_pop, city_diversity$shannon,
                     use = "complete.obs", method = "pearson")
fig2b <- ggplot(city_diversity, aes(x = population/1e6, y = shannon, color = region)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_smooth(aes(group = 1), method = "lm", color = "black", se = TRUE) +
  scale_x_log10(labels = comma) +
  scale_color_brewer(palette = "Set1", name = "Region") +
  labs(x = "Population (millions, log)", y = "Shannon diversity",
       title = "Diversity vs population",
       subtitle = sprintf("r = %.3f, p < 0.001", cor_test$estimate)) +
  theme_pub() +
  guides(color = guide_legend(nrow = 3, override.aes = list(size = 3, alpha = 1)))

fig2c <- ggplot(city_diversity,
                aes(x = reorder(region, shannon, FUN = median), y = shannon, fill = region)) +
  geom_boxplot(outlier.size = 0.4) +
  scale_fill_brewer(palette = "Set1") +
  coord_flip() +
  labs(x = NULL, y = "Shannon diversity", title = "Diversity by region") +
  theme_pub() + theme(legend.position = "none")

# Layout: B big on top (full width), A and C small side-by-side bottom
fig2_design <- "
BBBB
BBBB
BBBB
AACC
AACC
"
fig2 <- fig2a + fig2b + fig2c +
  plot_layout(design = fig2_design) +
  plot_annotation(tag_levels = 'a')
ggsave(file.path(config$output_folder, "main", "Fig2_Diversity.png"),
       fig2, width = config$fig_width_full, height = 9, dpi = config$fig_dpi)

# ============================================================================
# FIGURE 3 - Temperature signatures
# ============================================================================
cat("Figure 3: Temperature signatures...\n")

fig3_data <- class_temp_stats %>%
  slice_head(n = min(27, nrow(class_temp_stats))) %>%
  mutate(sturla_class = fct_reorder(sturla_class, mean_LST))

fig3 <- ggplot(fig3_data, aes(x = sturla_class, y = mean_LST)) +
  geom_col(aes(fill = mean_LST), width = 0.7) +
  geom_errorbar(aes(ymin = mean_LST - sd_LST, ymax = mean_LST + sd_LST),
                width = 0.2, color = "gray30") +
  scale_fill_viridis_c(option = "inferno", name = "LST (C)") +
  coord_flip() +
  labs(x = "", y = "Mean land surface temperature (C)",
       title = "Temperature signatures of major STURLA classes",
       subtitle = sprintf("Range: %.1f to %.1f C across %d major classes",
                          min(fig3_data$mean_LST), max(fig3_data$mean_LST),
                          nrow(fig3_data))) +
  theme_pub()
ggsave(file.path(config$output_folder, "main", "Fig3_Temperature_Signatures.png"),
       fig3, width = config$fig_width_full, height = 7, dpi = config$fig_dpi)

# ============================================================================
# FIGURE 4 - Cross-city consistency
# ============================================================================
cat("Figure 4: Cross-city consistency (recomputing Spearman matrix)...\n")

city_class_means <- df %>%
  group_by(city_id, sturla_class) %>%
  summarize(mean_LST = mean(LST), n_cells = n(), .groups = "drop") %>%
  filter(n_cells >= config$min_cells_per_city_class,
         sturla_class %in% class_stats_city_level$sturla_class)

city_class_matrix <- city_class_means %>%
  select(city_id, sturla_class, mean_LST) %>%
  pivot_wider(names_from = sturla_class, values_from = mean_LST)

cclass_counts <- rowSums(!is.na(city_class_matrix[, -1]))
cities_for_cor <- city_class_matrix$city_id[cclass_counts >= config$min_classes_for_cor]
city_mat_filt <- city_class_matrix %>% filter(city_id %in% cities_for_cor)

cor_mat <- cor(t(city_mat_filt[, -1]),
               use = "pairwise.complete.obs", method = "spearman")
rownames(cor_mat) <- city_mat_filt$city_id
colnames(cor_mat) <- city_mat_filt$city_id

pairs_lower <- cor_mat[lower.tri(cor_mat)]
pairs_lower <- pairs_lower[!is.na(pairs_lower)]
mean_cor <- mean(pairs_lower)

# Save cor matrix lower-tri vector for later reuse
saveRDS(pairs_lower, file.path(config$output_folder, "city_cor_pairs_lower.rds"))
saveRDS(cor_mat, file.path(config$output_folder, "city_cor_matrix.rds"))

fig4a <- ggplot(tibble(correlation = pairs_lower), aes(x = correlation)) +
  geom_histogram(bins = 60, fill = "steelblue", color = "white") +
  geom_vline(xintercept = mean_cor, color = "red",
             linewidth = 1, linetype = "dashed") +
  annotate("text", x = mean_cor + 0.05, y = Inf, vjust = 2,
           label = sprintf("Mean r = %.2f", mean_cor), color = "red") +
  labs(x = "Spearman correlation", y = "Frequency",
       title = "Distribution of pairwise cross-city correlations",
       subtitle = sprintf("n = %s pairs across %d cities",
                          format(length(pairs_lower), big.mark = ","),
                          nrow(cor_mat))) +
  theme_pub()

# Per-region within-region mean correlation
city_region_lookup <- df %>% distinct(city_id, region) %>% deframe()
city_ids_in_mat <- rownames(cor_mat)
city_regions_in_mat <- city_region_lookup[city_ids_in_mat]
unique_regions <- sort(unique(city_regions_in_mat))

region_cors <- map_dfr(unique_regions, function(r) {
  idx <- which(city_regions_in_mat == r)
  if (length(idx) < 2) return(NULL)
  sub_mat <- cor_mat[idx, idx]
  pairs <- sub_mat[lower.tri(sub_mat)]
  pairs <- pairs[!is.na(pairs)]
  tibble(region = r, mean_cor = mean(pairs), n_cities = length(idx))
})

fig4b <- ggplot(region_cors,
                aes(x = reorder(region, mean_cor), y = mean_cor, fill = region)) +
  geom_col() +
  geom_hline(yintercept = mean_cor, color = "red", linetype = "dashed") +
  geom_text(aes(label = sprintf("n=%d", n_cities)), hjust = -0.1, size = 3) +
  scale_fill_brewer(palette = "Set1") +
  coord_flip(clip = "off") +
  ylim(0, max(region_cors$mean_cor) * 1.15) +
  labs(x = NULL, y = "Mean within-region Spearman r",
       title = "Cross-city consistency by region",
       subtitle = "Red dashed line = global mean") +
  theme_pub() +
  theme(legend.position = "none", plot.margin = margin(5, 30, 5, 5))

fig4 <- fig4a / fig4b + plot_annotation(tag_levels = 'a')
ggsave(file.path(config$output_folder, "main", "Fig4_Cross_City_Consistency.png"),
       fig4, width = config$fig_width_full, height = 8, dpi = config$fig_dpi)

# ============================================================================
# FIGURE 5 - Component effects
# ============================================================================
cat("Figure 5: Component effects...\n")

fig5a <- ggplot(tree_pairs,
                aes(x = reorder(base_class, tree_effect), y = tree_effect)) +
  geom_col(aes(fill = tree_effect > 0)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = mean(tree_pairs$tree_effect),
             color = "red", linetype = "dotted") +
  scale_fill_manual(values = c("TRUE" = "#8B4513", "FALSE" = "#228B22"),
                    guide = "none") +
  coord_flip() +
  labs(x = "Base class", y = "Temperature change (°C)",
       title = "Tree Effects",
       subtitle = sprintf("Mean: %.1f°C cooling", mean(tree_pairs$tree_effect))) +
  theme_pub()

# Building height combined plot (h + m)
height_effects <- bind_rows(
  if (nrow(h_pairs) > 0) h_pairs %>% mutate(type = "Add Highrise (L->LH)",
                                            effect = h_effect) %>%
    select(base_class, type, effect),
  if (nrow(m_pairs) > 0) m_pairs %>% mutate(type = "Add Midrise (L->LM)",
                                            effect = m_effect) %>%
    select(base_class, type, effect)
)

fig5b <- ggplot(height_effects,
                aes(x = reorder(base_class, effect), y = effect, fill = type)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("Add Highrise (L->LH)" = "#FF4500",
                               "Add Midrise (L->LM)"  = "#FFA500"),
                    name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "Temperature change (°C)",
       title = "Building Height Effects") +
  theme_pub()

# Side-by-side layout
fig5 <- fig5a | fig5b
fig5 <- fig5 + plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(config$output_folder, "main", "Fig5_Component_Effects.png"),
       fig5, width = config$fig_width_full, height = 6, dpi = config$fig_dpi)

# ============================================================================
# EXTENDED FIG 1 - Regional rank-abundance
# ============================================================================
cat("ExtFig1: Regional rank-abundance...\n")
regional_class_dist <- df %>%
  group_by(region, sturla_class) %>%
  summarize(n = n(), .groups = "drop_last") %>%
  arrange(desc(n)) %>%
  mutate(pct = 100 * n / sum(n),
         cumulative_pct = cumsum(pct),
         rank = row_number()) %>% ungroup()

ext_fig1 <- ggplot(regional_class_dist, aes(x = rank, y = pct, color = region)) +
  geom_line(linewidth = 0.8) +
  scale_x_log10() +
  scale_color_brewer(palette = "Set1", name = "Region") +
  labs(x = "Class rank (log)", y = "% of regional urban area",
       title = "Class rank-abundance by region") +
  theme_pub()
ggsave(file.path(config$output_folder, "extended", "ExtFig1_Regional_RankAbundance.png"),
       ext_fig1, width = 10, height = 6, dpi = config$fig_dpi)

# ============================================================================
# EXTENDED FIG 2 - Diversity metrics vs population
# ============================================================================
cat("ExtFig2: Diversity metrics...\n")
e2a <- ggplot(city_diversity, aes(x = population/1e6, y = n_classes)) +
  geom_point(alpha = 0.3, size = 0.6) + geom_smooth(method = "lm", color = "red") +
  scale_x_log10(labels = comma) +
  labs(x = "Population (M, log)", y = "Class richness", title = "Richness") + theme_pub()
e2b <- ggplot(city_diversity, aes(x = population/1e6, y = shannon)) +
  geom_point(alpha = 0.3, size = 0.6) + geom_smooth(method = "lm", color = "red") +
  scale_x_log10(labels = comma) +
  labs(x = "Population (M, log)", y = "Shannon", title = "Shannon") + theme_pub()
e2c <- ggplot(city_diversity, aes(x = population/1e6, y = simpson)) +
  geom_point(alpha = 0.3, size = 0.6) + geom_smooth(method = "lm", color = "red") +
  scale_x_log10(labels = comma) +
  labs(x = "Population (M, log)", y = "Simpson", title = "Simpson") + theme_pub()
e2d <- ggplot(city_diversity %>% filter(is.finite(evenness)),
              aes(x = population/1e6, y = evenness)) +
  geom_point(alpha = 0.3, size = 0.6) + geom_smooth(method = "lm", color = "red") +
  scale_x_log10(labels = comma) +
  labs(x = "Population (M, log)", y = "Evenness", title = "Evenness") + theme_pub()
ext_fig2 <- (e2a | e2b) / (e2c | e2d) +
  plot_annotation(tag_levels = 'a', title = "Diversity metrics vs city population")
ggsave(file.path(config$output_folder, "extended", "ExtFig2_Diversity_Metrics.png"),
       ext_fig2, width = 10, height = 8, dpi = config$fig_dpi)

# ============================================================================
# EXTENDED FIG 3 - Top countries
# ============================================================================
cat("ExtFig3: Top countries...\n")
country_summary <- df %>%
  group_by(country, region) %>%
  summarize(n_cities = n_distinct(city_id),
            n_cells = n(), .groups = "drop") %>%
  slice_max(n_cities, n = 20)

ext_fig3 <- ggplot(country_summary,
                   aes(x = reorder(country, n_cities), y = n_cities, fill = region)) +
  geom_col() +
  geom_text(aes(label = n_cities), hjust = -0.1, size = 3) +
  scale_fill_brewer(palette = "Set1", name = "Region") +
  coord_flip() +
  labs(x = NULL, y = "Number of cities",
       title = "Top 20 countries by number of urban areas analyzed") +
  theme_pub() +
  theme(legend.position = "bottom")
ggsave(file.path(config$output_folder, "extended", "ExtFig3_Top_Countries.png"),
       ext_fig3, width = 8, height = 8, dpi = config$fig_dpi)

# ============================================================================
# EXTENDED FIG 4 - Tree cooling by climate
# ============================================================================
cat("ExtFig4: Tree cooling by climate...\n")

tree_climate_surf <- read_csv(file.path(config$output_folder, "new_analytics",
                                        "Table_Tree_Cooling_by_Climate_Surface.csv"),
                              show_col_types = FALSE)

ext_fig4a <- ggplot(tree_climate,
                    aes(x = factor(climate,
                                   levels = c("Continental","Temperate","Subtropical","Tropical")),
                        y = mean_cooling_C, fill = climate)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(aes(label = sprintf("n=%d", n_pairs)), vjust = -0.5, size = 3.2) +
  scale_fill_viridis_d(option = "plasma", guide = "none") +
  labs(x = NULL, y = "Mean tree cooling (C)",
       title = "Tree cooling by climate zone",
       subtitle = "Matched-pair effect: T-absent minus T-present class temperatures") +
  theme_pub()

ext_fig4b <- ggplot(tree_climate_surf %>%
                      filter(context %in% c("With bare", "Without bare",
                                            "With water", "Without water")),
                    aes(x = factor(climate,
                                   levels = c("Continental","Temperate","Subtropical","Tropical")),
                        y = mean_cooling_C, fill = context)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_brewer(palette = "Set2", name = NULL) +
  labs(x = NULL, y = "Mean tree cooling (C)",
       title = "Tree cooling by climate x surface context",
       subtitle = "Asymmetry between bare-context and water-context cooling") +
  theme_pub() + theme(legend.position = "bottom")

ext_fig4 <- ext_fig4a / ext_fig4b + plot_annotation(tag_levels = 'a')
ggsave(file.path(config$output_folder, "extended", "ExtFig4_Tree_Cooling_by_Climate.png"),
       ext_fig4, width = 10, height = 9, dpi = config$fig_dpi)

cat("\nFinished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat(strrep("=", 70), "\n", sep = "")
