#' ============================================================================
#' REVISION 1 - Supplementary Fig 2 (threshold sensitivity, all 11,214 cities)
#' Plots class count and tree cooling against the presence threshold using the
#' global threshold-sensitivity table produced by 08_revision_threshold_global.R.
#'
#' Run after 08_revision_threshold_global.R.
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(patchwork)
})

theme_pub <- function() {
  theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = "gray70"),
          axis.ticks = element_line(color = "gray70"),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11))
}

d <- read_csv("output/revision1/Table_Threshold_Sensitivity_GLOBAL.csv",
              show_col_types = FALSE)

main_tree_cooling <- 3.0  # global 5% value

f_a <- ggplot(d, aes(x = threshold * 100, y = n_classes)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 5, color = "red", linetype = "dashed") +
  annotate("text", x = 5, y = max(d$n_classes) * 0.97,
           label = "Main analysis", color = "red", hjust = -0.1) +
  labs(x = "Presence threshold (%)", y = "Number of classes",
       title = "Class count vs threshold") +
  theme_pub()

f_b <- ggplot(d, aes(x = threshold * 100, y = tree_cooling_C)) +
  geom_line(color = "#228B22", linewidth = 1) +
  geom_point(size = 3, color = "#228B22") +
  geom_hline(yintercept = main_tree_cooling, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 5, color = "red", linetype = "dashed") +
  annotate("text", x = 12, y = main_tree_cooling + 0.15,
           label = sprintf("Main analysis: %.1f C", main_tree_cooling),
           color = "red") +
  coord_cartesian(ylim = c(0, max(d$tree_cooling_C) + 1)) +
  labs(x = "Presence threshold (%)", y = "Tree cooling (C)",
       title = "Tree cooling vs threshold") +
  theme_pub()

fig <- f_a / f_b +
  plot_annotation(tag_levels = "a",
                  title = "Sensitivity to component-presence threshold (all 11,214 urban areas)")

out <- "output/revision1/SuppFig2_Threshold_Sensitivity_global.png"
ggsave(out, fig, width = 8, height = 8, dpi = 300)
cat("wrote", out, "\n")
print(d)
