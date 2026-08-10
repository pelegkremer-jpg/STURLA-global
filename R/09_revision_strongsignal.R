#' ============================================================================
#' REVISION 1 - Cross-city consistency after excluding strong-signal classes
#' Reviewer 3: "Could the high Spearman correlations be driven primarily by a
#' small number of common classes with strong thermal signals (water = cool,
#' bare/paved = warm)? Test whether consistency persists after excluding
#' strong-signal classes such as water- and bare-surface classes."
#'
#' Reproduces the baseline cross-city Spearman consistency, then recomputes it
#' after removing (a) water-containing classes, (b) bare-containing classes,
#' and (c) both, plus (d) removing the 3 hottest and 3 coolest classes globally.
#'
#' Run after 01_load_clean.R (requires output/df_clean.rds).
#' Produces Supplementary Table 10.
#' ============================================================================

suppressPackageStartupMessages({ library(tidyverse) })

out_dir <- "output/revision1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cfg <- list(min_cells_per_city_class = 30,
            min_cities_for_comparison = 5,
            min_classes_for_cor = 10)

df <- readRDS("output/df_clean.rds")
cat("Loaded", format(nrow(df), big.mark = ","), "cells,",
    n_distinct(df$city_id), "cities\n\n")

# City x class mean LST (same filters as main analysis)
city_class_means <- df %>%
  group_by(city_id, sturla_class) %>%
  summarize(mean_LST = mean(LST), n_cells = n(), .groups = "drop") %>%
  filter(n_cells >= cfg$min_cells_per_city_class)

# Classes present in >= min_cities (stable classes) -- same as baseline
stable_classes <- city_class_means %>%
  count(sturla_class, name = "n_cities") %>%
  filter(n_cities >= cfg$min_cities_for_comparison) %>%
  pull(sturla_class)

ccm <- city_class_means %>% filter(sturla_class %in% stable_classes)

# Global mean temperature per class (to identify hottest/coolest)
class_global_temp <- ccm %>%
  group_by(sturla_class) %>%
  summarize(mean_LST_city = mean(mean_LST), n_cities = n(), .groups = "drop") %>%
  arrange(mean_LST_city)
hottest3 <- tail(class_global_temp$sturla_class, 3)
coolest3 <- head(class_global_temp$sturla_class, 3)

# Function: given a set of classes to keep, compute cross-city Spearman summary
consistency <- function(ccm, keep_classes, label) {
  d <- ccm %>% filter(sturla_class %in% keep_classes)
  mat <- d %>%
    select(city_id, sturla_class, mean_LST) %>%
    pivot_wider(names_from = sturla_class, values_from = mean_LST)
  counts <- rowSums(!is.na(mat[, -1]))
  mat <- mat[counts >= cfg$min_classes_for_cor, ]
  n_cities <- nrow(mat)
  if (n_cities < 50) {
    return(tibble(scenario = label, n_classes_kept = length(keep_classes),
                  n_cities = n_cities, n_pairs = NA, mean_r = NA, median_r = NA,
                  pct_gt05 = NA, pct_gt08 = NA, pct_lt03 = NA))
  }
  cm <- cor(t(mat[, -1]), use = "pairwise.complete.obs", method = "spearman")
  pl <- cm[lower.tri(cm)]; pl <- pl[!is.na(pl)]
  tibble(scenario = label, n_classes_kept = length(keep_classes),
         n_cities = n_cities, n_pairs = length(pl),
         mean_r = mean(pl), median_r = median(pl),
         pct_gt05 = 100 * mean(pl > 0.5),
         pct_gt08 = 100 * mean(pl > 0.8),
         pct_lt03 = 100 * mean(pl < 0.3))
}

all_classes <- unique(ccm$sturla_class)
keep_noW  <- all_classes[!str_detect(all_classes, "W")]
keep_noB  <- all_classes[!str_detect(all_classes, "B")]
keep_noWB <- all_classes[!str_detect(all_classes, "W|B")]
keep_noExtreme <- setdiff(all_classes, c(hottest3, coolest3))

cat("Total stable classes:", length(all_classes), "\n")
cat("  drop W-containing  -> keep", length(keep_noW), "\n")
cat("  drop B-containing  -> keep", length(keep_noB), "\n")
cat("  drop W|B-containing-> keep", length(keep_noWB), "\n")
cat("  hottest3:", paste(hottest3, collapse = ", "),
    "| coolest3:", paste(coolest3, collapse = ", "), "\n\n")

results <- bind_rows(
  consistency(ccm, all_classes,     "Baseline (all classes)"),
  consistency(ccm, keep_noW,        "Exclude water-containing (W)"),
  consistency(ccm, keep_noB,        "Exclude bare-containing (B)"),
  consistency(ccm, keep_noWB,       "Exclude water & bare (W or B)"),
  consistency(ccm, keep_noExtreme,  "Exclude 3 hottest + 3 coolest classes")
) %>% mutate(across(where(is.numeric), ~round(.x, 3)))

print(results)
write_csv(results, file.path(out_dir, "Table_CrossCity_StrongSignal_Exclusion.csv"))
cat("\nDONE. Output in:", out_dir, "\n")
