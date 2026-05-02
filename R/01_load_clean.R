#' ============================================================================
#' STURLA - DATA LOADING AND CLEANING
#' ============================================================================
#'
#' Loads urban-area CSV files exported by the GEE script (145 files, ~5.2M rows), deduplicates by cell_id,
#' filters invalid LST, computes sturla_class from sturla_code, and saves
#' a cleaned data frame as RDS for fast reuse by downstream scripts.
#'
#' Outputs:
#'   - output/df_clean.rds (cleaned analytical sample)
#'   - output/new_analytics/Table_Dropped_Cities.csv
#'   - output/new_analytics/Table_Loading_Diagnostics.csv
#' ============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(vroom)
})

config <- list(
  data_folder   = here::here("data"),
  output_folder = here::here("output"),
  presence_threshold = 0.05,
  lst_min = 0,
  lst_max = 70
)

cat("\n", strrep("=", 70), "\n", sep = "")
cat("DATA LOAD AND CLEAN\n")
cat(strrep("=", 70), "\n\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Find all main-analysis CSVs except the sensitivity export
all_files <- list.files(config$data_folder, pattern = "^STURLA_.*\\.csv$", full.names = TRUE)
main_files <- all_files[!grepl("Sensitivity", all_files)]
cat("Found", length(main_files), "main-analysis CSV files\n\n")

# Helper: BOM stripper for character columns
strip_bom <- function(x) if (is.character(x)) sub("^﻿", "", x) else x

# Load all main files in one pass with vroom (fast on large CSVs)
cat("Loading", length(main_files), "files with vroom...\n")
t_load_start <- Sys.time()

df_raw <- vroom(
  main_files,
  delim = ",",
  show_col_types = FALSE,
  progress = FALSE,
  altrep = FALSE,
  col_types = cols(
    cell_id      = col_character(),
    city_name    = col_character(),
    country      = col_character(),
    region       = col_character(),
    climate      = col_character(),
    population   = col_double(),
    city_lat     = col_double(),
    city_lon     = col_double(),
    latitude     = col_double(),
    longitude    = col_double(),
    resolution_m = col_double(),
    threshold    = col_double(),
    T            = col_double(),
    G            = col_double(),
    B            = col_double(),
    W            = col_double(),
    P            = col_double(),
    L            = col_double(),
    M            = col_double(),
    H            = col_double(),
    sturla_code  = col_double(),
    LST          = col_double()
  )
)

t_load_end <- Sys.time()
cat("  Loaded:", format(nrow(df_raw), big.mark = ","), "rows in",
    round(as.numeric(difftime(t_load_end, t_load_start, units = "secs")), 1), "sec\n\n")

# Strip BOM from character columns
df_raw <- df_raw %>% mutate(across(where(is.character), strip_bom))

# --- Diagnostics on raw load ---
n_raw          <- nrow(df_raw)
n_dup          <- n_raw - n_distinct(df_raw$cell_id)
n_na_lst       <- sum(is.na(df_raw$LST))
n_oob_lst      <- sum(!is.na(df_raw$LST) & (df_raw$LST <= config$lst_min | df_raw$LST >= config$lst_max))
cities_raw     <- n_distinct(paste(df_raw$city_name, df_raw$country))
cat("Raw load diagnostics:\n")
cat("  Cells:               ", format(n_raw, big.mark = ","), "\n")
cat("  Cell_id duplicates:  ", format(n_dup, big.mark = ","), "\n")
cat("  NA LST:              ", format(n_na_lst, big.mark = ","), "\n")
cat("  Out-of-range LST:    ", format(n_oob_lst, big.mark = ","), "\n")
cat("  Unique city_name x country: ", format(cities_raw, big.mark = ","), "\n\n")

# Identify dropped cities (cities with no valid LST cells)
city_lst_summary <- df_raw %>%
  mutate(city_id = paste(city_name, country, sep = "_")) %>%
  group_by(city_id, city_name, country, region, climate, population) %>%
  summarize(
    n_cells       = n(),
    n_valid_lst   = sum(!is.na(LST) & LST > config$lst_min & LST < config$lst_max),
    pct_valid     = round(100 * n_valid_lst / n_cells, 1),
    .groups = "drop"
  )

dropped_cities <- city_lst_summary %>% filter(n_valid_lst == 0)
partial_cities <- city_lst_summary %>% filter(n_valid_lst > 0 & pct_valid < 50)

cat("Cities entirely dropped (0% valid LST):", nrow(dropped_cities), "\n")
cat("Cities with <50% valid LST:           ", nrow(partial_cities), "\n\n")

write_csv(dropped_cities, file.path(config$output_folder, "new_analytics", "Table_Dropped_Cities.csv"))
write_csv(partial_cities, file.path(config$output_folder, "new_analytics", "Table_PartialCoverage_Cities.csv"))

# --- Clean dataset for analysis ---
cat("Cleaning...\n")

# Code-to-class converter (vectorized, using bitwise ops)
# Encoding: T=1, G=2, B=4, W=8, P=16, L=32, M=64, H=128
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

df <- df_raw %>%
  # Dedupe on cell_id (handles same-name UCDB entries that detected the same urban polygon)
  distinct(cell_id, .keep_all = TRUE) %>%
  # Filter invalid LST
  filter(!is.na(LST), LST > config$lst_min, LST < config$lst_max) %>%
  # Compute sturla_class from sturla_code
  mutate(
    sturla_class = code_to_class_vec(sturla_code),
    city_id = paste(city_name, country, sep = "_"),
    log_pop = log10(population + 1)
  ) %>%
  filter(sturla_class != "Empty")

n_clean <- nrow(df)
n_cities <- n_distinct(df$city_id)
n_countries <- n_distinct(df$country)
n_regions <- n_distinct(df$region)
n_classes <- n_distinct(df$sturla_class)

cat("\nCleaning summary:\n")
cat("  Final cells:       ", format(n_clean, big.mark = ","), "\n")
cat("  Cities:            ", n_cities, "\n")
cat("  Countries:         ", n_countries, "\n")
cat("  Regions:           ", n_regions, "\n")
cat("  Unique STURLA cls: ", n_classes, "\n\n")

# Save loading diagnostics
load_diag <- tibble(
  Metric = c("Files loaded", "Raw cells", "Cell_id duplicates", "NA LST",
             "Out-of-range LST", "Empty class cells removed", "Final cells",
             "Final cities", "Final countries", "Final regions", "Unique STURLA classes",
             "Cities entirely dropped (no valid LST)", "Cities with <50% valid LST"),
  Value = c(length(main_files), format(n_raw, big.mark = ","),
            format(n_dup, big.mark = ","), format(n_na_lst, big.mark = ","),
            format(n_oob_lst, big.mark = ","),
            format(sum(df_raw$sturla_code == 0, na.rm = TRUE), big.mark = ","),
            format(n_clean, big.mark = ","), n_cities, n_countries, n_regions,
            n_classes, nrow(dropped_cities), nrow(partial_cities))
)
write_csv(load_diag, file.path(config$output_folder, "new_analytics", "Table_Loading_Diagnostics.csv"))

# Save cleaned df
saveRDS(df, file.path(config$output_folder, "df_clean.rds"))
cat("Saved cleaned df to df_clean.rds\n")
cat("Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
