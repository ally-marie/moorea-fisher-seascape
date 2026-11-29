# ============================================================================
# SCRIPT 1: DATA PREPARATION AND FILTERING
# ============================================================================
# Purpose: Load, filter, standardize, and prepare datasets for analysis
#          This script prepares data for both binomial and gamma models
#          Output: Saves prepared datasets to RDS files for the later scripts
# ============================================================================

rm(list=ls())
graphics.off()

# ============================================================================
# STEP 1: LOAD LIBRARIES
# ============================================================================
cat("\n=== STEP 1: Loading libraries ===\n")

library(tidyverse)
library(sf)

cat("✓ Libraries loaded\n")

# ============================================================================
# STEP 2: DEFINE HELPER FUNCTIONS
# ============================================================================
cat("\n=== STEP 2: Defining helper functions ===\n")

# Standardization function: standardizes variables by mean and 2*SD
# Formula: (x - mean) / (2 * SD)
standard_fun <- function(x) {(x - mean(x, na.rm = T)) / (2 * sd(x, na.rm = T))}

cat("✓ Helper functions defined\n")

# ============================================================================
# STEP 3: LOAD DATA
# ============================================================================
cat("\n=== STEP 3: Loading grid data ===\n")

# Grid size (default 50x50). Override via environment variable GRID_SIZE.
# Example: GRID_SIZE=100x100 Rscript code/01_prepare_model_data.R
grid_size <- Sys.getenv("GRID_SIZE", unset = "50x50")

# Output base directory for results (organized by data/models/tables/figures/etc.)
# Base tree is overridable via OUTPUT_BASE (default output).
output_base <- Sys.getenv("OUTPUT_BASE", unset = "output")
output_base_dir <- file.path(output_base, "grid_fisher", grid_size)
data_dir <- file.path(output_base_dir, "data")
tables_dir <- file.path(output_base_dir, "tables")
figures_dir <- file.path(output_base_dir, "figures")
models_dir <- file.path(output_base_dir, "models")
shp_dir <- file.path(output_base_dir, "shp")
for (d in c(data_dir, tables_dir, figures_dir, models_dir, shp_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# Load ALL-year grid dataset (one row per grid)
all_year_path <- file.path("restricted", "2_data", "2_grid_outputs", "combined_by_grid", grid_size,
                           paste0("parameters_ALLyear_grid_", grid_size, ".csv"))
if (!file.exists(all_year_path)) {
  stop("ERROR: All-year grid dataset not found.\n  Expected: ", all_year_path,
       "\n  Please run the grid-products pipeline first (creates the combined grid datasets).",
       "\n  Suggested: Rscript 1_code/1_pipelines/grid_products/run/run_grid_products_pipeline.R")
}
all_year <- read.csv(all_year_path, header = TRUE, stringsAsFactors = FALSE)
if ("grid_ID" %in% names(all_year) && !"ID" %in% names(all_year)) {
  all_year <- all_year %>% rename(ID = grid_ID)
} else if (colnames(all_year)[1] != "ID" && !"ID" %in% names(all_year)) {
  colnames(all_year)[1] <- "ID"
}
all_year$ID <- as.numeric(all_year$ID)

# Load BY-year dataset (one row per grid-year), then filter years early to reduce memory
by_year_path <- file.path("restricted", "2_data", "2_grid_outputs", "combined_by_grid", grid_size,
                          paste0("parameters_BYyear_grid_", grid_size, ".csv"))

# Special case for 5x5: by-year output may be written as a Parquet dataset instead of a single CSV
by_year_parquet_dir <- file.path("restricted", "2_data", "2_grid_outputs", "combined_by_grid", grid_size,
                                 paste0("parameters_BYyear_grid_", grid_size, "_parquet"))

if (file.exists(by_year_path)) {
  by_year <- read.csv(by_year_path, header = TRUE, stringsAsFactors = FALSE)
} else if (dir.exists(by_year_parquet_dir)) {
  if (!requireNamespace("arrow", quietly = TRUE)) {
    stop("ERROR: By-year Parquet dataset found but Arrow is not available.\n  Found: ",
         by_year_parquet_dir)
  }
  cat("✓ Loading BY-year data from Parquet dataset (Arrow):", by_year_parquet_dir, "\n")
  by_year_ds <- arrow::open_dataset(by_year_parquet_dir, format = "parquet")
  # Read only the analysis years to keep memory manageable
  by_year <- by_year_ds %>%
    dplyr::filter(Year %in% c(2018, 2019)) %>%
    dplyr::collect()
  rm(by_year_ds); gc()
} else {
  stop("ERROR: By-year grid dataset not found.\n  Expected CSV: ", by_year_path,
       "\n  Or Parquet dataset: ", by_year_parquet_dir,
       "\n  Please re-run the grid-products pipeline to regenerate combined grid outputs.",
       "\n  Suggested: Rscript 1_code/1_pipelines/grid_products/run/run_grid_products_pipeline.R")
}

if ("grid_ID" %in% names(by_year) && !"ID" %in% names(by_year)) {
  by_year <- by_year %>% rename(ID = grid_ID)
} else if (colnames(by_year)[1] != "ID" && !"ID" %in% names(by_year)) {
  colnames(by_year)[1] <- "ID"
}
if ("year" %in% names(by_year) && !("Year" %in% names(by_year))) {
  by_year <- by_year %>% rename(Year = year)
}
by_year$ID <- as.numeric(by_year$ID)

# Filter to analysis years (2018-2019 only) BEFORE joining (skip if already filtered via Parquet)
cat("\n  Filtering BY-year dataset to 2018-2019 before joining...\n")
n_before_year <- nrow(by_year)
by_year <- by_year %>% filter(Year %in% c(2018, 2019))
cat("  ✓ Kept", nrow(by_year), "rows (removed", n_before_year - nrow(by_year), "rows from other years)\n")

# Join: attach all-year grid attributes to each grid-year row (many-to-one by ID)
allDat_raw <- left_join(by_year, all_year, by = "ID")
rm(by_year, all_year); gc()

cat("✓ Joined data loaded:\n")
cat("  Rows (grid-year):", nrow(allDat_raw), "\n")
cat("  Columns:", ncol(allDat_raw), "\n")

# Read in spatial grids (shapefile)
grid_filename <- paste0("parameters_ALLyear_grid_", grid_size, ".shp")
grid_shp_path <- paste0("restricted/2_data/2_grid_outputs/combined_by_grid/", 
                        grid_size, "/", grid_filename)
if(file.exists(grid_shp_path)) {
  grids <- st_read(grid_shp_path) %>%
    st_transform(crs = 32706) %>%
    filter(!st_is_empty(.)) %>%
    mutate(ID = seq_len(nrow(.)))
  cat("✓ Spatial grids loaded:", nrow(grids), "grids\n")
} else {
  cat("⚠ Spatial grid shapefile not found (continuing without it):\n  ", grid_shp_path, "\n", sep = "")
  grids <- NULL
}

# ============================================================================
# STEP 3.1: PREPARE RAW DATA FOR FILTERING
# ============================================================================
cat("\n=== STEP 3.1: Preparing raw data for filtering ===\n")

# Standardize latitude/longitude column names
if("centroidLat" %in% names(allDat_raw)) {
  allDat_raw <- allDat_raw %>% 
    rename(latitude = centroidLat,
           longitude = centroidLon)
  cat("✓ Renamed centroidLat → latitude, centroidLon → longitude\n")
}

# Filter to analysis years (2018-2019 only)
cat("\n  Filtering to 2018-2019 data only...\n")
n_before_year <- nrow(allDat_raw)
allDat_raw <- allDat_raw %>% filter(Year %in% c(2018, 2019))
cat("  ✓ Kept", nrow(allDat_raw), "rows (removed", n_before_year - nrow(allDat_raw), "rows from other years)\n")

# Create combined spear fishing metrics
cat("\n  Creating combined spear fishing metrics...\n")
allDat_raw <- allDat_raw %>% 
  mutate(
    spear_combined_Density = case_when(
      is.na(spearDensity) & is.na(spear_inv_Density) ~ NA_real_,
      is.na(spearDensity) ~ spear_inv_Density,
      is.na(spear_inv_Density) ~ spearDensity,
      TRUE ~ spearDensity + spear_inv_Density
    ),
    fishing_PA_spear_combined = case_when(
      spear_combined_Density > 0 ~ 1,
      is.na(spear_combined_Density) ~ 0,
      TRUE ~ 0
    )
  )
cat("✓ Created spear_combined_Density and fishing_PA_spear_combined\n")

# ============================================================================
# STEP 3.2: FILTER RAW DATA
# ============================================================================
cat("\n=== STEP 3.2: Filtering raw data ===\n")

# Filter 1: Remove rows missing benthic OR fish data
cat("\n  Filter 1: Removing rows missing benthic OR fish data (need both)...\n")
n_before_eco <- nrow(allDat_raw)
benthic_col <- "benthic_byYear_Sand"
fish_col <- "fish_byYear_all_fish_biomass_m2"

if(benthic_col %in% names(allDat_raw) && fish_col %in% names(allDat_raw)) {
  allDat_raw <- allDat_raw %>%
    filter(!is.na(.data[[benthic_col]]) & !is.na(.data[[fish_col]]))
  cat("  ✓ Kept", nrow(allDat_raw), "rows with both benthic and fish data (removed", 
      n_before_eco - nrow(allDat_raw), "rows)\n")
}

# Filter 2: Remove grids without Label/Lagoon assigned
cat("\n  Filter 2: Removing grids without Label/Lagoon assigned...\n")
n_before_label <- nrow(allDat_raw)
allDat_raw <- allDat_raw %>% filter(!is.na(Label))
cat("  ✓ Kept", nrow(allDat_raw), "rows with Label assigned (removed", 
    n_before_label - nrow(allDat_raw), "rows)\n")

cat("\n✓ STEP 3.2 complete: Raw data filtered\n")

# ============================================================================
# STEP 3.3: FILTER PIHENA AND CALCULATE LAGOON SUMMARY STATISTICS
# ============================================================================
cat("\n=== STEP 3.3: Filtering Pihaena and calculating lagoon summary statistics ===\n")

# Filter 3: Remove west half of Pihaena
cat("\n  Filter 3: Removing west half of Pihaena (longitude < -149.850)...\n")
n_before_pihaena <- nrow(allDat_raw)
allDat_raw <- allDat_raw %>% filter(!(Label == "Pihaena" & longitude < -149.850))
cat("  ✓ Kept", nrow(allDat_raw), "rows (removed", 
    n_before_pihaena - nrow(allDat_raw), "rows from west half of Pihaena)\n")

# Count grids with ecological data per lagoon (for summary table in STEP 5)
grids_with_ecological_data <- allDat_raw %>%
  group_by(Label) %>%
  dplyr::summarize(n_grids_usable = n_distinct(ID), .groups = "drop")
cat("\n  Grids with ecological data per lagoon:\n")
print(grids_with_ecological_data)

cat("\n✓ STEP 3.3 complete: Pihaena filtered and lagoon summary statistics calculated\n")

# ============================================================================
# STEP 3.4: EXCLUDE LAGOONS WITH INSUFFICIENT DATA
# ============================================================================
cat("\n=== STEP 3.4: Excluding lagoons with insufficient data ===\n")

# Filter 4: Remove Tiahura and Papetoai
cat("\n  Filter 4: Removing Tiahura and Papetoai (insufficient data coverage)...\n")
n_before_lagoons <- nrow(allDat_raw)
allDat <- allDat_raw %>% filter(!(Label %in% c("Tiahura", "Papetoai")))
cat("  ✓ Kept", nrow(allDat), "rows after removing excluded lagoons (removed", 
    n_before_lagoons - nrow(allDat), "rows)\n")

cat("\n✓ STEP 3.4 complete: Lagoons excluded\n")
cat("  Final filtered data:", nrow(allDat), "rows\n")
cat("  Lagoons included:", paste(sort(unique(allDat$Label)), collapse = ", "), "\n")

# ============================================================================
# STEP 3.5: SELECT COLUMNS OF INTEREST
# ============================================================================
cat("\n=== STEP 3.5: Selecting columns of interest ===\n")

# Define columns to keep
core_cols <- c("ID", "Year", "Label", "Lagoon", "longitude", "latitude")
fishing_cols <- c("spear", "spear_inv", "spearDensity", "spear_inv_Density",
                  "spear_combined_Density", "fishing_PA_spear_combined",
                  "allTime", "nSegm", "nEvents", "nFishers",
                  "Segm", "Events", "Fishers")
eco_fish_cols <- c(
  "fish_byYear_n_min", "fish_byYear_area_fish_m2", "fish_byYear_pct_area_covered",
  "fish_byYear_total_target_richness", "fish_byYear_target_species_count_Rabbitfish",
  "fish_byYear_target_species_count_Surgeonfish", "fish_byYear_target_species_count_Emperor",
  "fish_byYear_target_species_count_Goatfish", "fish_byYear_target_species_count_Parrotfish",
  "fish_byYear_target_species_count_Grouper", "fish_byYear_target_species_count_Unicornfish",
  "fish_byYear_target_species_count_Snapper", "fish_byYear_target_species_count_Jack",
  "fish_byYear_target_species_count_Soldierfish", "fish_byYear_target_species_count_Wrasse",
  "fish_byYear_target_species_count_Chub", "fish_byYear_total_target_biomass_m2",
  "fish_byYear_total_target_density_m2", "fish_byYear_all_fish_biomass_m2",
  "fish_byYear_all_fish_density_m2", "fish_byYear_all_fish_species_count",
  "fish_byYear_total_herb_richness", "fish_byYear_herb_species_count_Browser",
  "fish_byYear_herb_species_count_Detritivore", "fish_byYear_herb_species_count_Grazer",
  "fish_byYear_herb_species_count_Scraper", "fish_byYear_herb_species_count_Excavator",
  "fish_byYear_total_herb_biomass_m2", "fish_byYear_total_herb_density_m2"
)
eco_benthic_cols <- c(
  # Raw values (needed for recalculation of standardized values)
  "benthic_byYear_Coral", "benthic_byYear_Algae", "benthic_byYear_HardSub",
  # Standardized values (will be recalculated from raw values)
  "benthic_byYear_CoralStd", "benthic_byYear_AlgaeStd", "benthic_byYear_HardStd",
  # Other benthic metrics
  "benthic_byYear_n_photos", "benthic_byYear_coral_algae_ratio",
  "benthic_byYear_Sand", "benthic_byYear_SOFT_RUBB", "benthic_byYear_SoftSub"
)
substrate_cols <- c("Sand", "SOFT_RUBB", "SoftSub")
spatial_cols <- c("depth_m_mean", "depth_m_sd", "maxRel_m", "vrm_mean",
                  "area_m2", "min_dist_to_crest_m", "centroid_dist_to_crest_m",
                  "min_dist_to_shore_m", "centroid_dist_to_shore_m",
                  "offshore_ratio_centroid", "min_dist_to_pass_m",
                  "centroid_dist_to_pass_m", "min_dist_to_deep_m",
                  "centroid_dist_to_deep_m", "min_dist_to_mpa_m",
                  "centroid_dist_to_mpa_m", "area_MPA_m2", "perc_MPA", "mpa",
                  "data_coverage_pct", "island_side")

cols_to_keep <- c(core_cols, 
                  fishing_cols[fishing_cols %in% names(allDat)],
                  eco_fish_cols[eco_fish_cols %in% names(allDat)],
                  eco_benthic_cols[eco_benthic_cols %in% names(allDat)],
                  spatial_cols[spatial_cols %in% names(allDat)],
                  substrate_cols[substrate_cols %in% names(allDat)])

allDat <- allDat %>% dplyr::select(all_of(cols_to_keep))

cat("✓ Selected", length(cols_to_keep), "columns of interest\n")

# ============================================================================
# STEP 4: AGGREGATE DATA (ONE ROW PER GRID)
# ============================================================================
cat("\n=== STEP 4: Aggregating data to one row per grid ===\n")

# Helper functions
safe_mean <- function(x) {
  if(all(is.na(x))) return(NA_real_)
  if(sum(!is.na(x)) == 1) return(x[!is.na(x)][1])
  mean(x, na.rm = TRUE)
}
safe_sum <- function(x) {
  sum(ifelse(is.na(x), 0, x), na.rm = TRUE)
}
safe_first <- function(x) {
  if(all(is.na(x))) return(NA_real_)
  x[!is.na(x)][1]
}

# Identify column types
all_cols <- names(allDat)
all_eco_cols <- all_cols[grepl("^fish_byYear_|^benthic_byYear_", all_cols)]
eco_sum_cols <- c("fish_byYear_n_min", "benthic_byYear_n_photos", "fish_byYear_area_fish_m2")
eco_sum_cols <- eco_sum_cols[eco_sum_cols %in% all_eco_cols]

# CRITICAL: Exclude standardized benthic values and ratios from averaging
# Standardized values (CoralStd, AlgaeStd, HardStd) and ratios (coral_algae_ratio) 
# should NOT be averaged directly. Instead, we'll average raw values and recalculate ratios
benthic_std_cols <- c("benthic_byYear_CoralStd", "benthic_byYear_AlgaeStd", "benthic_byYear_HardStd",
                      "benthic_byYear_coral_algae_ratio")
benthic_std_cols <- benthic_std_cols[benthic_std_cols %in% all_eco_cols]

# All other ecological columns to average (excluding sum cols and standardized cols)
eco_avg_cols <- all_eco_cols[!all_eco_cols %in% c(eco_sum_cols, benthic_std_cols)]

fishing_cols_special <- c("spear", "spear_inv", "spearDensity", "spear_inv_Density",
                          "spear_combined_Density", "fishing_PA_spear_combined",
                          "allTime", "nSegm", "nEvents", "nFishers", 
                          "Segm", "Events", "Fishers")
fishing_cols_special <- fishing_cols_special[fishing_cols_special %in% all_cols]
exclude_from_other <- c("Year", "ID", fishing_cols_special, all_eco_cols)
other_cols <- all_cols[!all_cols %in% exclude_from_other]

# Aggregate
allDat_aggregated <- allDat %>%
  group_by(ID) %>%
  dplyr::summarize(
    across(any_of(eco_sum_cols), safe_sum, .names = "{.col}"),
    across(any_of(eco_avg_cols), safe_mean, .names = "{.col}"),
    across(any_of(fishing_cols_special), safe_first, .names = "{.col}"),
    across(any_of(other_cols), first, .names = "{.col}"),
    .groups = "drop"
  ) %>%
  dplyr::select(-any_of("Year"))

# CRITICAL: Recalculate standardized benthic values and ratios from averaged raw values
# This is mathematically correct: Ratio(averages) ≠ Average(ratios)
# We average raw values first, then calculate ratios
raw_cols_exist <- all(c("benthic_byYear_Coral", "benthic_byYear_Algae", "benthic_byYear_HardSub") %in% names(allDat_aggregated))

if (raw_cols_exist) {
  cat("\n  Recalculating standardized benthic values from averaged raw values...\n")
  denominator <- allDat_aggregated$benthic_byYear_Coral + 
                 allDat_aggregated$benthic_byYear_Algae + 
                 allDat_aggregated$benthic_byYear_HardSub
  
  allDat_aggregated$benthic_byYear_CoralStd <- ifelse(
    denominator > 0,
    allDat_aggregated$benthic_byYear_Coral / denominator,
    0
  )
  allDat_aggregated$benthic_byYear_AlgaeStd <- ifelse(
    denominator > 0,
    allDat_aggregated$benthic_byYear_Algae / denominator,
    0
  )
  allDat_aggregated$benthic_byYear_HardStd <- ifelse(
    denominator > 0,
    allDat_aggregated$benthic_byYear_HardSub / denominator,
    0
  )
  
  # Recalculate coral_algae_ratio from averaged raw values
  allDat_aggregated$benthic_byYear_coral_algae_ratio <- ifelse(
    allDat_aggregated$benthic_byYear_Algae > 0,
    allDat_aggregated$benthic_byYear_Coral / allDat_aggregated$benthic_byYear_Algae,
    ifelse(allDat_aggregated$benthic_byYear_Coral > 0, Inf, NA_real_)
  )
  
  cat("  ✓ Recalculated CoralStd, AlgaeStd, HardStd, and coral_algae_ratio from averaged raw values\n")
} else {
  # If raw values don't exist, check if standardized values already exist (from original data)
  # This can happen if the data was already aggregated or if raw values weren't included
  std_cols_exist <- all(c("benthic_byYear_CoralStd", "benthic_byYear_AlgaeStd", "benthic_byYear_HardStd") %in% names(allDat_aggregated))
  if (std_cols_exist) {
    warning("Raw benthic values (Coral, Algae, HardSub) not found, but standardized values exist. ",
            "Using existing standardized values (may have been averaged directly - not ideal).")
    cat("  ⚠ Using existing standardized values (raw values not available for recalculation)\n")
  } else {
    warning("Raw benthic values (Coral, Algae, HardSub) not found. Cannot recalculate standardized values.")
    cat("  ⚠ Standardized benthic values will not be available\n")
  }
}

allDat <- allDat_aggregated
cat("  ✓ Combined to one row per grid:", nrow(allDat), "rows\n")

# ============================================================================
# STEP 5: COMPREHENSIVE LAGOON SUMMARY TABLE
# ============================================================================
cat("\n=== STEP 5: Creating comprehensive lagoon summary table ===\n")

# Note: Using allDat_raw (before final lagoon exclusions) to show all grids with ecological data
usable_grids_after_step33 <- allDat_raw %>%
  group_by(Label) %>%
  dplyr::summarize(n_usable_grids = n_distinct(ID), .groups = "drop")

fish_survey_data <- allDat %>%
  group_by(Label) %>%
  dplyr::summarize(
    total_fish_survey_minutes = sum(fish_byYear_n_min, na.rm = TRUE),
    total_fish_survey_area_m2 = sum(fish_byYear_area_fish_m2, na.rm = TRUE),
    .groups = "drop"
  )

allDat <- allDat %>%
  mutate(
    minutes_per_grid = ifelse(is.na(spear), 0, spear) + ifelse(is.na(spear_inv), 0, spear_inv)
  )

comprehensive_summary <- allDat %>%
  group_by(Label) %>%
  dplyr::summarize(
    total_minutes_spearfishing = sum(minutes_per_grid, na.rm = TRUE),
    n_fished_grids = sum(fishing_PA_spear_combined == 1, na.rm = TRUE),
    total_minutes_fished_grids = sum(
      ifelse(fishing_PA_spear_combined == 1, minutes_per_grid, 0), 
      na.rm = TRUE
    ),
    avg_minutes_per_fished_grid = ifelse(
      n_fished_grids > 0,
      total_minutes_fished_grids / n_fished_grids,
      0
    ),
    n_grids_with_fishing = sum(fishing_PA_spear_combined == 1, na.rm = TRUE),
    n_total_grids = n(),
    pct_grids_with_spear_fishing = round((n_grids_with_fishing / n_total_grids) * 100, 1),
    avg_fishers_per_grid = if("nFishers" %in% names(allDat)) {
      mean(nFishers, na.rm = TRUE)
    } else {
      NA_real_
    },
    avg_benthic_photos_per_grid = if("benthic_byYear_n_photos" %in% names(allDat)) {
      mean(benthic_byYear_n_photos, na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  left_join(usable_grids_after_step33, by = "Label") %>%
  left_join(fish_survey_data, by = "Label") %>%
  mutate(
    avg_grid_area_m2 = {
      # Parse grid side length from "50x50" style string
      grid_side_m <- suppressWarnings(as.numeric(strsplit(grid_size, "x", fixed = TRUE)[[1]][1]))
      if(is.na(grid_side_m)) {
        warning("Could not parse grid side length from grid_size='", grid_size, "'. Falling back to 2500 m2.")
        2500
      } else {
        grid_side_m^2
      }
    },
    total_fish_survey_area_m2 = ifelse(is.na(total_fish_survey_area_m2), 0, total_fish_survey_area_m2),
    avg_pct_grid_surveyed = ifelse(
      n_total_grids > 0 & avg_grid_area_m2 > 0,
      (total_fish_survey_area_m2 / (n_total_grids * avg_grid_area_m2)) * 100,
      0
    ),
    total_minutes_spearfishing = round(total_minutes_spearfishing, 0),
    avg_minutes_per_fished_grid = round(avg_minutes_per_fished_grid, 1),
    avg_fishers_per_grid = round(avg_fishers_per_grid, 1),
    avg_benthic_photos_per_grid = round(avg_benthic_photos_per_grid, 1),
    total_fish_survey_minutes = round(total_fish_survey_minutes, 0),
    total_fish_survey_area_m2 = round(total_fish_survey_area_m2, 0),
    avg_pct_grid_surveyed = round(avg_pct_grid_surveyed, 1)
  ) %>%
  dplyr::select(
    `Lagoon` = Label,
    `Number of useable ecological grids (after step 3.3)` = n_usable_grids,
    `Total minutes spearfishing (spear + spear_inv)` = total_minutes_spearfishing,
    `Avg minutes fished per fished grid` = avg_minutes_per_fished_grid,
    `Percentage of grids with spear fishing (PA = 1)` = pct_grids_with_spear_fishing,
    `Avg number of fishers per grid` = avg_fishers_per_grid,
    `Avg number of benthic photos per grid` = avg_benthic_photos_per_grid,
    `Total minutes fish surveyed` = total_fish_survey_minutes,
    `Total area fish surveyed (m²)` = total_fish_survey_area_m2,
    `Avg % of grid surveyed` = avg_pct_grid_surveyed
  ) %>%
  arrange(Lagoon)

cat("\n  Comprehensive Lagoon Summary Table:\n")
print(comprehensive_summary)

# Save to CSV in the same location as prepared data
# Will be saved to: {OUTPUT_BASE}/grid_fisher/{grid_size}/data/
comprehensive_summary_path <- file.path(data_dir, "comprehensive_lagoon_summary.csv")
write.csv(comprehensive_summary, comprehensive_summary_path, row.names = FALSE)
cat("\n  ✓ Saved comprehensive lagoon summary to:", comprehensive_summary_path, "\n")

# ============================================================================
# STEP 6: PREPARE ANALYSIS DATASET (RENAME COLUMNS)
# ============================================================================
cat("\n=== STEP 6: Preparing analysis dataset (renaming columns) ===\n")

# First, select all columns we need, then rename benthic columns conditionally
sub_allDat <- allDat %>%
  dplyr::select(
    ID, Label, longitude, latitude,
    any_of("Lagoon"),
    all_of(c("spear", "spear_inv", "spearDensity", "spear_inv_Density",
             "spear_combined_Density", "fishing_PA_spear_combined",
             "allTime", "nSegm", "nEvents", "nFishers",
             "Segm", "Events", "Fishers")),
    any_of(c("depth_m_mean", "depth_m_sd", "maxRel_m", "vrm_mean",
             "area_m2", "min_dist_to_crest_m", "centroid_dist_to_crest_m",
             "min_dist_to_shore_m", "centroid_dist_to_shore_m",
             "offshore_ratio_centroid", "min_dist_to_pass_m",
             "centroid_dist_to_pass_m", "min_dist_to_deep_m",
             "centroid_dist_to_deep_m", "min_dist_to_mpa_m",
             "centroid_dist_to_mpa_m", "area_MPA_m2", "perc_MPA", "mpa",
             "data_coverage_pct", "island_side")),
    # Get benthic standardized columns (will rename them below)
    # Note: These should exist after recalculation in STEP 4
    any_of(c("benthic_byYear_CoralStd", "benthic_byYear_AlgaeStd", "benthic_byYear_HardStd",
             "benthic_byYear_n_photos", "benthic_byYear_coral_algae_ratio")),
    allFish_Biomass = fish_byYear_all_fish_biomass_m2,
    allFish_Density = fish_byYear_all_fish_density_m2,
    targeted_Biomass = fish_byYear_total_target_biomass_m2,
    n_min = fish_byYear_n_min,
    area_fish_m2 = fish_byYear_area_fish_m2,
    pct_area_covered = fish_byYear_pct_area_covered,
    total_target_richness = fish_byYear_total_target_richness,
    target_species_count_Rabbitfish = fish_byYear_target_species_count_Rabbitfish,
    target_species_count_Surgeonfish = fish_byYear_target_species_count_Surgeonfish,
    target_species_count_Emperor = fish_byYear_target_species_count_Emperor,
    target_species_count_Goatfish = fish_byYear_target_species_count_Goatfish,
    target_species_count_Parrotfish = fish_byYear_target_species_count_Parrotfish,
    target_species_count_Grouper = fish_byYear_target_species_count_Grouper,
    target_species_count_Unicornfish = fish_byYear_target_species_count_Unicornfish,
    target_species_count_Snapper = fish_byYear_target_species_count_Snapper,
    target_species_count_Jack = fish_byYear_target_species_count_Jack,
    target_species_count_Soldierfish = fish_byYear_target_species_count_Soldierfish,
    target_species_count_Wrasse = fish_byYear_target_species_count_Wrasse,
    target_species_count_Chub = fish_byYear_target_species_count_Chub,
    total_target_density_m2 = fish_byYear_total_target_density_m2,
    all_fish_species_count = fish_byYear_all_fish_species_count,
    total_herb_richness = fish_byYear_total_herb_richness,
    herb_species_count_Browser = fish_byYear_herb_species_count_Browser,
    herb_species_count_Detritivore = fish_byYear_herb_species_count_Detritivore,
    herb_species_count_Grazer = fish_byYear_herb_species_count_Grazer,
    herb_species_count_Scraper = fish_byYear_herb_species_count_Scraper,
    herb_species_count_Excavator = fish_byYear_herb_species_count_Excavator,
    total_herb_biomass_m2 = fish_byYear_total_herb_biomass_m2,
    total_herb_density_m2 = fish_byYear_total_herb_density_m2,
    any_of(c("Sand", "SOFT_RUBB", "SoftSub",
             "benthic_byYear_Sand", "benthic_allYear_Sand",
             "benthic_byYear_SOFT_RUBB", "benthic_allYear_SOFT_RUBB",
             "benthic_byYear_SoftSub", "benthic_allYear_SoftSub"))
  ) %>%
  # Rename benthic standardized columns if they exist
  {if("benthic_byYear_CoralStd" %in% names(.)) 
    rename(., CoralStd = benthic_byYear_CoralStd) else .} %>%
  {if("benthic_byYear_AlgaeStd" %in% names(.)) 
    rename(., AlgaeStd = benthic_byYear_AlgaeStd) else .} %>%
  {if("benthic_byYear_HardStd" %in% names(.)) 
    rename(., HardStd = benthic_byYear_HardStd) else .} %>%
  {if("benthic_byYear_n_photos" %in% names(.)) 
    rename(., n_photos = benthic_byYear_n_photos) else .} %>%
  {if("benthic_byYear_coral_algae_ratio" %in% names(.)) 
    rename(., coral_algae_ratio = benthic_byYear_coral_algae_ratio) else .} %>%
  # Rename substrate columns
  {if("benthic_byYear_Sand" %in% names(.) && !"Sand" %in% names(.)) 
    rename(., Sand = benthic_byYear_Sand) else 
    if("benthic_allYear_Sand" %in% names(.) && !"Sand" %in% names(.)) 
    rename(., Sand = benthic_allYear_Sand) else .} %>%
  {if("benthic_byYear_SOFT_RUBB" %in% names(.) && !"SOFT_RUBB" %in% names(.)) 
    rename(., SOFT_RUBB = benthic_byYear_SOFT_RUBB) else 
    if("benthic_allYear_SOFT_RUBB" %in% names(.) && !"SOFT_RUBB" %in% names(.)) 
    rename(., SOFT_RUBB = benthic_allYear_SOFT_RUBB) else .} %>%
  {if("benthic_byYear_SoftSub" %in% names(.) && !"SoftSub" %in% names(.)) 
    rename(., SoftSub = benthic_byYear_SoftSub) else 
    if("benthic_allYear_SoftSub" %in% names(.) && !"SoftSub" %in% names(.)) 
    rename(., SoftSub = benthic_allYear_SoftSub) else .} %>%
  # Remove original benthic column names (keep only renamed versions)
  dplyr::select(-any_of(c("benthic_byYear_Sand", "benthic_allYear_Sand",
                          "benthic_byYear_SOFT_RUBB", "benthic_allYear_SOFT_RUBB",
                          "benthic_byYear_SoftSub", "benthic_allYear_SoftSub",
                          "benthic_byYear_CoralStd", "benthic_byYear_AlgaeStd", 
                          "benthic_byYear_HardStd", "benthic_byYear_n_photos",
                          "benthic_byYear_coral_algae_ratio")))

cat("✓ Analysis dataset created with renamed columns\n")
cat("  Rows:", nrow(sub_allDat), "\n")
cat("  Columns:", ncol(sub_allDat), "\n")

# ============================================================================
# STEP 7: STANDARDIZE VARIABLES
# ============================================================================
cat("\n=== STEP 7: Standardizing variables ===\n")

continuous_vars_to_standardize <- c(
  "depth_m_mean", "centroid_dist_to_pass_m", "offshore_ratio_centroid",
  "depth_m_sd", "min_dist_to_crest_m", "centroid_dist_to_crest_m",
  "min_dist_to_shore_m", "centroid_dist_to_shore_m", "min_dist_to_pass_m",
  "min_dist_to_deep_m", "centroid_dist_to_deep_m", "min_dist_to_mpa_m",
  "centroid_dist_to_mpa_m", "area_MPA_m2", "perc_MPA",
  "allFish_Biomass", "allFish_Density", "targeted_Biomass",
  "total_target_density_m2", "total_herb_biomass_m2", "total_herb_density_m2",
  "area_fish_m2", "pct_area_covered",
  "HardStd", "vrm_mean", "maxRel_m",
  "CoralStd", "AlgaeStd", "coral_algae_ratio",
  "Sand", "SOFT_RUBB", "SoftSub"
)

vars_to_standardize <- intersect(continuous_vars_to_standardize, names(sub_allDat))

standardized.sub_allDat <- sub_allDat %>%
  mutate(across(any_of(vars_to_standardize), standard_fun))

cat("✓ Variables standardized\n")
cat("  Found and standardized", length(vars_to_standardize), "continuous variables\n")

# ============================================================================
# STEP 7.1: TARGETED FISH BIOMASS (ADJUSTED SPECIES LIST)
# ============================================================================
# Rebuilds targeted biomass/density per grid cell under the ethnographically adjusted
# species list, then standardizes it over the same cells as the other predictors.
# The fish predictor used in the models is targeted_Biomass_adjusted.
cat("\n=== STEP 7.1: Targeted fish biomass (adjusted species list) ===\n")

frozen_in <- file.path("restricted", "2_data", "frozen_grid_inputs")
frozen_fish <- file.path("restricted", "2_data", "frozen_fish_by_grid")

# Species codes (match ULTIMATE_fish_count_processing.R)
make_species_code <- function(Species, genus, species) {
  special <- c(
    "Acanthurus nigricauda" = "acncauda",
    "Acanthurus nigrofuscus" = "acnfuscus",
    "Acanthurus nigros" = "acnigros",
    "Acanthurus nigricans" = "acncans",
    "Carcharhinus melanopterus" = "blacktip",
    "Caranx melampygus" = "carmel",
    "Mullet blue" = "mug",
    "Soldier" = "soldier",
    "Squirrel" = "squir",
    "Unknown Jack" = "car",
    "Unknown Parrot" = "scar",
    "NO FISH" = "nofish",
    "NO DATA" = "nodata",
    "NO COUNT" = "nocount",
    "NOT COUNTED" = "notcnt",
    "COTS" = "cots",
    "Stingray" = "sting",
    "Turtle" = "turtle"
  )
  out <- rep(NA_character_, length(Species))
  hit <- Species %in% names(special)
  out[hit] <- unname(special[Species[hit]])
  for (i in which(!hit)) {
    g <- as.character(genus[i]); s <- as.character(species[i]); sp <- as.character(Species[i])
    g_ok <- !is.na(g) && nzchar(g)
    s_ok <- !is.na(s) && nzchar(s)
    if (g_ok && s_ok) {
      out[i] <- tolower(paste0(substr(g, 1, 2), substr(s, 1, 3)))
    } else if (g_ok && !s_ok) {
      # Empty species string → first 2 letters of genus (matches ep/ky/le columns)
      out[i] <- tolower(substr(g, 1, 2))
    } else if (!g_ok && s_ok) {
      out[i] <- tolower(paste0("sp", substr(s, 1, 3)))
    } else {
      out[i] <- tolower(gsub(" ", "", substr(sp, 1, 6)))
    }
  }
  out
}

extract_species_from_notes <- function(notes) {
  if (is.na(notes) || !nzchar(notes)) return(character(0))
  if (!grepl("Species included:", notes, fixed = TRUE)) return(character(0))
  s <- sub(".*Species included:[[:space:]]*", "", notes)
  hits <- regmatches(s, gregexpr("\\([^\\)]*\\)", s))[[1]]
  if (length(hits) == 0) return(character(0))
  items <- trimws(unlist(strsplit(gsub("^\\(|\\)$", "", hits), ",", fixed = TRUE)))
  unique(items[!is.na(items) & nzchar(items)])
}

# Adjusted targeted list (ethnographic knowledge of which taxa are speared)
# Yes / "Rarely, but Yes" variants → targeted; No / Np / barely → not targeted
adjusted_raw <- read.table(text = "
Taxonomy\tTargeted_raw
Acanthurus blochii\tYes
Acanthurus guttatus\tNo
Acanthurus lineatus\tYes
Acanthurus nigricans\tNo
Acanthurus nigricauda\tYes
Acanthurus nigrofuscus\tNo
Acanthurus nigros\tNo
Acanthurus olivaceus\tYes
Acanthurus pyroferus\tNo
Acanthurus thompsoni\tNo
Acanthurus triostegus\tNo
Ctenochaetus flavicauda\tNo
Ctenochaetus striatus\tYes
Naso lituratus\tYes
Naso unicornis\tYes
Zebrasoma scopas\tNo
Zebrasoma veliferum\tNo
Balistoides viridescens\tYes
Pseudobalistes flavimarginatus\tYes
Tylosurus crocodilus\tYes
Caranx melampygus\tYes
Carcharhinus melanopterus\tNo
Triaenodon obesus\tNo
Diodon hystrix\tYes
Myripristinae\tYes
Holocentrinae\tYes
Kuhlia mugil\tYes
Kyphosus ocyurus\tYes
Kyphosus sp.\tYes
Cheilinus undulatus\tYes
Lethrinus olivaceus\tYes
Lethrinus sp.\tYes
Lethrinus xanthochilus\tYes
Monotaxis grandoculis\tYes
Lutjanus bohar\tYes
Lutjanus fulvus\tYes
Lutjanus gibbus\tYes
Lutjanus kasmira\tYes
Lutjanus monostigma\tYes
Mulloidichthys flavolineatus\tYes
Mulloidichthys vanicolensis\tYes
Parupeneus barberinus\tYes
Parupeneus ciliatus\tYes
Parupeneus cyclostomus\tYes
Parupeneus insularis\tYes
Parupeneus multifasciatus\tYes
Aetobatus narinari\tNo
Lactoria cornuta\tNo
Calotomus carolinus\tYes
Chlorurus frontalis\tYes
Chlorurus microrhinos\tYes
Chlorurus sordidus\tYes
Hipposcarus longiceps\tYes
Leptoscarus vaigiensis\tYes
Scarus altipinnis\tYes
Scarus forsteni\tYes
Scarus frenatus\tYes
Scarus globiceps\tYes
Scarus niger\tYes
Scarus oviceps\tYes
Scarus psittacus\tYes
Scarus rubroviolaceus\tYes
Scarus schlegeli\tYes
Cephalopholis argus\tYes
Epinephelus sp.\tYes
Siganus argenteus\tYes
Siganus spinus\tYes
Sphyraena barracuda\tYes
Arothron hispidus\tYes
Arothron meleagris\tNo
", header = TRUE, sep = "\t", quote = "")

parse_targeted <- function(x) {
  x_l <- tolower(trimws(as.character(x)))
  if (x_l %in% c("yes")) return(TRUE)
  if (grepl("^rarely,?\\s*but\\s*yes$", x_l)) return(TRUE)
  if (x_l %in% c("no", "np", "barely")) return(FALSE)
  stop("Unrecognized Targeted value: ", x)
}
adjusted_raw$Targeted_adjusted <- vapply(adjusted_raw$Targeted_raw, parse_targeted, logical(1))

# Map adjusted-list group names → survey Species names used in Table S1
list_to_survey <- c("Myripristinae" = "Soldier", "Holocentrinae" = "Squirrel")
adjusted_raw$Survey_Taxonomy <- ifelse(adjusted_raw$Taxonomy %in% names(list_to_survey),
                                       unname(list_to_survey[adjusted_raw$Taxonomy]),
                                       adjusted_raw$Taxonomy)

# Survey taxa and the baseline (roadside-catch) targeted set
d18 <- read.csv(file.path(frozen_in, "2018/5_fish_processed/2018_raw_fish_counts_processed.csv"),
                check.names = FALSE)
d19 <- read.csv(file.path(frozen_in, "2019/5_fish_processed/2019_raw_fish_counts_processed.csv"),
                check.names = FALSE)
taxa <- unique(rbind(d18[, c("Species", "family", "genus", "species")],
                     d19[, c("Species", "family", "genus", "species")]))
taxa <- taxa[!is.na(taxa$Species) & !(taxa$Species %in% c("", "NO FISH")), ]
taxa$code <- make_species_code(taxa$Species, taxa$genus, taxa$species)

meta18 <- read.csv(file.path(frozen_in, "2018/5_fish_processed/2018_fish_counts_metrics_by_minute_metadata.csv"),
                   check.names = FALSE)
meta19 <- read.csv(file.path(frozen_in, "2019/5_fish_processed/2019_fish_counts_metrics_by_minute_metadata.csv"),
                   check.names = FALSE)
baseline_targeted <- unique(c(
  extract_species_from_notes(meta18$notes[meta18$column_name == "target_biomass_[TYPE]"]),
  extract_species_from_notes(meta19$notes[meta19$column_name == "target_biomass_[TYPE]"])
))
taxa$Targeted_baseline <- taxa$Species %in% baseline_targeted

# Apply the adjusted list; taxa absent from the list keep baseline status
taxa$Targeted_adjusted <- taxa$Targeted_baseline
in_list <- adjusted_raw[adjusted_raw$Survey_Taxonomy %in% taxa$Species, ]
taxa$Targeted_adjusted[match(in_list$Survey_Taxonomy, taxa$Species)] <- in_list$Targeted_adjusted
write.csv(taxa[order(taxa$family, taxa$Species), ],
          file.path(data_dir, "taxon_targeted_status.csv"), row.names = FALSE)
cat("  Targeted taxa: baseline", sum(taxa$Targeted_baseline), "| adjusted", sum(taxa$Targeted_adjusted), "\n")

# Grid-cell metrics from the frozen per-species columns (linearity of means)
sum_species_metric <- function(fish_df, codes, prefix) {
  cols <- intersect(paste0(prefix, codes), names(fish_df))
  if (length(cols) == 0) return(rep(NA_real_, nrow(fish_df)))
  rowSums(fish_df[, cols, drop = FALSE], na.rm = TRUE)
}
fish <- read.csv(file.path(frozen_fish, grid_size, paste0("fishDat_grids_byYear_", grid_size, ".csv")),
                 check.names = FALSE)
fish <- fish[fish$Year %in% c(2018, 2019), ]

# Check: the baseline codes reproduce the stored baseline totals
recon_base <- sum_species_metric(fish, taxa$code[taxa$Targeted_baseline], "species_biomass_m2_")
ok <- !is.na(fish$total_target_biomass_m2)
cat(sprintf("  Baseline reconstruction max abs diff: %.3g\n",
            max(abs(recon_base[ok] - fish$total_target_biomass_m2[ok]))))

adjusted_codes <- taxa$code[taxa$Targeted_adjusted]
fish$biomass_adjusted <- sum_species_metric(fish, adjusted_codes, "species_biomass_m2_")
fish$density_adjusted <- sum_species_metric(fish, adjusted_codes, "species_density_m2_")

# Mean across years, as in STEP 4
adjusted_by_grid <- fish %>%
  group_by(ID = grid_ID) %>%
  dplyr::summarize(
    targeted_Biomass_adjusted_raw = mean(biomass_adjusted, na.rm = TRUE),
    total_target_density_m2_adjusted_raw = mean(density_adjusted, na.rm = TRUE),
    .groups = "drop"
  )

standardized.sub_allDat <- standardized.sub_allDat %>%
  left_join(adjusted_by_grid, by = "ID") %>%
  mutate(targeted_Biomass_adjusted = standard_fun(targeted_Biomass_adjusted_raw),
         total_target_density_m2_adjusted = standard_fun(total_target_density_m2_adjusted_raw))
if (anyNA(standardized.sub_allDat$targeted_Biomass_adjusted_raw)) {
  warning(sum(is.na(standardized.sub_allDat$targeted_Biomass_adjusted_raw)),
          " grid cells missing adjusted targeted biomass")
}
cat("✓ Added targeted_Biomass_adjusted and total_target_density_m2_adjusted\n")

# ============================================================================
# STEP 8: CONVERT COORDINATES TO METERS
# ============================================================================
cat("\n=== STEP 8: Converting coordinates to meters ===\n")

if(!all(c("longitude", "latitude") %in% names(standardized.sub_allDat))) {
  stop("ERROR: longitude and/or latitude columns not found")
}

sf_data <- st_as_sf(standardized.sub_allDat, 
                    coords = c("longitude", "latitude"), 
                    crs = 4326)

utm_crs <- 32706
utm_dataset <- st_transform(sf_data, crs = utm_crs)

standardized.sub_allDat$m_longitude <- st_coordinates(utm_dataset)[,1]
standardized.sub_allDat$m_latitude <- st_coordinates(utm_dataset)[,2]

cat("✓ Coordinates converted to meters\n")

# ============================================================================
# STEP 9: CALCULATE PERCENTAGE PRESENCE BY LAGOON (DIAGNOSTIC OUTPUT)
# ============================================================================
cat("\n=== STEP 9: Calculating percentage presence by lagoon (diagnostic output) ===\n")

if(!"fishing_PA_spear_combined" %in% names(standardized.sub_allDat)) {
  stop("ERROR: fishing_PA_spear_combined not found")
}

# Calculate presence/absence summary by lagoon (for diagnostic purposes)
sumTable <- standardized.sub_allDat %>%
  group_by(Label) %>%
  dplyr::summarize(presence = sum(fishing_PA_spear_combined, na.rm = TRUE), .groups = "drop")

sumTable2 <- standardized.sub_allDat %>%
  filter(fishing_PA_spear_combined == 0) %>%
  group_by(Label) %>%
  dplyr::summarize(absence = n(), .groups = "drop")

sumTable3 <- dplyr::full_join(sumTable, sumTable2, by = "Label")

sumTable <- standardized.sub_allDat %>%
  group_by(Label) %>%
  dplyr::summarize(nGrids = n(), .groups = "drop") %>%
  left_join(sumTable3, by = "Label") %>%
  mutate(
    presence = ifelse(is.na(presence), 0, presence),
    absence = ifelse(is.na(absence), 0, absence),
    perc_presence = round((presence / nGrids * 100), 2)
  )

cat("✓ Percentage presence calculated (diagnostic output):\n")
print(sumTable %>% arrange(desc(perc_presence)))

# ============================================================================
# STEP 10: PREPARE BINOMIAL AND GAMMA DATASETS
# ============================================================================
cat("\n=== STEP 10: Preparing datasets for models ===\n")

# Binomial dataset (all lagoons, all grids)
binomial_df <- standardized.sub_allDat

# Gamma dataset (only grids with fishing presence)
gamma_df <- standardized.sub_allDat %>%
  filter(fishing_PA_spear_combined == 1)

cat("\n✓ Binomial dataset prepared\n")
cat("  Subregions included:", paste(sort(unique(binomial_df$Label)), collapse = ", "), "\n")
cat("  Number of grid cells:", nrow(binomial_df), "\n")
cat("  Presence:", sum(binomial_df$fishing_PA_spear_combined, na.rm = TRUE), "\n")
cat("  Absence:", sum(binomial_df$fishing_PA_spear_combined == 0, na.rm = TRUE), "\n")
cat("  Percentage with fishing:", round(mean(binomial_df$fishing_PA_spear_combined, na.rm = TRUE) * 100, 1), "%\n")

# Check for missing values in response variable (spear_combined_Density) and predictors
cat("\n  Checking for missing values in gamma model response variable (spear_combined_Density)...\n")
missing_response <- sum(is.na(gamma_df$spear_combined_Density))
if(missing_response > 0) {
  cat("  ⚠ WARNING: Missing values found in response variable (spear_combined_Density):", missing_response, "\n")
  cat("    This should not happen for presence grids. Removing these rows...\n")
  gamma_df <- gamma_df %>%
    filter(!is.na(spear_combined_Density))
  cat("    After removing missing response:", nrow(gamma_df), "rows remaining\n")
} else {
  cat("  ✓ No missing values in response variable (spear_combined_Density)\n")
}

# Check for missing values in predictors that will be used in gamma models
gamma_predictors <- c("centroid_dist_to_pass_m", "offshore_ratio_centroid", "mpa", 
                      "depth_m_mean", "Sand", "SOFT_RUBB", "vrm_mean", "maxRel_m", 
                      "CoralStd", "AlgaeStd", "targeted_Biomass_adjusted")
available_gamma_predictors <- gamma_predictors[gamma_predictors %in% names(gamma_df)]

cat("\n  Checking for missing values in gamma model predictors...\n")
missing_in_gamma <- sapply(available_gamma_predictors, function(p) {
  sum(is.na(gamma_df[[p]]))
})
if(any(missing_in_gamma > 0)) {
  cat("  ⚠ Missing values found in gamma predictors:\n")
  for(p in names(missing_in_gamma[missing_in_gamma > 0])) {
    cat("    ", p, ":", missing_in_gamma[p], "missing values\n")
  }
  n_before_complete <- nrow(gamma_df)
  gamma_df <- gamma_df %>%
    filter(complete.cases(across(all_of(available_gamma_predictors))))
  cat("  ✓ Removed rows with missing predictors:", n_before_complete - nrow(gamma_df), 
      "rows removed,", nrow(gamma_df), "rows remaining\n")
} else {
  cat("  ✓ No missing values in gamma model predictors\n")
}

cat("\n✓ Gamma dataset prepared\n")
cat("  Subregions included:", paste(sort(unique(gamma_df$Label)), collapse = ", "), "\n")
cat("  Number of grid cells with fishing:", nrow(gamma_df), "\n")

# ============================================================================
# SAVE PREPARED DATA
# ============================================================================
cat("\n=== SAVING PREPARED DATA ===\n")

# Save datasets
saveRDS(binomial_df, file.path(data_dir, "binomial_df.rds"))
saveRDS(gamma_df, file.path(data_dir, "gamma_df.rds"))
saveRDS(standardized.sub_allDat, file.path(data_dir, "standardized_sub_allDat.rds"))

# Save metadata
metadata <- list(
  grid_size = grid_size,
  n_lagoons_binomial = length(unique(binomial_df$Label)),
  n_grids_binomial = nrow(binomial_df),
  n_lagoons_gamma = length(unique(gamma_df$Label)),
  n_grids_gamma = nrow(gamma_df),
  timestamp = Sys.time()
)
saveRDS(metadata, file.path(data_dir, "data_prep_metadata.rds"))

cat("✓ Prepared data saved to:", output_base_dir, "\n")
cat("  - binomial_df.rds: Dataset for binomial models\n")
cat("  - gamma_df.rds: Dataset for gamma models\n")
cat("  - standardized_sub_allDat.rds: Full standardized dataset\n")
cat("  - data_prep_metadata.rds: Metadata about data preparation\n")
cat("  - comprehensive_lagoon_summary.csv: Lagoon summary table (saved in STEP 5)\n")

cat("\n✓ DATA PREPARATION COMPLETE\n")
