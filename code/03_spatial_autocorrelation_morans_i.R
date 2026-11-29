# ============================================================================
# STANDALONE SCRIPT: Calculate Moran's I for Both Binomial and Gamma Models
# ============================================================================
# Purpose: Calculate Moran's I on residuals from null models for both:
#          - Binomial model (full dataset, n=1201)
#          - Gamma model (presence-only dataset, n=946)
#          This justifies including spatial structures in both models
# ============================================================================

rm(list=ls())
graphics.off()

# Load libraries
library(tidyverse)
library(glmmTMB)
library(ape)

# ============================================================================
# LOAD DATA
# ============================================================================
binomial_df <- read.csv("data/grid_cells_surveyed_50m.csv")
gamma_df <- read.csv("data/grid_cells_fished_50m.csv")

cat("✓ Data loaded\n")
cat("  Binomial dataset:\n")
cat("    Lagoons:", length(unique(binomial_df$Label)), "\n")
cat("    Grid cells:", nrow(binomial_df), "\n")
cat("    Presence:", sum(binomial_df$fishing_PA_spear_combined == 1, na.rm = TRUE), "\n")
cat("    Absence:", sum(binomial_df$fishing_PA_spear_combined == 0, na.rm = TRUE), "\n")
cat("    Has coordinates:", all(c("m_longitude", "m_latitude") %in% names(binomial_df)), "\n\n")

cat("  Gamma dataset:\n")
cat("    Lagoons:", length(unique(gamma_df$Label)), "\n")
cat("    Grid cells (presence only):", nrow(gamma_df), "\n")
cat("    Has coordinates:", all(c("m_longitude", "m_latitude") %in% names(gamma_df)), "\n")

# Check if gamma_df has coordinates - if not, they should be there from data prep
if(!all(c("m_longitude", "m_latitude") %in% names(gamma_df))) {
  cat("  ⚠ WARNING: gamma_df missing coordinate columns!\n")
  cat("    Checking if longitude/latitude exist...\n")
  if(all(c("longitude", "latitude") %in% names(gamma_df))) {
    cat("    Found longitude/latitude - these should be converted to m_longitude/m_latitude in data prep\n")
    cat("    For now, skipping gamma Moran's I calculation\n")
  } else {
    stop("ERROR: gamma_df has no coordinate columns")
  }
}
cat("\n")

# ============================================================================
# FUNCTION: Calculate Moran's I for a dataset
# ============================================================================
calculate_morans_i <- function(data, response_var, model_name) {
  cat("\n=== ", model_name, " ===\n", sep = "")
  cat("  Fitting null model (no spatial structure)...\n")
  
  # Determine family based on response variable
  if(response_var == "fishing_PA_spear_combined") {
    family <- binomial(link = "logit")
  } else if(response_var == "spear_combined_Density") {
    family <- Gamma(link = "log")
  } else {
    stop("Unknown response variable")
  }
  
  # Check for missing values in response, Label, and coordinates (needed for Moran's I)
  cat("  Checking for missing values...\n")
  missing_response <- sum(is.na(data[[response_var]]))
  missing_label <- sum(is.na(data$Label))
  has_coords <- all(c("m_longitude", "m_latitude") %in% names(data))
  missing_coords <- if(has_coords) {
    sum(is.na(data$m_longitude) | is.na(data$m_latitude))
  } else {
    0
  }
  
  if(missing_response > 0 || missing_coords > 0 || missing_label > 0) {
    cat("    Missing values found: response =", missing_response, 
        ", Label =", missing_label, ", coordinates =", missing_coords, "\n")
    cat("    Removing rows with missing values...\n")
    n_before <- nrow(data)
    
    # Filter for missing values
    if(has_coords) {
      data <- data %>%
        filter(!is.na(.data[[response_var]]) & 
               !is.na(Label) &
               !is.na(m_longitude) & !is.na(m_latitude))
    } else {
      data <- data %>%
        filter(!is.na(.data[[response_var]]) & !is.na(Label))
    }
    
    cat("    After filtering:", nrow(data), "observations remaining (removed", 
        n_before - nrow(data), "rows)\n")
  } else {
    cat("    ✓ No missing values found\n")
  }
  
  # Fit null model (use na.fail for binomial to match main script, na.omit for gamma)
  # Note: We've already filtered missing values above, so na.fail should work
  na_action <- if(response_var == "fishing_PA_spear_combined") na.fail else na.omit
  
  null_model <- tryCatch({
    glmmTMB::glmmTMB(as.formula(paste(response_var, "~ (1|Label)")),
                     family = family,
                     data = data,
                     na.action = na_action)
  }, error = function(e) {
    cat("    ✗ Failed to fit null model:", e$message, "\n")
    return(NULL)
  })
  
  if(is.null(null_model)) {
    cat("  ⚠ Cannot calculate Moran's I - null model did not converge\n")
    return(NULL)
  }
  
  cat("  ✓ Null model fitted\n")
  
  # Calculate residuals
  data$resids_diagnostic <- resid(null_model)
  
  # Check for coordinates
  if(!all(c("m_longitude", "m_latitude") %in% names(data))) {
    cat("  ⚠ Coordinates (m_longitude, m_latitude) not available\n")
    return(NULL)
  }
  
  # Calculate Moran's I by lagoon
  cat("\n  Calculating Moran's I by lagoon:\n")
  morans_results <- data.frame(
    Lagoon = character(),
    Moran_I = numeric(),
    p_value = numeric(),
    n_obs = numeric(),
    stringsAsFactors = FALSE
  )
  
  for(l in sort(unique(data$Label))) {
    lagoon <- data %>% filter(Label == l)
    if(nrow(lagoon) < 3) {
      cat("    Skipping", l, "- insufficient observations (n < 3)\n")
      next
    }
    
    # Get valid observations
    valid_idx <- !is.na(lagoon$resids_diagnostic) & 
                 !is.na(lagoon$m_longitude) & 
                 !is.na(lagoon$m_latitude)
    
    if(sum(valid_idx) < 3) {
      cat("    Skipping", l, "- insufficient valid observations\n")
      next
    }
    
    lagoon_valid <- lagoon[valid_idx, ]

    # If residuals have ~zero variance (e.g., complete separation / all same outcome),
    # Moran's I is not meaningful and may error. Record NA and continue.
    if(is.na(stats::var(lagoon_valid$resids_diagnostic)) || stats::var(lagoon_valid$resids_diagnostic) == 0) {
      cat("    ", l, ": Moran's I not defined (residual variance = 0) → recording NA\n", sep = "")
      morans_results <- rbind(morans_results,
                              data.frame(Lagoon = l,
                                         Moran_I = NA_real_,
                                         p_value = NA_real_,
                                         n_obs = nrow(lagoon_valid),
                                         stringsAsFactors = FALSE))
      next
    }
    
    # Calculate distance matrix
    dists <- as.matrix(dist(cbind(lagoon_valid$m_longitude, lagoon_valid$m_latitude)))
    
    # Check for zero distances
    if(any(dists == 0 & row(dists) != col(dists))) {
      lagoon_valid$m_longitude <- lagoon_valid$m_longitude + rnorm(nrow(lagoon_valid), 0, 1e-6)
      lagoon_valid$m_latitude <- lagoon_valid$m_latitude + rnorm(nrow(lagoon_valid), 0, 1e-6)
      dists <- as.matrix(dist(cbind(lagoon_valid$m_longitude, lagoon_valid$m_latitude)))
    }
    
    # Create inverse distance weights
    dists.inv <- 1 / dists
    diag(dists.inv) <- 0

    # Guard against non-finite weights
    if(any(!is.finite(dists.inv))) {
      cat("    ", l, ": Moran's I not defined (non-finite distance weights) → recording NA\n", sep = "")
      morans_results <- rbind(morans_results,
                              data.frame(Lagoon = l,
                                         Moran_I = NA_real_,
                                         p_value = NA_real_,
                                         n_obs = nrow(lagoon_valid),
                                         stringsAsFactors = FALSE))
      next
    }
    
    # Calculate Moran's I
    tryCatch({
      morans <- ape::Moran.I(lagoon_valid$resids_diagnostic, dists.inv)
      morans_results <- rbind(morans_results, 
                             data.frame(Lagoon = l,
                                       Moran_I = round(morans$observed, 4),
                                       p_value = round(morans$p.value, 4),
                                       n_obs = nrow(lagoon_valid),
                                       stringsAsFactors = FALSE))
      cat("    ", l, ": Moran's I =", round(morans$observed, 4), 
          ", p =", round(morans$p.value, 4), "\n")
    }, error = function(e) {
      cat("    Error calculating Moran's I for", l, ":", e$message, "→ recording NA\n")
      morans_results <<- rbind(morans_results,
                               data.frame(Lagoon = l,
                                          Moran_I = NA_real_,
                                          p_value = NA_real_,
                                          n_obs = nrow(lagoon_valid),
                                          stringsAsFactors = FALSE))
    })
  }
  
  if(nrow(morans_results) > 0) {
    cat("\n  Summary:\n")
    cat("    Total lagoons analyzed:", nrow(morans_results), "\n")
    cat("    Significant lagoons (p < 0.05):", sum(morans_results$p_value < 0.05), "out of", nrow(morans_results), "\n")
    sig_morans <- morans_results[morans_results$p_value < 0.05, ]
    if(nrow(sig_morans) > 0) {
      mean_moran <- mean(sig_morans$Moran_I)
      cat("    Mean Moran's I (significant lagoons):", round(mean_moran, 3), "\n")
      cat("    Range:", round(min(sig_morans$Moran_I), 3), "to", round(max(sig_morans$Moran_I), 3), "\n")
    }
    return(list(results = morans_results, mean = if(nrow(sig_morans) > 0) mean_moran else NA))
  } else {
    cat("  ⚠ No Moran's I results calculated\n")
    return(NULL)
  }
}

# ============================================================================
# CALCULATE MORAN'S I FOR BOTH MODELS
# ============================================================================

# Binomial model
binomial_morans <- calculate_morans_i(binomial_df, "fishing_PA_spear_combined", "BINOMIAL MODEL")

# Gamma model
gamma_morans <- calculate_morans_i(gamma_df, "spear_combined_Density", "GAMMA MODEL")

# ============================================================================
# SAVE RESULTS
# ============================================================================
output_dir <- file.path("output", "morans_i")
if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

if(!is.null(binomial_morans)) {
  write.csv(binomial_morans$results, 
            file.path(output_dir, "morans_i_binomial_by_lagoon.csv"), 
            row.names = FALSE)
  cat("\n✓ Binomial Moran's I saved to:", 
      file.path(output_dir, "morans_i_binomial_by_lagoon.csv"), "\n")
}

if(!is.null(gamma_morans)) {
  write.csv(gamma_morans$results, 
            file.path(output_dir, "morans_i_gamma_by_lagoon.csv"), 
            row.names = FALSE)
  cat("✓ Gamma Moran's I saved to:", 
      file.path(output_dir, "morans_i_gamma_by_lagoon.csv"), "\n")
}

# ============================================================================
# COMPARISON SUMMARY
# ============================================================================
cat("\n=== COMPARISON SUMMARY ===\n")
if(!is.null(binomial_morans) && !is.null(gamma_morans)) {
  cat("Binominal model:\n")
  cat("  Mean Moran's I:", round(binomial_morans$mean, 3), "\n")
  cat("  Significant lagoons:", sum(binomial_morans$results$p_value < 0.05), "/", nrow(binomial_morans$results), "\n")
  
  cat("\nGamma model:\n")
  cat("  Mean Moran's I:", round(gamma_morans$mean, 3), "\n")
  cat("  Significant lagoons:", sum(gamma_morans$results$p_value < 0.05), "/", nrow(gamma_morans$results), "\n")
  
  # Check if values are similar
  if(!is.na(binomial_morans$mean) && !is.na(gamma_morans$mean)) {
    diff <- abs(binomial_morans$mean - gamma_morans$mean)
    if(diff < 0.05) {
      cat("\n  Note: Moran's I values are very similar between models (difference =", 
          round(diff, 3), ")\n")
      cat("  → Can report single value for both models in methods\n")
    } else {
      cat("\n  Note: Moran's I values differ between models (difference =", 
          round(diff, 3), ")\n")
      cat("  → Should report separate values for binomial and gamma models\n")
    }
  }
}

cat("\n✓ All calculations complete\n")
