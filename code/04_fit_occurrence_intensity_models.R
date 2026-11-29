#!/usr/bin/env Rscript
# Fit every occurrence and intensity model with the adjusted targeted-fish biomass.
# One dataset x spatial structure per call so jobs can run in parallel:
#   Rscript code/04_fit_occurrence_intensity_models.R <dataset> <structure>
#   dataset   : occ_red50 | occ_full50 | int50 | occ_red100 | int100
#   structure : none | exp | mat | gau
# Writes coefficient CSVs and an AICc row to output/model_fits/.

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(dplyr)
  library(glmmTMB)
  library(MuMIn)
})

args <- commandArgs(trailingOnly = TRUE)
dataset <- args[1]
structure <- args[2]
# Optional Table S8 alternative: FISH_METRIC=<column> swaps the fish predictor.
fish_metric <- Sys.getenv("FISH_METRIC", unset = "")

data_dir <- "data"
out_dir <- "output/model_fits"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 50 m datasets are in data/; 100 m datasets are written by 01 and 02 to output/.
load_df <- function(kind, grid) {
  df <- if (grid == "50x50") {
    read.csv(file.path(data_dir, c(binomial = "grid_cells_surveyed_50m.csv",
                                   gamma = "grid_cells_fished_50m.csv")[[kind]]))
  } else {
    readRDS(file.path("output/grid_fisher", grid, "data", paste0(kind, "_df.rds")))
  }
  df$targeted_Biomass <- df$targeted_Biomass_adjusted
  if (nzchar(fish_metric)) df$targeted_Biomass <- df[[fish_metric]]
  df
}

reduce_occ <- function(df) {
  hi <- df %>%
    group_by(Label) %>%
    summarise(p = mean(fishing_PA_spear_combined == 1, na.rm = TRUE) * 100, .groups = "drop") %>%
    filter(p > 90) %>%
    pull(Label)
  df %>% filter(!Label %in% hi)
}

rhs <- paste(
  "centroid_dist_to_pass_m + offshore_ratio_centroid + as.factor(mpa) + depth_m_mean +",
  "Sand + SOFT_RUBB + vrm_mean + maxRel_m + CoralStd + AlgaeStd + targeted_Biomass"
)

is_occ <- startsWith(dataset, "occ")
grid <- if (grepl("100$", dataset)) "100x100" else "50x50"

df <- switch(
  dataset,
  occ_red50 = reduce_occ(load_df("binomial", "50x50")),
  occ_full50 = load_df("binomial", "50x50"),
  int50 = load_df("gamma", "50x50"),
  # 100 m uses the 50 m reduced subregions so both resolutions compare the same subregions.
  occ_red100 = load_df("binomial", "100x100") %>%
    filter(Label %in% unique(reduce_occ(load_df("binomial", "50x50"))$Label)),
  int100 = load_df("gamma", "100x100"),
  stop("unknown dataset ", dataset)
)

if (!is_occ) {
  preds <- c("centroid_dist_to_pass_m", "offshore_ratio_centroid", "mpa", "depth_m_mean", "Sand",
             "SOFT_RUBB", "vrm_mean", "maxRel_m", "CoralStd", "AlgaeStd", "targeted_Biomass")
  df <- df %>% filter(complete.cases(across(all_of(preds))))
}
df$pos3 <- glmmTMB::numFactor(df$longitude, df$latitude)
df$group <- factor(rep(1, nrow(df)))

response <- if (is_occ) "fishing_PA_spear_combined" else "spear_combined_Density"
re_part <- if (structure == "none") "(1|Label)" else paste0("(1|Label) + ", structure, "(pos3 + 0 | group)")
fml <- as.formula(paste(response, "~", rhs, "+", re_part))
fam <- if (is_occ) binomial(link = "logit") else Gamma(link = "log")

tag <- paste0(dataset, "_", structure,
              if (nzchar(fish_metric)) paste0("_fish_", fish_metric) else "")
cat("Fitting", tag, "n =", nrow(df), "\n")
t0 <- Sys.time()
warns <- character(0)
m <- withCallingHandlers(
  tryCatch(
    glmmTMB(fml, family = fam, data = df, na.action = if (is_occ) na.fail else na.omit),
    error = function(e) {
      cat("FAILED:", conditionMessage(e), "\n")
      NULL
    }
  ),
  warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

if (is.null(m)) {
  write.csv(data.frame(dataset = dataset, structure = structure, n = nrow(df), AICc = NA, LogLik = NA,
                       re_sd = NA, pdHess = NA, warnings = paste(warns, collapse = " | "), minutes = elapsed),
            file.path(out_dir, paste0("fit_", tag, ".csv")), row.names = FALSE)
  quit(save = "no", status = 0)
}

co <- as.data.frame(summary(m)$coefficients$cond)
co$Predictor <- rownames(co)
names(co) <- c("Estimate", "Std_Error", "z_value", "p_value", "Predictor")
co <- co[, c("Predictor", "Estimate", "Std_Error", "z_value", "p_value")]
lo <- exp(co$Estimate - 1.96 * co$Std_Error)
hi <- exp(co$Estimate + 1.96 * co$Std_Error)
if (is_occ) {
  co$OR <- exp(co$Estimate); co$OR_lower <- lo; co$OR_upper <- hi
} else {
  co$Rate_Ratio <- exp(co$Estimate); co$RR_lower <- lo; co$RR_upper <- hi
}
co$Significant <- ifelse(co$p_value < 0.05, "Yes", "No")
write.csv(co, file.path(out_dir, paste0("coefs_", tag, ".csv")), row.names = FALSE)

vc <- tryCatch(VarCorr(m)$cond, error = function(e) NULL)
re_sd <- if (!is.null(vc) && "Label" %in% names(vc)) attr(vc$Label, "stddev")[1] else NA_real_
write.csv(data.frame(
  dataset = dataset, structure = structure, n = nrow(df),
  n_presence = if (is_occ) sum(df$fishing_PA_spear_combined == 1) else NA,
  AICc = as.numeric(AICc(m)), LogLik = as.numeric(logLik(m)), re_sd = as.numeric(re_sd),
  pdHess = isTRUE(m$sdr$pdHess), warnings = paste(unique(warns), collapse = " | "), minutes = elapsed
), file.path(out_dir, paste0("fit_", tag, ".csv")), row.names = FALSE)
cat("Done", tag, "AICc =", round(AICc(m), 2), "pdHess =", isTRUE(m$sdr$pdHess),
    "minutes =", round(elapsed, 1), "\n")
