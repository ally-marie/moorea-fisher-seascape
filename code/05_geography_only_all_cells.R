#!/usr/bin/env Rscript
# Does "fishing occurrence increases with distance from passes" hold when the
# geography-only occurrence model is fit to all lagoon cells, not only cells with ecological data?
# Each option is one column of Table S9:
#   Rscript code/05_geography_only_all_cells.R surveyed              # reduced occurrence dataset (752 cells), exponential
#   Rscript code/05_geography_only_all_cells.R all_cells             # all 12,850 lagoon cells, no spatial structure
#   Rscript code/05_geography_only_all_cells.R all_cells_subsample 1 # stratified ~1,500-cell subsample, exponential;
#                                                                    # run with seeds 1, 2, 3
# Writes output/model_fits/geo_<model>[_seed].csv (coefficients + fit info).

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(dplyr)
  library(glmmTMB)
  library(MuMIn)
})

args <- commandArgs(trailingOnly = TRUE)
model <- args[1]
seed <- if (length(args) > 1) as.integer(args[2]) else NA_integer_

out_dir <- "output/model_fits"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

standard_fun <- function(x) (x - mean(x, na.rm = TRUE)) / (2 * sd(x, na.rm = TRUE))
geo <- c("centroid_dist_to_pass_m", "offshore_ratio_centroid", "depth_m_mean", "vrm_mean", "maxRel_m")
rhs <- paste(c(geo[1:2], "as.factor(mpa)", geo[3:5]), collapse = " + ")

all_cells <- function() read.csv("data/grid_cells_lagoon_50m.csv")

# Surveyed cells come from the public data. Its predictors are already standardized, which
# does not matter here: they are re-standardized within each dataset below.
surveyed_cells <- function() {
  b <- read.csv("data/grid_cells_surveyed_50m.csv")
  hi <- b %>% group_by(Label) %>%
    summarise(p = 100 * mean(fishing_PA_spear_combined == 1), .groups = "drop") %>%
    filter(p > 90) %>% pull(Label)
  b %>%
    filter(!Label %in% hi) %>%
    arrange(ID) %>%
    mutate(fishing_PA_spear_combined = as.integer(fishing_PA_spear_combined)) %>%
    select(ID, Label, longitude, latitude, fishing_PA_spear_combined, mpa, all_of(geo))
}

df <- switch(model,
  surveyed = surveyed_cells(),
  all_cells = all_cells(),
  all_cells_subsample = {
    set.seed(seed)
    all_cells() %>% group_by(Label) %>% slice_sample(prop = 1500 / 12850) %>% ungroup()
  },
  stop("unknown model ", model))

df <- df %>% mutate(across(all_of(geo), standard_fun))
spatial <- model %in% c("surveyed", "all_cells_subsample")
df$pos3 <- glmmTMB::numFactor(df$longitude, df$latitude)
df$group <- factor(rep(1, nrow(df)))
re_part <- if (spatial) "(1|Label) + exp(pos3 + 0 | group)" else "(1|Label)"
fml <- as.formula(paste("fishing_PA_spear_combined ~", rhs, "+", re_part))

tag <- paste0("geo_", model, if (!is.na(seed)) paste0("_", seed) else "")
cat("Fitting", tag, "n =", nrow(df), "presence =", round(mean(df$fishing_PA_spear_combined) * 100, 1), "%\n")
t0 <- Sys.time()
warns <- character(0)
m <- withCallingHandlers(
  tryCatch(glmmTMB(fml, family = binomial(), data = df),
           error = function(e) { cat("FAILED:", conditionMessage(e), "\n"); NULL }),
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
if (is.null(m)) quit(save = "no", status = 1)

co <- as.data.frame(summary(m)$coefficients$cond)
names(co) <- c("Estimate", "Std_Error", "z_value", "p_value")
co$Predictor <- rownames(co)
co$OR <- exp(co$Estimate)
co$model <- tag
co$n <- nrow(df)
co$AICc <- MuMIn::AICc(m)
co$pdHess <- m$sdr$pdHess
co$warnings <- paste(unique(warns), collapse = " | ")
co$minutes <- mins
write.csv(co, file.path(out_dir, paste0(tag, ".csv")), row.names = FALSE)
print(co[, c("Predictor", "Estimate", "Std_Error", "p_value", "OR")], digits = 3)
cat("pdHess:", m$sdr$pdHess, " minutes:", round(mins, 2), "\n")
