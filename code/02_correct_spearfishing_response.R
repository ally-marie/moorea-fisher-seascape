#!/usr/bin/env Rscript
# Apply the spear_inv_Density fix (11_create_combined_df_grids.R, 21 Oct 2026) to the model inputs.
# 1. Replace the ALL-year combined grid files (50x50, 100x100) with the regenerated ones, after
#    checking that spear_inv_Density is the only changed column. BY-year files are left alone.
# 2. Recompute the fishing response in every prepared model dataset (binomial/gamma RDS) exactly
#    as 01_prepare_model_data.R does, after confirming the old formula reproduces the stored columns.
#    Predictors are untouched; gamma rows are the fished subset of the binomial rows.
# Everything replaced is copied to a _backup_pre_spearinv_fix_20261021 folder first.

suppressPackageStartupMessages(library(dplyr))
repo <- "restricted"
tag <- "_backup_pre_spearinv_fix_20261021"

# ---- 1. combined grid files ---------------------------------------------------
cg <- file.path(repo, "2_data/2_grid_outputs/combined_by_grid")
for (gs in c("50x50", "100x100")) {
  cur <- file.path(cg, gs)
  new <- file.path(cg, "_regen_20261021", gs)
  csv <- paste0("parameters_ALLyear_grid_", gs, ".csv")
  a <- read.csv(file.path(cur, csv), check.names = FALSE)
  b <- read.csv(file.path(new, csv), check.names = FALSE)
  stopifnot(identical(names(a), names(b)), nrow(a) == nrow(b))
  changed <- names(a)[!mapply(function(x, y) isTRUE(all.equal(x, y)), a, b)]
  if (!identical(changed, "spear_inv_Density")) stop(gs, ": unexpected changed columns: ", paste(changed, collapse = ", "))
  bk <- file.path(cur, tag)
  dir.create(bk, showWarnings = FALSE)
  files <- list.files(new, pattern = paste0("^parameters_ALLyear_grid_", gs, "(\\.|_metadata)"))
  for (f in files) {
    if (file.exists(file.path(cur, f)) && !file.exists(file.path(bk, f))) file.copy(file.path(cur, f), file.path(bk, f), copy.date = TRUE)
    file.copy(file.path(new, f), file.path(cur, f), overwrite = TRUE)
  }
  cat(gs, ": replaced", length(files), "ALL-year files (backup in", bk, ")\n")
}

# ---- 2. prepared model datasets -----------------------------------------------
combine <- function(sd, sid) case_when(
  is.na(sd) & is.na(sid) ~ NA_real_,
  is.na(sd) ~ sid,
  is.na(sid) ~ sd,
  TRUE ~ sd + sid)

respond <- function(df, old = FALSE) {
  sd <- df$spear / df$area_m2
  sid <- if (old) (df$spear + df$spear_inv) / df$area_m2 else df$spear_inv / df$area_m2
  dens <- combine(sd, sid)
  list(spearDensity = sd, spear_inv_Density = sid, spear_combined_Density = dens,
       fishing_PA_spear_combined = ifelse(!is.na(dens) & dens > 0, 1, 0))
}

same <- function(x, y) isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = 1e-8))

fix_pair <- function(dir, bin_file, gam_file) {
  bp <- file.path(dir, bin_file); gp <- file.path(dir, gam_file)
  bin <- readRDS(bp); gam <- readRDS(gp)
  old <- respond(bin, old = TRUE)
  for (v in names(old)) if (v %in% names(bin) && !same(old[[v]], bin[[v]]))
    stop(bp, ": old formula does not reproduce ", v)
  shared <- intersect(setdiff(names(gam), names(old)), names(bin))
  m <- match(gam$ID, bin$ID)
  for (v in shared) if (!identical(gam[[v]], bin[[v]][m]) && !same(gam[[v]], bin[[v]][m]))
    stop(gp, ": gamma column ", v, " is not the binomial value")
  old_fished <- bin$ID[!is.na(old$spear_combined_Density)]
  dropped <- setdiff(old_fished, gam$ID)

  new <- respond(bin)
  for (v in names(new)) if (v %in% names(bin)) bin[[v]] <- new[[v]]
  keep <- !is.na(bin$spear_combined_Density) & !bin$ID %in% dropped
  gam_new <- bin[keep, names(gam)]

  bk <- file.path(dir, tag)
  dir.create(bk, showWarnings = FALSE)
  for (f in c(bin_file, gam_file)) if (!file.exists(file.path(bk, f))) file.copy(file.path(dir, f), file.path(bk, f), copy.date = TRUE)
  saveRDS(bin, bp); saveRDS(gam_new, gp)
  cat(sprintf("%s\n  binomial n=%d presence %d -> %d | gamma n %d -> %d (dropped for missing predictors: %d)\n",
              dir, nrow(bin), sum(old$fishing_PA_spear_combined), sum(bin$fishing_PA_spear_combined),
              nrow(gam), nrow(gam_new), length(dropped)))
}

for (gs in c("50x50", "100x100")) {
  d <- file.path("output/grid_fisher", gs, "data")
  if (file.exists(file.path(d, "binomial_df.rds"))) fix_pair(d, "binomial_df.rds", "gamma_df.rds")
}
