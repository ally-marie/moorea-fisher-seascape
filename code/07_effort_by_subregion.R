#!/usr/bin/env Rscript
# Table S2 effort columns from the grid cells used in the models (cells with ecological data),
# using the corrected spearfishing time (spear + spear_inv, stored in seconds).
#   Spearfishing minutes              = sum(spear + spear_inv) / 60
#   Avg minutes fished per fished grid = that / number of fished cells
#   % grid cells with spearfishing     = fished cells / cells
#   Avg fishers per grid               = mean distinct spearfishers per fished cell, counting only
#                                        outings (Events) that include spearfishing segments
# Writes output/effort_summaries/effort_by_subregion.csv.

suppressPackageStartupMessages(library(dplyr))

root <- "restricted"
fdir <- file.path(root, "2_data/5_fishing_data")
out_dir <- "output/effort_summaries"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rec <- read.csv(file.path(fdir, "Recorded_outings_2023-02-01_104436.csv"))
lines <- sf::st_drop_geometry(sf::st_read(file.path(fdir, "polylines/Polylines_agg_2023-02-01_104436.shp"), quiet = TRUE))
spear_tracks <- unique(lines$track_d[lines$gear %in% c("spear", "spear & inv")])
fisher_of <- setNames(rec$Inf_ID, rec$track_id)

g <- read.csv(file.path(root, "2_data/2_grid_outputs/combined_by_grid/50x50/parameters_ALLyear_grid_50x50.csv"))
b <- read.csv("data/grid_cells_surveyed_50m.csv")
x <- g[b$ID, ]
stopifnot(isTRUE(all.equal(x$area_m2, b$area_m2)))
x$Label <- b$Label
x$sec <- rowSums(cbind(x$spear, x$spear_inv), na.rm = TRUE)
stopifnot(identical(as.integer(x$sec > 0), as.integer(b$fishing_PA_spear_combined)))

spear_fishers <- function(ev) {
  e <- unlist(strsplit(ev[!is.na(ev) & ev != ""], "x", fixed = TRUE))
  e <- e[e %in% spear_tracks]
  unique(ifelse(e %in% names(fisher_of), fisher_of[e], sub("_[^_]+$", "", e)))
}
x$n_spear_fishers <- vapply(x$Events, function(ev) length(spear_fishers(ev)), integer(1))
stopifnot(all(x$n_spear_fishers[x$sec > 0] > 0))

summ <- function(d) d %>% summarise(
  cells = n(), spear_minutes = sum(sec) / 60, fished = sum(sec > 0),
  avg_min_per_fished = sum(sec) / 60 / sum(sec > 0), pct_fished = 100 * mean(sec > 0),
  avg_fishers_per_fished = mean(n_spear_fishers[sec > 0]),
  participating_fishers = length(unique(unlist(lapply(Events[sec > 0], spear_fishers)))))
ord <- c("Maharepa", "Tiaia", "Teavaro", "Patae", "Haumi", "Maatea", "Vaianae", "Varari", "Pihaena")
out <- bind_rows(x %>% group_by(Label) %>% summ() %>% slice(match(ord, Label)),
                 x %>% summ() %>% mutate(Label = "All subregions (overall)"))
print(as.data.frame(out), digits = 4)
write.csv(out, file.path(out_dir, "effort_by_subregion.csv"), row.names = FALSE)
