#!/usr/bin/env Rscript
# Reconcile the participant / outing / hours numbers quoted in Methods 2.2 and Table S2 against the
# raw tracks and the 50 m grid, step by step through the filters.
# Writes output/effort_summaries/participant_effort_reconciliation.csv.

suppressPackageStartupMessages(library(dplyr))

root <- "restricted"
fdir <- file.path(root, "2_data/5_fishing_data")
out_dir <- "output/effort_summaries"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rec <- read.csv(file.path(fdir, "Recorded_outings_2023-02-01_104436.csv"))
lines <- sf::st_drop_geometry(sf::st_read(file.path(fdir, "polylines/Polylines_agg_2023-02-01_104436.shp"), quiet = TRUE))
pts <- sf::st_drop_geometry(sf::st_read(file.path(fdir, "points/waypoints_agg_2023-02-01_104436.shp"), quiet = TRUE))

rows <- list()
add <- function(step, fishers, outings, hours = NA) {
  rows[[length(rows) + 1]] <<- data.frame(step, fishers, outings, hours)
}

add("All recorded outings (any method)", n_distinct(rec$Inf_ID), n_distinct(rec$track_id))
cat("Outing dates:", as.character(range(as.Date(rec$newDate), na.rm = TRUE)), "\n")
cat("Collection methods:\n"); print(table(rec$GPS_data_coll_method, useNA = "ifany"))
gps <- rec %>% filter(GPS_data_coll_method %in% c("GPS", "GPS_Mix"))
add("GPS-recorded outings (GPS or GPS_Mix)", n_distinct(gps$Inf_ID), n_distinct(gps$track_id))

keep <- lines %>%
  filter(track_d %in% gps$track_id, is.na(drwnSgL), gear != "pellagic")
p <- pts %>%
  group_by(track_d) %>%
  mutate(time = as.POSIXct(time, format = "%Y-%m-%d %H:%M:%S"),
         dt = as.numeric(lead(time) - time, units = "secs")) %>%
  ungroup() %>%
  filter(id_poly %in% keep$id_poly, !is.na(dt), dt >= 0)
add("GPS fishing segments, any gear (pipeline filters)", n_distinct(p$inf_id), n_distinct(p$track_d), sum(p$dt) / 3600)
ps <- p %>% filter(gear %in% c("spear", "spear & inv"))
add("  ... spearfishing only (spear, spear & inv)", n_distinct(ps$inf_id), n_distinct(ps$track_d), sum(ps$dt) / 3600)

ids_in_rec <- unique(rec$Inf_ID)
extra <- setdiff(unique(ps$inf_id), ids_in_rec)
if (length(extra)) cat("Waypoint fisher IDs not in outings table:", extra, "\n")
map <- rec %>% distinct(track_id, Inf_ID)
chk <- ps %>% distinct(track_d, inf_id) %>% left_join(map, by = c("track_d" = "track_id")) %>% filter(inf_id != Inf_ID)
if (nrow(chk)) { cat("Tracks whose waypoint fisher ID differs from outings table:\n"); print(chk) }

g <- read.csv(file.path(root, "2_data/2_grid_outputs/combined_by_grid/50x50/parameters_ALLyear_grid_50x50.csv"))
split_ids <- function(x) unique(unlist(strsplit(x[!is.na(x) & x != ""], "x", fixed = TRUE)))
grid_row <- function(step, d) {
  sec <- rowSums(cbind(d$spear, d$spear_inv), na.rm = TRUE)
  f <- d[sec > 0, ]
  add(step, length(split_ids(f$Fishers)), length(split_ids(f$Events)), sum(sec) / 3600)
}
cat("Grid time columns, example non-zero spear values:", head(g$spear[!is.na(g$spear) & g$spear > 0], 3), "\n")
grid_row("Grid: all 50 m lagoon cells", g)
an <- g %>% filter(!is.na(Label), !Label %in% c("Tiahura", "Papetoai"), !(Label == "Pihaena" & centroidLon < -149.850))
grid_row("Grid: nine analysed subregions (all cells)", an)
b <- read.csv("data/grid_cells_surveyed_50m.csv")
grid_row("Grid: cells with ecological data (n = 1,201)", g %>% filter(ID %in% b$ID))
grid_row("Grid: reduced occurrence cells (n = 830)", g %>% filter(ID %in% b$ID, !Label %in% c("Patae", "Maatea")))

out <- bind_rows(rows) %>% mutate(hours = round(hours, 1))
print(out, right = FALSE)
cat("\nallTime column (cells with ecological data), sum / 60:", round(sum(g$allTime[g$ID %in% b$ID], na.rm = TRUE) / 60), "\n")
cat("allTime column (analysed subregions), sum / 60:", round(sum(an$allTime, na.rm = TRUE) / 60), "\n")
write.csv(out, file.path(out_dir, "participant_effort_reconciliation.csv"), row.names = FALSE)
