#!/usr/bin/env Rscript
# How much GPS-recorded spearfishing time falls in passes vs the shallow lagoon ?
# Time is rebuilt from the raw waypoints as in 6_fisher_tracks_grid.R: each point's interval runs to
# the next point of the same track, using the same track filters. Each interval is assigned to the
# habitat zone (LagHabitatsSimple) and the 50 m lagoon grid cell of its start point.
# Writes output/effort_summaries/spear_time_by_habitat.csv.

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})
sf_use_s2(FALSE)

root <- "restricted"
fdir <- file.path(root, "2_data/5_fishing_data")
out_dir <- "output/effort_summaries"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rec <- read.csv(file.path(fdir, "Recorded_outings_2023-02-01_104436.csv"))
lines <- st_read(file.path(fdir, "polylines/Polylines_agg_2023-02-01_104436.shp"), quiet = TRUE)
pts <- st_read(file.path(fdir, "points/waypoints_agg_2023-02-01_104436.shp"), quiet = TRUE)

keep <- lines %>%
  st_drop_geometry() %>%
  filter(track_d %in% rec$track_id[rec$GPS_data_coll_method %in% c("GPS", "GPS_Mix")],
         is.na(drwnSgL), gear != "pellagic")

pts <- pts %>%
  group_by(track_d) %>%
  mutate(seqOrder = seq_len(n()),
         time = as.POSIXct(time, format = "%Y-%m-%d %H:%M:%S"),
         dt = as.numeric(lead(time) - time, units = "secs")) %>%
  ungroup() %>%
  filter(id_poly %in% keep$id_poly, gear %in% c("spear", "spear & inv"), !is.na(dt), dt >= 0)
cat("Spearfishing hours (all locations):", round(sum(pts$dt) / 3600), "\n")

hab <- st_read(file.path(root, "9_spatial_information/shp/habitat_shp/LagHabitatsSimple.shp"), quiet = TRUE) %>%
  st_make_valid() %>% select(Habitat)
grid <- st_read(file.path(root, "9_spatial_information/shp/lagoon_grids_shp/lagoon/50x50/grid_lagoon_50mx50m.shp"), quiet = TRUE) %>%
  filter(!st_is_empty(.)) %>% mutate(ID = seq_len(n())) %>% select(ID)
pts <- st_transform(pts, st_crs(hab))
grid <- st_transform(grid, st_crs(hab))

pts$Habitat <- hab$Habitat[sapply(st_intersects(pts, hab), function(i) if (length(i)) i[1] else NA)]
pts$Habitat[is.na(pts$Habitat)] <- "Outside habitat layer"
pts$gridID <- sapply(st_intersects(pts, grid), function(i) if (length(i)) i[1] else NA)

cells <- read.csv(file.path(root, "2_data/2_grid_outputs/combined_by_grid/50x50/parameters_ALLyear_grid_50x50.csv"))[, c("ID", "Label", "centroidLon")]
analysed <- cells$ID[!is.na(cells$Label) & !cells$Label %in% c("Tiahura", "Papetoai") &
                     !(cells$Label == "Pihaena" & cells$centroidLon < -149.850)]
pts$in_grid <- !is.na(pts$gridID)
pts$in_analysed <- pts$gridID %in% analysed

zone <- function(h) case_when(
  grepl("^Pass|PassShallow", h) ~ "Pass (channel)",
  h %in% c("BackReefPass", "ReefCrestPass") ~ "Back reef / crest next to pass",
  grepl("ForeReef", h) ~ "Forereef",
  h %in% c("Deep_3_to_15", "DeepOver15", "PinacleDeep") ~ "Lagoon deeper than 3 m",
  h == "Outside habitat layer" | h == "Land" ~ "Other / outside layer",
  TRUE ~ "Shallow lagoon (<=3 m)")
pts$zone <- zone(pts$Habitat)

tot <- sum(pts$dt)
summ <- pts %>% st_drop_geometry() %>%
  group_by(zone, Habitat) %>%
  summarise(hours = sum(dt) / 3600, hours_in_grid = sum(dt[in_grid]) / 3600,
            fishers = n_distinct(inf_id), outings = n_distinct(track_d), .groups = "drop") %>%
  mutate(pct_of_total = 100 * hours / (tot / 3600)) %>%
  arrange(zone, desc(hours))
print(as.data.frame(summ), digits = 3)
cat("\nBy zone:\n")
print(as.data.frame(summ %>% group_by(zone) %>% summarise(hours = sum(hours), pct = sum(pct_of_total))), digits = 3)
cat("\nHours inside 50 m grid:", round(sum(pts$dt[pts$in_grid]) / 3600),
    " inside analysed subregions:", round(sum(pts$dt[pts$in_analysed]) / 3600), "\n")

pd <- st_drop_geometry(pts)
ot <- pd %>% group_by(track_d, inf_id) %>%
  summarise(h = sum(dt) / 3600, pass_h = sum(dt[zone == "Pass (channel)"]) / 3600, .groups = "drop")
cat("Fishers:", n_distinct(ot$inf_id), " with any pass time:", n_distinct(ot$inf_id[ot$pass_h > 0]),
    "\nOutings:", nrow(ot), " with any pass time:", sum(ot$pass_h > 0),
    "\nMedian pass share within outings that used a pass:",
    round(100 * median(ot$pass_h[ot$pass_h > 0] / ot$h[ot$pass_h > 0]), 1), "%\n")

write.csv(summ, file.path(out_dir, "spear_time_by_habitat.csv"), row.names = FALSE)
