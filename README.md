# Seascape position and habitat complexity predict where people fish in a small-scale coral reef fishery

Code and aggregated data for the manuscript of the same title, submitted to *Ecological Applications*.

The analysis models spearfishing in the Moorea (French Polynesia) lagoon on a 50 × 50 m grid in two parts:

- **Occurrence:** whether a cell was fished. Binomial GLMM with an exponential spatial covariance.
- **Intensity:** spearfishing seconds per m² in fished cells. Gamma GLMM with a Matérn spatial covariance.

Both include a subregion random intercept, and use seascape position, depth, structural complexity, benthic cover, and targeted fish biomass as predictors.

## Contents

| Folder | Contents |
| --- | --- |
| `data/` | Aggregated 50 × 50 m model datasets, one row per grid cell |
| `code/` | Analysis scripts, numbered in the order they were run |

The raw GPS tracks and outing records are **not** included. They are human-subjects data collected under San Diego State University IRB protocol HS-2017-0179 and cannot be shared publicly. Scripts that read them are included so the methods can be read in full, but they will not run without those files.

## Data

- `grid_cells_surveyed_50m.csv` has all 1,201 grid cells with ecological survey data, from nine lagoon subregions. It is used for the occurrence models.
- `grid_cells_fished_50m.csv` has the 946 of those cells with spearfishing effort. It is used for the intensity models.
- `grid_cells_lagoon_50m.csv` has all 12,850 grid cells in the same nine subregions, with or without ecological data. It holds only the cell ID, subregion, centroid, whether any spearfishing was recorded, MPA status, and the five continuous geographic predictors, unstandardized. It is used for the geography-only models fit to all lagoon cells (Table S9).

The two model datasets contain only the columns used by the analysis scripts. Participant, outing, and track-segment IDs and per-cell counts of fishers, outings, and segments are not included.

Columns:

| Column | Meaning |
| --- | --- |
| `ID`, `Label`, `longitude`, `latitude` | Grid cell ID, lagoon subregion, cell centroid (WGS84) |
| `m_longitude`, `m_latitude` | Cell centroid in projected meters, used for Moran's I |
| `fishing_PA_spear_combined` | 1 if any spearfishing was recorded in the cell; the occurrence response |
| `spear_combined_Density` | Seconds of spearfishing (including mixed spear + invertebrate fishing) per m² of cell area; the intensity response |
| `centroid_dist_to_pass_m`, `offshore_ratio_centroid`, `mpa`, `depth_m_mean`, `vrm_mean`, `maxRel_m`, `Sand`, `SOFT_RUBB`, `CoralStd`, `AlgaeStd` | Model predictors |
| `targeted_Biomass_adjusted` | Targeted fish biomass from the ethnographically adjusted species list (the fish predictor used in the manuscript) |
| `total_target_density_m2_adjusted`, `allFish_Biomass`, `allFish_Density`, `total_herb_biomass_m2` | Alternative fish predictors (Table S8) |
In the two model datasets, continuous predictors are standardized as (x − mean) / (2 SD) over the 1,201 surveyed cells.

## Scripts

Run every script from the repository root. Scripts read the public data from `data/` and write results to `output/`. "Public" means the script runs from `data/` alone. "Restricted" means it needs files that are not in this repository; those paths start with `restricted/`.

| Script | What it does | Where in the manuscript | Inputs |
| --- | --- | --- | --- |
| `01_prepare_model_data.R` | Filters grid cells, builds and standardizes all predictors (including targeted fish biomass from the ethnographically adjusted species list), and splits the occurrence and intensity datasets | Model datasets | Restricted (grid products, fish survey files) |
| `02_correct_spearfishing_response.R` | Corrects the spearfishing response (already applied to `data/`) | Response in all models | Restricted |
| `03_spatial_autocorrelation_morans_i.R` | Moran's I on null-model residuals | Table S3 | Public |
| `04_fit_occurrence_intensity_models.R` | Fits each model × spatial structure | Tables 2–3, S4–S8; model AICc in Methods | Public (50 m); 100 m datasets not included |
| `05_geography_only_all_cells.R` | Geography-only occurrence model on all lagoon cells | Table S9; Discussion | Public |
| `06_participants_outings_hours.R` | Participants, outings, and hours through each filter | Methods (fishing data) | Restricted (raw GPS tracks) |
| `07_effort_by_subregion.R` | Effort summary by subregion | Table S2 | Restricted (raw GPS tracks) |
| `08_spearfishing_time_in_passes.R` | Spearfishing time in passes vs the shallow lagoon | Discussion (pass use) | Restricted (raw GPS tracks) |
## Reproducing the manuscript models

From the repository root:

```bash
Rscript code/04_fit_occurrence_intensity_models.R occ_red50 exp   # occurrence model
Rscript code/04_fit_occurrence_intensity_models.R int50 mat       # intensity model
Rscript code/03_spatial_autocorrelation_morans_i.R                # Table S3
Rscript code/05_geography_only_all_cells.R surveyed               # Table S9, surveyed cells
Rscript code/05_geography_only_all_cells.R all_cells              # Table S9, all cells
Rscript code/05_geography_only_all_cells.R all_cells_subsample 1  # Table S9, subsamples (repeat with 2 and 3)
```

Results are written to `output/`. The two models reproduce the manuscript coefficients, standard errors, and AICc (occurrence AICc 562.93, n = 752 cells; intensity AICc 240.60, n = 946). The other dataset and structure options are listed at the top of each script.

## Software

R 4.5.2 with glmmTMB 1.1.13, TMB 1.9.19, MuMIn 1.48.11, dplyr 1.1.4, and sf 1.0.23. Script `01` also uses tidyverse 2.0.0 and arrow 22.0.0.1, and script `03` uses ape 5.8.1.

## Citation and license

Citation, DOI, and license to be added on release.
