# Data and code for: Pollinator-fit traits are decoupled from flower size across an Andean altitudinal gradient

Andrés Romero-Bravo, Øystein H. Opedal, Sissi Lozada-Gobilard

This repository contains the field data and the R code used for all analyses,
figures and tables in the paper (Functional Ecology, submitted).

**Archived version:** Zenodo, https://doi.org/10.5281/zenodo.24779478
**Contact:** Andrés Romero-Bravo (andres.romero_bravo@biol.lu.se)

## Study

Floral traits (corolla height and width, corolla length, opening diameter,
anther and stigma distance) were measured on individual flowers of 44 plant
species (54 populations) along an altitudinal gradient (415–4366 m) in the
Bolivian Andes, in 2023 and 2024. Pollinator visitation was recorded for each
species × population. The analyses compare allometric slopes, trait variation
(CV), floral integration and modularity among trait types, and relate them to
altitude, ecoregion and pollinator assemblages.

## Repository structure

```
Analysis_allometry.Rproj   Open this first: all paths are relative to the project root (here::here)
renv.lock                  Package versions used (restore with renv::restore())
data/
  raw/
    RAW_Yungas_2023_2024/  One CSV per species: floral measurements per flower
    Overview_data_for_R.csv    Sites/populations: coordinates, altitude, ecoregion
    Pollinators_list_updated.csv  Pollinator observations per species × population
  clean/                   Cleaned and combined data written by script 01
                           (included so the pipeline runs without online queries)
scripts/
  00_setup.R               Packages, paths, themes, trait groups (sourced by all scripts)
  01_import_combine_all_spp_csv.R   Import, clean and combine raw data (queries TNRS online)
  02_descriptive_analysis.R
  03_allometric_relationships.R     Allometric slopes and slope types
  04.1_allometry_vs_altitude.R
  04.2_allometry_vs_altitude_with_phylogeny.R   PGLS (queries the Open Tree of Life online)
  05_allometry_vs_altitude_ecoregion.R
  06.1_allometry_and_altitude_vs_pollinators.R  Visitation along the gradient; principal pollinator
  07_trait_CV_vs_altitude_pollinators.R
  08_slopes_vs_visitation_by_pollinator.R
  09.1_Figure_and_table_making_for_manuscript.R
  10_integration_analysis.R        Integration (INT, i) and modularity (CR)
  12_slope_variance_random_regression_Voje_comparison.R
  __Run_all.R              Runs all scripts in order and stops at the first error
outputs/
  figures/, tables/        Results as produced by the authors, for comparison
```

## How to reproduce

1. Install R (analyses were run with R 4.5.2) and, optionally, RStudio.
2. Open `Analysis_allometry.Rproj`.
3. Install the package versions we used:
   ```r
   install.packages("renv")
   renv::restore()
   ```
4. Run the whole pipeline:
   ```r
   source("scripts/__Run_all.R")
   ```
   By default `__Run_all.R` re-runs `01`, which queries the TNRS service online.
   To reproduce our results exactly from the cleaned data, set `run_01 <- FALSE`
   at the top of `__Run_all.R`. Script `04.2` needs an internet connection to
   query the Open Tree of Life.
5. Results are written to `outputs/figures/` and `outputs/tables/`.

Individual scripts can also be run on their own after `00_setup.R`; most read
the tables written by earlier scripts (e.g. `03` writes the slopes used by `06.1`–`08`).

## Licence

Code: MIT licence. Data: CC-BY 4.0. See `LICENSE`.
Please cite the paper and this archive (see `CITATION.cff`) when using the data or code.
