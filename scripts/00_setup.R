# scripts/00_setup.R
# Packages, paths, helper functions, trait groups and settings shared by all scripts.

rm(list = ls())

# Global options ####
options(na.action = "na.omit")
options(stringsAsFactors = FALSE)

# Packages ####
# (versions used are recorded in renv.lock; install them with renv::restore())
library(car)
library(lme4)
library(tidyverse)
library(readxl)
library(cowplot)
library(lmtest)
library(lmerTest)
library(multcomp)
library(multcompView)
library(MuMIn)
library(ggplot2)
library(here)
library(fs)
library(janitor)
library(readr)
library(purrr)
library(tidyr)
library(scales)
library(emmeans)
library(dplyr)
library(mgcv)

# Paths relative to the .Rproj root ####
raw_dir   <- here::here("data", "raw")
clean_dir <- here::here("data", "clean")
fig_dir   <- here::here("outputs", "figures")
tab_dir   <- here::here("outputs", "tables")

fs::dir_create(clean_dir)
fs::dir_create(fig_dir)
fs::dir_create(tab_dir)

# Functions ####
# Species name from the raw file name (e.g. "2024_Tecoma_fulva_RAW_DATA.csv")
get_species_from_filename <- function(filename) {
  sp <- fs::path_ext_remove(fs::path_file(filename))
  sp <- sub("^[^_]+_([^_]+_[^_]+)_.*$", "\\1", sp)
  sp <- sub("_x$", "_sp", sp)
  sp
}

# Corrections of misspelled species and family names
clean_species_values <- function(x) {
  if (!is.character(x)) return(x)
  corrections <- c(
    # species
    "Caiphora_chuquitensis" = "Caiophora_chuquitensis",
    "Cavendeshia_pubescens" = "Cavendishia_pubescens",
    "Crocosmia_x_crocosmiflora" = "Crocosmia_sp",   # pollinator file name
    "Dunalia_brachyachanta" = "Dunalia_brachyacantha",
    "Heliconia_subata"      = "Heliconia_subulata",
    "Mascania_divaricata"   = "Mascagnia_divaricata",
    "Borreira_capitata"     = "Spermacoce_capitata",
    "Merremia_tuberosa"     = "Distimake_tuberosus",
    "Chuquiaraga_jussieui"  = "Chuquiraga_jussieui",
    "Senecio_clivicolus"    = "Senecio_clivicola",
    # families
    "Fab. Pap."             = "Fabaceae",
    "Malpigaceae"           = "Malpighiaceae",
    "Malpigiaceae"          = "Malpighiaceae",
    "Heliconaceae"          = "Heliconiaceae",
    "Hydrangaceae"          = "Hydrangeaceae"
  )
  idx <- match(x, names(corrections), nomatch = 0L)
  x[idx > 0L] <- unname(corrections[idx[idx > 0L]])
  x
}

# Applies the corrections to all text columns of a data frame
fix_names <- function(df) {
  df_fixed <- df %>%
    mutate(across(where(is.character), clean_species_values),
           across(where(is.factor), ~ factor(clean_species_values(as.character(.x)))))
  n_changed <- sum(as.matrix(df_fixed) != as.matrix(df), na.rm = TRUE)
  message("Name corrections made: ", n_changed)
  df_fixed
}

# Names of numeric columns in a csv file
numeric_cols <- function(f) {
  dat <- readr::read_csv(f, show_col_types = FALSE, na = c("", "NA")) %>% janitor::clean_names()
  names(dat)[sapply(dat, is.numeric)]
}

# p-values for plots and tables
fmt_p  <- function(p) ifelse(p < 0.001, "p<0.001", paste0("p=", round(p, 3)))
fmt_p3 <- function(x) ifelse(x < 0.001, "<0.001", as.character(round(x, 3)))

# Trait groups ####
reproductive_fit_traits <- c("dist_to_anther", "dist_to_stigma")
corolla_fit_traits      <- c("diameter_opening", "flower_length")
advertisement_traits    <- c("height_corolla", "width_corolla", "surface_corolla", "size_corolla")
nectar_traits           <- c("volume_capillary", "volume_nectar_total", "length_capillary", "sugar")

morphology_traits <- c(reproductive_fit_traits, corolla_fit_traits, advertisement_traits)

# Directly measured traits used in the allometry analyses
advertisement_traits_direct    <- c("height_corolla", "width_corolla")
corolla_fit_traits_direct      <- c("diameter_opening", "flower_length")
reproductive_fit_traits_direct <- c("dist_to_anther", "dist_to_stigma")

# Trait order, types, colours and labels for plots ####
trait_levels_direct <- c(
  "height_corolla", "width_corolla",
  "diameter_opening", "flower_length",
  "dist_to_anther", "dist_to_stigma"
)

trait_type_map <- c(
  height_corolla   = "advertisement",
  width_corolla    = "advertisement",
  diameter_opening = "corolla_fit",
  flower_length    = "corolla_fit",
  dist_to_anther   = "reproductive_fit",
  dist_to_stigma   = "reproductive_fit"
)

trait_type_levels <- c("advertisement", "corolla_fit", "reproductive_fit")

trait_type_colors <- c(
  "advertisement"    = "#619CFF",
  "corolla_fit"      = "#FF7F00",
  "reproductive_fit" = "#E41A1C"
)

trait_type_labels <- c(
  advertisement    = "Advertisement",
  corolla_fit      = "Corolla fit",
  reproductive_fit = "Reproductive fit"
)

# Two shades per trait type
trait_colors <- c(
  height_corolla    = "#3182BD",
  width_corolla     = "#9ECAE1",
  diameter_opening  = "#FF7F00",
  flower_length     = "#FDBE85",
  dist_to_anther    = "#E41A1C",
  dist_to_stigma    = "#FB9A99"
)

trait_labels_cv <- c(
  height_corolla   = "corolla height",
  width_corolla    = "corolla width",
  diameter_opening = "opening diameter",
  flower_length    = "corolla length",
  dist_to_anther   = "dist. to anther",
  dist_to_stigma   = "dist. to stigma"
)

# Slope types (the predictor is always an advertisement trait)
slope_type3_levels <- c(
  "advertisement_on_advertisement",
  "corolla_fit_on_advertisement",
  "reproductive_fit_on_advertisement"
)
slope_type3_colors <- c(
  advertisement_on_advertisement    = "#2a78d6",
  corolla_fit_on_advertisement      = "#F1A340",
  reproductive_fit_on_advertisement = "#762A83"
)
slope_type3_labels <- c(
  advertisement_on_advertisement    = "Advertisement ~ advertisement",
  corolla_fit_on_advertisement      = "Corolla fit ~ advertisement",
  reproductive_fit_on_advertisement = "Reproductive fit ~ advertisement"
)
slope_type3_labels_wrap <- c(
  advertisement_on_advertisement    = "Advertisement ~\nadvertisement",
  corolla_fit_on_advertisement      = "Corolla fit ~\nadvertisement",
  reproductive_fit_on_advertisement = "Reproductive fit ~\nadvertisement"
)

# Settings used in all analyses ####
# Minimum flowers per population for a slope or CV (complete cases). With fewer
# flowers single outliers dominate the slope (e.g. Cobaea scandens, n = 5).
n_min_flowers <- 10

# Minimum flowers per population for integration and modularity (6 traits)
n_min_flowers_cov <- 15

# Minimum number of populations for a pollinator group to be analysed on its own
n_min_pops_group <- 8

# Slope and CV models use (1 | species/population): population is the unit for
# altitude, ecoregion and pollinators. As most species have one population, the
# two variance components are interpreted together.

# Pollinator groups ####
excluded_pollinator_groups <- c("Ants", "Beetles")   # too few populations

# "Wild bees" = bees other than honeybees and bumblebees
pollinator_group_levels <- sort(c("Ants", "Beetles", "Birds", "Bumblebees", "Butterflies",
                                  "Flies", "Honeybees", "Wasps", "Wild bees"))
