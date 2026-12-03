# scripts/01_import_combine_all_spp_csv.R
# Imports the raw floral measurements (one csv per species), corrects names and
# known data-entry errors, adds site information, family and flower shape, and
# cleans the pollinator observations. Writes the files in data/clean.

source("scripts/00_setup.R")

# Raw csv files ####
csv_files <- fs::dir_ls(
  path = file.path(raw_dir, "RAW_Yungas_2023_2024"),
  glob = "*.csv"
)

message("CSV files found: ", length(csv_files))

# Some files call corolla height "length_corolla": rename the column in those files
purrr::walk(csv_files, function(f) {
  dat <- readr::read_csv(f, show_col_types = FALSE, na = c("", "NA"))
  cn <- colnames(dat)
  cn_new <- stringr::str_replace_all(cn, stringr::regex("length_corolla", ignore_case = TRUE), "height_corolla")
  if (!identical(cn, cn_new)) {
    colnames(dat) <- cn_new
    readr::write_csv(dat, f)
    message("Renamed length_corolla -> height_corolla in ", basename(f))
  }
})

all_numeric_cols <- purrr::map(csv_files, numeric_cols) %>%
  unlist() %>%
  unique() %>%
  sort()

cols_keep <- c("patch", "plant", "flower", "population", all_numeric_cols)

# Combine all species
combined <- purrr::map_dfr(csv_files, function(f) {
  dat <- readr::read_csv(f, show_col_types = FALSE, na = c("", "NA")) %>%
    janitor::clean_names() %>%
    dplyr::select(dplyr::any_of(cols_keep)) %>%
    dplyr::mutate(population = as.character(population))

  # numbers read as text in some files
  char_cols <- setdiff(names(dat)[sapply(dat, is.character)], "population")
  if (length(char_cols) > 0) {
    dat <- dat %>%
      dplyr::mutate(dplyr::across(dplyr::all_of(char_cols), ~ suppressWarnings(readr::parse_number(.))))
  }

  dat %>%
    dplyr::mutate(species = as.character(get_species_from_filename(f))) %>%
    dplyr::relocate(species)
})

# Cassia fistula: anther distance entered as 0 (missing measurement)
combined <- combined %>%
  mutate(dist_to_anther = if_else(
    species == "Cassia_fistula" & population == "Pasando_Caranavi_1" &
      patch == 1 & plant == 1 & flower == 13 & dist_to_anther == 0,
    NA_real_, dist_to_anther))

combined_clean <- fix_names(combined)

# Number of values and number of files per column
nonNA_summary <- combined_clean %>%
  summarise(across(everything(), ~ sum(!is.na(.)))) %>%
  pivot_longer(cols = everything(),
               names_to = "column",
               values_to = "n_nonNA")

col_presence <- map_dfr(csv_files, function(f) {
  dat <- readr::read_csv(f, show_col_types = FALSE, na = c("", "NA")) %>% clean_names()
  tibble(column = names(dat), file = path_file(f))
}) %>%
  distinct(column, file) %>%
  count(column, name = "n_csv_files")

nonNA_summary <- nonNA_summary %>%
  left_join(col_presence, by = "column") %>%
  arrange(desc(n_csv_files), desc(n_nonNA))

nonNA_summary

# Keep columns present in at least 38 files
cols_to_keep <- nonNA_summary %>%
  filter(n_csv_files >= 38) %>%
  pull(column)

# Site information (overview) ####
overview <- read.csv(
  file.path(raw_dir, "Overview_data_for_R.csv"),
  stringsAsFactors = FALSE
) %>%
  clean_names() %>%
  mutate(eco_region = tolower(eco_region)) %>%
  mutate(eco_region = case_when(
    eco_region == "humid_montane" ~ "humid_montane_forest",
    eco_region == "submontane"    ~ "submontane_forest",
    TRUE                          ~ eco_region
  ))

# Missing site information for two populations
overview <- overview %>%
  mutate(
    eco_region = case_when(
      population == "Camino_a_Guanay_2" ~ "submontane_forest",
      population == "Al_lado_carretera" ~ "submontane_forest",
      TRUE ~ eco_region
    ),
    region = case_when(
      population == "Camino_a_Guanay_2" ~ "Alto_Beni",
      population == "Al_lado_carretera" ~ "Camino_Yungas",
      TRUE ~ region
    ),
    locality = case_when(
      population == "Camino_a_Guanay_2" ~ "Camino_a_Guanay",
      population == "Al_lado_carretera" ~ "Camino_a_Caranavi",
      TRUE ~ locality
    ),
    altitude = case_when(
      population == "Camino_a_Guanay_2" ~ 1020,
      population == "Al_lado_carretera" ~ 733,
      TRUE ~ altitude
    ),
    lat = case_when(
      population == "Camino_a_Guanay_2" ~ -16.038728,
      population == "Al_lado_carretera" ~ -15.93333333,
      TRUE ~ lat
    ),
    long = case_when(
      population == "Camino_a_Guanay_2" ~ -67.653055,
      population == "Al_lado_carretera" ~ -67.56438889,
      TRUE ~ long
    ),
    gps_code = case_when(
      population == "Camino_a_Guanay_2" ~ "GPS-184",
      population == "Al_lado_carretera" ~ "GPS-185",
      TRUE ~ gps_code
    )
  )

overview_clean <- fix_names(overview)

# Pasando_Caranavi and Pasando_Pongo appear twice with different altitudes:
# split them into _1 (lower) and _2 (higher)
overview_clean %>%
  group_by(population) %>%
  summarize(n_alt = n_distinct(altitude), .groups = "drop") %>%
  filter(n_alt > 1)

overview_clean <- overview_clean %>%
  group_by(population) %>%
  mutate(
    population = case_when(
      n_distinct(altitude) == 1 ~ population,
      altitude == min(altitude) ~ paste0(population, "_1"),
      altitude == max(altitude) ~ paste0(population, "_2"),
      TRUE ~ paste0(population, "_", dense_rank(altitude))
    )
  ) %>%
  ungroup()

# check: no population with two altitudes
overview_clean %>%
  group_by(population) %>%
  summarize(n_alt = n_distinct(altitude), .groups = "drop") %>%
  filter(n_alt > 1)

readr::write_csv(overview_clean, file.path(clean_dir, "overview_clean.csv"))

combined_clean <- combined_clean %>%
  left_join(
    overview_clean %>% dplyr::distinct(population, eco_region),
    by = "population"
  )

# Family ####
# Family as written in the raw files
family_lookup <- purrr::map_dfr(csv_files, function(f) {
  dat <- readr::read_csv(f, show_col_types = FALSE, na = c("", "NA")) %>% janitor::clean_names()
  if (!"family" %in% names(dat)) return(tibble::tibble(species = character(), family = character()))
  tibble::tibble(
    species = get_species_from_filename(f),
    family  = dat$family[which(!is.na(dat$family))[1]] %||% NA_character_
  )
}) %>%
  dplyr::distinct(species, .keep_all = TRUE)

family_lookup <- fix_names(family_lookup) %>%
  dplyr::distinct(species, .keep_all = TRUE)   # corrected spellings can create duplicates

# Accepted family from WCVP (via TNRS, by genus)
library(TNRS)

genus_list <- family_lookup %>%
  dplyr::mutate(genus = sub("_.*", "", species)) %>%
  dplyr::distinct(genus)

tnrs_genus <- TNRS(taxonomic_names = genus_list$genus)

family_wcvp <- tnrs_genus %>%
  dplyr::select(Name_submitted, Accepted_family) %>%
  dplyr::rename(genus = Name_submitted, family_wcvp = Accepted_family)

family_lookup <- family_lookup %>%
  dplyr::mutate(genus = sub("_.*", "", species)) %>%
  dplyr::left_join(family_wcvp, by = "genus")

# families that differ from the raw files
print(family_lookup %>% dplyr::filter(family != family_wcvp))

family_lookup <- family_lookup %>%
  dplyr::mutate(family = family_wcvp) %>%
  dplyr::select(-genus, -family_wcvp)

# Final columns, genus and family ####
cols_to_keep <- union(c("species", "population", "eco_region"), cols_to_keep)
combined_clean <- dplyr::select(combined_clean, dplyr::all_of(cols_to_keep))

combined_clean <- combined_clean %>%
  mutate(genus = sub("_.*", "", species)) %>%
  left_join(family_lookup, by = "species") %>%
  relocate(species, genus, family, patch, plant, flower)

# Corolla surface (mm^2) and size (geometric mean, mm)
combined_clean <- combined_clean %>%
  mutate(
    surface_corolla = if_else(
      is.na(height_corolla) | is.na(width_corolla),
      NA_real_,
      pi * (height_corolla / 2) * (width_corolla / 2)
    ),
    size_corolla = if_else(
      is.na(height_corolla) | is.na(width_corolla),
      NA_real_,
      sqrt(height_corolla * width_corolla)
    )
  )

# Altitude from the overview file
combined_clean <- combined_clean %>%
  left_join(
    overview_clean %>% dplyr::distinct(population, altitude_overview = altitude),
    by = "population"
  ) %>%
  mutate(altitude = coalesce(altitude_overview, altitude)) %>%
  dplyr::select(-altitude_overview)

# Flower shape ####
# Four classes: actinomorphic_tubular, zygomorphic_tubular, actinomorphic_open,
# zygomorphic_complex. Opening diameter is only defined for tubular flowers, so it
# is set to NA in open and complex flowers.
flower_shapes_full <- read.csv(file.path(clean_dir, "flower_shape_classification.csv"),
                               stringsAsFactors = FALSE)
flower_shapes <- flower_shapes_full %>%
  dplyr::select(species, symmetry, corolla_shape, flower_shape)

# Table S1: flower shape and family
S1_flower_shape_classification <- flower_shapes_full %>%
  dplyr::left_join(family_lookup, by = "species") %>%
  dplyr::relocate(family, .after = species)

write_csv(S1_flower_shape_classification,
          file.path(tab_dir, "S1_flower_shape_classification.csv"))

combined_clean <- combined_clean %>%
  left_join(flower_shapes, by = "species") %>%
  mutate(
    diameter_opening = if_else(
      is.na(corolla_shape) | corolla_shape != "tubular",
      NA_real_,
      diameter_opening
    )
  )

# Data-entry errors ####
# Mascagnia divaricata: corolla width of 40.64 mm (typo)
combined_clean <- combined_clean %>%
  mutate(
    width_corolla = ifelse(
      species == "Mascagnia_divaricata" &
        population == "Puente_Sapecho_1" &
        width_corolla == 40.64,
      NA,
      width_corolla
    )
  )

# Single values far from the population median while the other traits of the
# same flower are normal (outlier check in 02). Set to NA.
typo_fixes <- tibble::tribble(
  ~species,                   ~population,          ~patch, ~plant, ~flower, ~trait,             ~recorded,
  "Desmodium_uncinatum",      "Estacion_Tunquini",   1,      5,      2,      "dist_to_stigma",   0.23,
  "Desmodium_uncinatum",      "Estacion_Tunquini",   1,      5,      3,      "dist_to_anther",   2.56,
  "Desmodium_uncinatum",      "Estacion_Tunquini",   1,      4,      5,      "flower_length",    5.56,
  "Crocosmia_sp",             "Death_road_2",        1,      1,      8,      "flower_length",    3.38,
  "Ludwigia_elegans",         "Puente_Sapecho_2",    1,      14,     14,     "width_corolla",    13.15,
  "Sedum_sp",                 "Jardin_botanico_2",   2,      1,      1,      "height_corolla",   3.89,
  "Calceolaria_buchtieniana", "Pasando_Ninimuyami",  1,      1,      1,      "flower_length",    7.52,
  "Calceolaria_buchtieniana", "Pasando_Ninimuyami",  1,      1,      5,      "dist_to_stigma",   2.29,
  "Mascagnia_divaricata",     "Puente_Sapecho_1",    1,      1,      21,     "width_corolla",    4.59,
  "Mascagnia_divaricata",     "Puente_Sapecho_1",    1,      1,      22,     "width_corolla",    4.66,
  "Mascagnia_divaricata",     "Puente_Sapecho_1",    1,      1,      27,     "width_corolla",    5.90,
  "Warszewiczia_coccinea",    "Camino_a_Caranavi",   1,      1,      2,      "diameter_opening", 0.80
)

for (k in seq_len(nrow(typo_fixes))) {
  fx  <- typo_fixes[k, ]
  idx <- which(combined_clean$species == fx$species & combined_clean$population == fx$population &
               combined_clean$patch == fx$patch & combined_clean$plant == fx$plant &
               combined_clean$flower == fx$flower)
  # stop if the flower or the value is not found
  if (length(idx) != 1 || abs(combined_clean[[fx$trait]][idx] - fx$recorded) > 0.01) {
    stop("Row ", k, " of typo_fixes (", fx$species, " ", fx$trait, ") not found")
  }
  combined_clean[[fx$trait]][idx] <- NA_real_
}

# recalculate corolla surface and size after the corrections
combined_clean <- combined_clean %>%
  mutate(
    surface_corolla = if_else(is.na(height_corolla) | is.na(width_corolla), NA_real_,
                              pi * (height_corolla / 2) * (width_corolla / 2)),
    size_corolla    = if_else(is.na(height_corolla) | is.na(width_corolla), NA_real_,
                              sqrt(height_corolla * width_corolla))
  )

readr::write_csv(combined_clean, file.path(clean_dir, "all_species_combined_clean.csv"))

# check: missing species, genus or family
combined_clean %>%
  summarise(
    n = n(),
    species_NA = sum(is.na(species) | species == ""),
    genus_NA   = sum(is.na(genus)   | genus == ""),
    family_NA  = sum(is.na(family)  | family == "")
  )

# Pollinator observations ####
pollinators <- read.csv(file.path(raw_dir, "Pollinators_list_updated.csv"),
                        stringsAsFactors = TRUE)  %>%
  clean_names() %>%
  mutate(eco_region = tolower(eco_region))

pollinators_clean <- fix_names(pollinators)

pollinators_clean %>%
  group_by(population) %>%
  summarize(n_alt = n_distinct(altitude), .groups = "drop") %>%
  filter(n_alt > 1)

# Puente_Sapecho_2 appears at 963 and 1359 m. The 963 m records are from the
# nearby site Camino_a_Inicua (963 m in the overview file).
pollinators_clean <- pollinators_clean %>%
  dplyr::mutate(
    population = as.character(population),
    population = ifelse(population == "Puente_Sapecho_2" & altitude == 963,
                        "Camino_a_Inicua",
                        population),
    population = factor(population)
  )

# Pasando_Caranavi at 723 m is Pasando_Caranavi_1 in the overview file
pollinators_clean <- pollinators_clean %>%
  dplyr::mutate(population = as.character(population),
                population = ifelse(population == "Pasando_Caranavi" & altitude == 723,
                                    "Pasando_Caranavi_1",
                                    population)) %>%
  dplyr::mutate(population = factor(population))

# Four sites without the number used in the morphology files
pollinators_clean <- pollinators_clean %>%
  dplyr::mutate(
    population       = as.character(population),
    species_abundant = as.character(species_abundant),
    population = dplyr::case_when(
      population == "Jardin_botanico" &
        species_abundant == "Aloe_sp"                  ~ "Jardin_botanico_1",
      population == "Death_road" &
        species_abundant == "Cavendishia_bracteata"    ~ "Death_road_1",
      population == "Al_lado_Hotel_Villa_Verde" &
        species_abundant == "Dalechampia_scandens"     ~ "Al_lado_Hotel_Villa_Verde_3",
      population == "Al_lado_Hotel_Villa_Verde" &
        species_abundant == "Dalechampia_heteromorpha" ~ "Al_lado_Hotel_Villa_Verde_4",
      TRUE ~ population
    ),
    population = factor(population)
  )

# check: populations with more than one altitude
pollinators_clean %>%
  dplyr::group_by(population) %>%
  dplyr::summarise(n_alt = dplyr::n_distinct(altitude, na.rm = TRUE),
                   altitudes = paste(sort(unique(na.omit(altitude))), collapse = "; "),
                   .groups = "drop") %>%
  dplyr::filter(n_alt > 1)

# Ecoregion and altitude from the overview file
pollinators_clean <- pollinators_clean %>%
  dplyr::mutate(population = as.character(population)) %>%
  left_join(
    overview_clean %>% dplyr::distinct(population, eco_region_overview = eco_region, altitude_overview = altitude),
    by = "population"
  ) %>%
  dplyr::mutate(
    eco_region = as.character(eco_region),
    eco_region = dplyr::coalesce(eco_region_overview, eco_region),
    altitude = dplyr::coalesce(altitude_overview, altitude)
  ) %>%
  dplyr::select(-eco_region_overview, -altitude_overview) %>%
  dplyr::mutate(population = factor(population))

# "Bees" = bees other than honeybees and bumblebees
pollinators_clean <- pollinators_clean %>%
  dplyr::mutate(pollinator_group = dplyr::recode(as.character(pollinator_group),
                                                 "Bees" = "Wild bees"))

readr::write_csv(pollinators_clean, file.path(clean_dir, "pollinators_clean.csv"))
