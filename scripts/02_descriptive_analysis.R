# scripts/02_descriptive_analysis.R
# Distributions of the traits, log-transformed datasets and a check for likely
# data-entry errors.

source("scripts/00_setup.R")

trait_order <- c(advertisement_traits, corolla_fit_traits, reproductive_fit_traits, nectar_traits)

combined_clean <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"), stringsAsFactors = FALSE)

# Long format with trait group ####
trait_data <- combined_clean %>%
  pivot_longer(cols = all_of(trait_order),
               names_to = "trait",
               values_to = "value") %>%
  mutate(
    trait = factor(trait, levels = trait_order),
    group = case_when(
      trait %in% advertisement_traits ~ "advertisement",
      trait %in% reproductive_fit_traits ~ "reproductive_fit",
      trait %in% corolla_fit_traits   ~ "corolla_fit",
      trait %in% nectar_traits        ~ "nectar"
    ),
    log_value = log(value)
  )

# Boxplots
ggplot(trait_data, aes(x = trait, y = value, fill = group)) +
  geom_boxplot() +
  theme_minimal() +
  labs(x = "trait", y = "trait value", fill = "group")

ggplot(trait_data, aes(x = trait, y = log_value, fill = group)) +
  geom_boxplot() +
  theme_minimal() +
  labs(x = "trait", y = "log(trait value)", fill = "group")

# Histograms
ggplot(trait_data, aes(x = value, fill = group)) +
  geom_histogram(bins = 20, colour = "black", alpha = 0.7) +
  facet_wrap(~trait, scales = "free") +
  theme_minimal() +
  labs(x = "trait value", y = "count", fill = "group")

ggplot(trait_data, aes(x = log_value, fill = group)) +
  geom_histogram(bins = 20, colour = "black", alpha = 0.7) +
  facet_wrap(~trait, scales = "free") +
  theme_minimal() +
  labs(x = "log(trait value)", y = "count", fill = "group")

# Log-transformed datasets ####
# (opening diameter is NA in non-tubular species)
make_log_dataset <- function(data, traits) {
  data %>%
    dplyr::select(species, genus, family, population, eco_region, patch, plant, flower, altitude, all_of(traits)) %>%
    mutate(across(all_of(traits), ~ log(.), .names = "log_{.col}")) %>%
    dplyr::select(species, genus, family, patch, plant, flower, altitude, population, eco_region, starts_with("log_"))
}

log_morph   <- make_log_dataset(combined_clean, morphology_traits)
log_nectar  <- make_log_dataset(combined_clean, nectar_traits)
log_morph_nectar <- make_log_dataset(combined_clean, c(morphology_traits, nectar_traits))

write_csv(log_morph,  file.path(clean_dir, "all_species_log_morph.csv"))
write_csv(log_nectar, file.path(clean_dir, "all_species_log_nectar.csv"))
write_csv(log_morph_nectar, file.path(clean_dir, "all_species_log_morph_nectar.csv"))

# Possible data-entry errors ####
# Flowers more than 5 robust SDs (MAD) from the population median (log scale).
# Clear single-value errors are set to NA in 01; the rest are kept.
outlier_flags <- log_morph %>%
  tidyr::pivot_longer(c(log_height_corolla, log_width_corolla, log_diameter_opening,
                        log_flower_length, log_dist_to_anther, log_dist_to_stigma),
                      names_to = "trait", values_to = "log_value") %>%
  dplyr::filter(!is.na(log_value)) %>%
  dplyr::group_by(species, population, trait) %>%
  dplyr::filter(dplyr::n() >= 5) %>%
  dplyr::mutate(pop_median = median(log_value),
                mad_log    = mad(log_value),
                robust_z   = (log_value - pop_median) / mad_log) %>%
  dplyr::ungroup() %>%
  dplyr::filter(is.finite(robust_z), abs(robust_z) > 5) %>%
  dplyr::transmute(species, population, patch, plant, flower,
                   trait = sub("^log_", "", trait),
                   value_mm = round(exp(log_value), 2),
                   population_median_mm = round(exp(pop_median), 2),
                   robust_z = round(robust_z, 1)) %>%
  dplyr::arrange(dplyr::desc(abs(robust_z)))

print(outlier_flags, n = Inf)
write_csv(outlier_flags, file.path(tab_dir, "02_outlier_flags_to_check.csv"))
