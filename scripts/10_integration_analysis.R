# scripts/10_integration_analysis.R
# Floral integration and modularity per population (log traits from 02).
# - Integration: relative eigenvalue variance of the correlation matrix (INT,
#   corrected for sample size: INT - 1/n) and Hansen-Houle i, on the five traits
#   measured in all flowers (opening diameter excluded). Table S12.
# - Modularity: covariance ratio (CR, geomorph::modularity.test) for the three
#   trait groups; tubular species (Table S7) and non-tubular species with the raw
#   opening diameter (Table S8).
# - INT and CR vs pollinator groups, altitude, principal pollinator, visitation
#   share, ecoregion and flower shape (Tables S9, S10).
# Only populations with >= n_min_flowers_cov complete flowers.

#* Setup ####
source("scripts/00_setup.R")

library(geomorph)

log_morph <- read.csv(file.path(clean_dir, "all_species_log_morph.csv"), stringsAsFactors = FALSE)

#* Traits and trait groups ####
traits <- c("log_height_corolla", "log_width_corolla",
            "log_diameter_opening", "log_flower_length",
            "log_dist_to_anther", "log_dist_to_stigma")

module_map <- c(
  log_height_corolla   = "advertisement",
  log_width_corolla    = "advertisement",
  log_diameter_opening = "corolla_fit",
  log_flower_length    = "corolla_fit",
  log_dist_to_anther   = "reproductive_fit",
  log_dist_to_stigma   = "reproductive_fit"
)

#* Populations with enough flowers ####
pop_n <- log_morph %>%
  group_by(species, population) %>%
  summarise(n = n(), .groups = "drop")

keep_pops <- pop_n %>% filter(n >= n_min_flowers_cov)

#* Integration (INT) ####
#* Five traits measured in all flowers (opening diameter only in tubular ones)
traits_int <- setdiff(traits, "log_diameter_opening")

#* Flowers with missing values are dropped; populations missing a whole trait get NA
int_one_pop <- function(df, trait_set = traits_int) {
  mat <- df %>% dplyr::select(any_of(trait_set)) %>% tidyr::drop_na()
  p <- ncol(mat)
  if (p < length(trait_set) || nrow(mat) < n_min_flowers_cov) {
    return(tibble(INT = NA_real_, INT_raw = NA_real_, n_traits = p, n_complete = nrow(mat)))
  }
  if (any(apply(mat, 2, var) == 0)) {
    return(tibble(INT = NA_real_, INT_raw = NA_real_, n_traits = p, n_complete = nrow(mat)))
  }
  R <- cor(mat)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  # variance of the eigenvalues relative to its maximum (p - 1)
  INT_raw <- (sum((ev - 1)^2) / p) / (p - 1)
  # expected value without integration is about 1/n
  INT <- INT_raw - 1 / nrow(mat)
  tibble(INT = INT, INT_raw = INT_raw, n_traits = p, n_complete = nrow(mat))
}

integration_pop <- log_morph %>%
  semi_join(keep_pops, by = c("species", "population")) %>%
  group_by(species, population) %>%
  group_modify(~ int_one_pop(.x, traits_int)) %>%
  ungroup() %>%
  left_join(pop_n, by = c("species", "population"))

print(summary(integration_pop$INT))
cat("populations with a valid INT:", sum(!is.na(integration_pop$INT)),
    "of", nrow(integration_pop), "\n")
print(count(filter(integration_pop, !is.na(INT)), n_traits))

#* Hansen-Houle integration index i ####
#* (log traits, so the covariance matrix is approximately mean-standardised)
library(evolvability)

hh_i_one_pop <- function(df, trait_set = traits_int) {
  mat <- df %>% dplyr::select(any_of(trait_set)) %>% tidyr::drop_na()
  p <- ncol(mat)
  if (p < length(trait_set) || nrow(mat) < n_min_flowers_cov) {
    return(tibble(i = NA_real_))
  }
  if (any(apply(mat, 2, var) == 0)) {
    return(tibble(i = NA_real_))
  }
  ev_means <- evolvabilityMeans(cov(mat))
  tibble(i = ev_means[["i_mean"]])
}

hh_i_pop <- log_morph %>%
  semi_join(keep_pops, by = c("species", "population")) %>%
  group_by(species, population) %>%
  group_modify(~ hh_i_one_pop(.x, traits_int)) %>%
  ungroup()

print(summary(hh_i_pop$i))

#* Table S12 ####
S12_integration <- integration_pop %>%
  filter(!is.na(INT)) %>%
  left_join(hh_i_pop, by = c("species", "population")) %>%
  transmute(Species = species, Population = population,
            n = n_complete, INT_raw = round(INT_raw, 3), INT_corrected = round(INT, 3),
            i = round(i * 100, 1)) %>%
  arrange(Species, Population)
write_csv(S12_integration, file.path(tab_dir, "S12_integration_by_species_population.csv"))

write_csv(integration_pop,
          file.path(tab_dir, "10_integration_per_population.csv"))

#* INT vs Hansen-Houle i ####
int_vs_hh <- integration_pop %>%
  dplyr::select(species, population, INT) %>%
  left_join(hh_i_pop, by = c("species", "population")) %>%
  filter(!is.na(INT), !is.na(i))

cat("\n=== INT vs Hansen-Houle i ===\n")
cat("populations compared:", nrow(int_vs_hh), "\n")
print(cor.test(int_vs_hh$INT, int_vs_hh$i, method = "pearson"))

write_csv(int_vs_hh, file.path(tab_dir, "10_integration_INT_vs_HansenHoule_i.csv"))

#* Modularity (CR) ####
#* Tubular species: opening diameter available in log_morph
shape_class <- log_morph %>%
  group_by(species) %>%
  summarise(has_od = any(!is.na(log_diameter_opening)), .groups = "drop") %>%
  mutate(shape = ifelse(has_od, "tubular", "non_tubular"))

#* CR for one population (flowers centred on the population mean)
cr_one_group <- function(df, trait_set, part) {
  if ("population" %in% names(df)) {
    df <- df %>%
      dplyr::group_by(population) %>%
      dplyr::mutate(dplyr::across(all_of(trait_set), ~ .x - mean(.x, na.rm = TRUE))) %>%
      dplyr::ungroup()
  }
  mat <- df %>% dplyr::select(all_of(trait_set)) %>% tidyr::drop_na()
  if (nrow(mat) < 15) return(tibble(CR = NA_real_, p_value = NA_real_, n_ind = nrow(mat)))
  if (any(apply(mat, 2, var) == 0)) return(tibble(CR = NA_real_, p_value = NA_real_, n_ind = nrow(mat)))
  ct <- modularity.test(as.matrix(mat), partition.gp = part, iter = 999, print.progress = FALSE)
  tibble(CR = as.numeric(ct$CR), p_value = as.numeric(ct$P.value), n_ind = nrow(mat))
}

#* CR for a set of species: test of mean CR vs 1, table and figure
run_cr_block <- function(species_set, trait_set, label) {
  part <- factor(module_map[trait_set], levels = c("advertisement", "corolla_fit", "reproductive_fit"))
  part <- droplevels(part)
  dat  <- log_morph %>%
    filter(species %in% species_set) %>%
    dplyr::select(species, population, all_of(trait_set))

  set.seed(1)
  cr_population <- dat %>%
    group_by(species, population) %>%
    group_modify(~ cr_one_group(.x, trait_set, part)) %>%
    ungroup()

  cat("\n===", label, ": CR per population ===\n")
  print(summary(cr_population$CR)); print(cr_population, n = Inf)
  pop_vals <- cr_population$CR[!is.na(cr_population$CR)]
  cat("\n===", label, ": t-test CR vs 1 ===\n")
  print(t.test(pop_vals, mu = 1))

  write_csv(cr_population, file.path(tab_dir, paste0("10_modularity_CR_by_population_", label, ".csv")))

  # dot plot (population added to the label for species with several populations)
  n_pop_per_sp <- cr_population %>%
    filter(!is.na(CR)) %>%
    count(species, name = "n_pops")

  cr_dot_df <- cr_population %>%
    filter(!is.na(CR)) %>%
    left_join(n_pop_per_sp, by = "species") %>%
    mutate(sig = ifelse(p_value < 0.05, "p < 0.05", "n.s."),
           lab = ifelse(n_pops > 1, paste0(species, " (", population, ")"), species),
           lab = reorder(lab, CR))

  fig_cr_dot <- ggplot(cr_dot_df, aes(x = CR, y = lab)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_point(aes(shape = sig), size = 3) +
    scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 1), name = NULL) +
    labs(x = "Covariance ratio (CR)", y = NULL) +
    theme_classic() +
    theme(
      axis.text.y  = element_text(size = 11),
      axis.text.x  = element_text(size = 16),
      axis.title   = element_text(size = 17),
      legend.text  = element_text(size = 13)
    )
  print(fig_cr_dot)
  ggsave(file.path(fig_dir, paste0("fig_CR_by_species_population_dot_", label, ".png")),
         plot = fig_cr_dot, width = 6.5, height = 5.5, dpi = 300, bg = "white")

  # Tables S7 (tubular) and S8 (non-tubular)
  prefix <- ifelse(label == "tubular", "S7", "S8")
  cr_table <- cr_population %>%
    filter(!is.na(CR)) %>%
    arrange(CR) %>%
    transmute(Species = species, Population = population, n = n_ind,
              CR = round(CR, 2), `p-value` = fmt_p3(p_value))
  write_csv(cr_table, file.path(tab_dir, paste0(prefix, "_modularity_CR_by_species_population_", label, ".csv")))

  invisible(list(population = cr_population))
}

#* Tubular species ####
sp_tub    <- shape_class %>% filter(shape == "tubular")     %>% pull(species)
sp_nontub <- shape_class %>% filter(shape == "non_tubular") %>% pull(species)

cr_tub    <- run_cr_block(sp_tub,    traits,    "tubular")

#* Non-tubular species ####
#* Opening diameter was measured but set to NA in 01; take it from the raw files
csv_files <- fs::dir_ls(path = file.path(raw_dir, "RAW_Yungas_2023_2024"), glob = "*.csv")

raw_od <- purrr::map_dfr(csv_files, function(f) {
  readr::read_csv(f, show_col_types = FALSE, na = c("", "NA")) %>%
    janitor::clean_names() %>%
    dplyr::mutate(species = as.character(get_species_from_filename(f)),
                  population = as.character(population),
                  patch = as.character(patch),
                  plant = as.character(plant),
                  flower = as.character(flower),
                  diameter_opening = suppressWarnings(readr::parse_number(as.character(diameter_opening)))) %>%
    dplyr::select(species, population, patch, plant, flower, diameter_opening)
}) %>%
  fix_names() %>%
  dplyr::mutate(log_diameter_opening_raw = log(diameter_opening))

#* some flowers have repeated rows or missing patch/plant numbers: average them
raw_od <- raw_od %>%
  dplyr::group_by(species, population, patch, plant, flower) %>%
  dplyr::summarise(log_diameter_opening_raw = mean(log_diameter_opening_raw, na.rm = TRUE),
                   .groups = "drop")

log_morph <- log_morph %>%
  dplyr::mutate(dplyr::across(c(patch, plant, flower), as.character)) %>%
  dplyr::left_join(
    raw_od %>% dplyr::select(species, population, patch, plant, flower, log_diameter_opening_raw),
    by = c("species", "population", "patch", "plant", "flower")
  ) %>%
  dplyr::mutate(log_diameter_opening = dplyr::coalesce(log_diameter_opening, log_diameter_opening_raw))

cr_nontub_deNA <- run_cr_block(sp_nontub, traits, "non_tubular_deNA")

#* INT vs number of pollinator groups ####
pollinators <- read.csv(file.path(clean_dir, "pollinators_clean.csv"),
                        stringsAsFactors = FALSE)

#* per species and population (some sites have two focal species)
n_groups_sp_pop <- pollinators %>%
  dplyr::filter(!is.na(pollinator_group), pollinator_group != "") %>%
  dplyr::mutate(species    = as.character(species_abundant),
                population = as.character(population)) %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(n_groups = dplyr::n_distinct(pollinator_group[visitation_rate > 0]),
                   .groups = "drop")

int_poll <- integration_pop %>%
  dplyr::filter(!is.na(INT)) %>%
  dplyr::inner_join(n_groups_sp_pop,
                    by = c("species", "population"),
                    relationship = "one-to-one")

#* populations without pollinator data
unmatched <- integration_pop %>%
  dplyr::filter(!is.na(INT)) %>%
  dplyr::anti_join(n_groups_sp_pop, by = c("species", "population"))

cat("\n=== INT vs pollinator group richness ===\n")
cat("populations with INT:", sum(!is.na(integration_pop$INT)),
    "| matched to pollinator data:", nrow(int_poll),
    "| unmatched:", nrow(unmatched), "\n")
if (nrow(unmatched) > 0) print(dplyr::select(unmatched, species, population))

mod_int <- lmerTest::lmer(INT ~ n_groups + (1 | species), data = int_poll)

if (isSingular(mod_int)) mod_int <- lm(INT ~ n_groups, data = int_poll)   # if the species variance is 0
print(summary(mod_int))
print(anova(mod_int))

#* Figure
fig_int_poll <- ggplot(int_poll, aes(x = n_groups, y = INT)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, colour = "black", fill = "grey80", alpha = 0.3) +
  labs(x = "Number of pollinator groups", y = "Integration (INT)") +
  theme_classic() +
  theme(
    axis.text   = element_text(size = 16),
    axis.title  = element_text(size = 17)
  )
print(fig_int_poll)
ggsave(file.path(fig_dir, "fig_INT_vs_n_groups.png"),
       plot = fig_int_poll, width = 6, height = 5, dpi = 300, bg = "white")

write_csv(int_poll, file.path(tab_dir, "10_integration_vs_n_groups.csv"))

#* INT vs altitude ####
#* mean altitude per population
alt_sp_pop <- log_morph %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(mean_altitude = mean(altitude, na.rm = TRUE), .groups = "drop")

int_alt <- integration_pop %>%
  dplyr::filter(!is.na(INT)) %>%
  dplyr::left_join(alt_sp_pop, by = c("species", "population")) %>%
  dplyr::filter(!is.na(mean_altitude)) %>%
  dplyr::mutate(mean_altitude_scaled = as.numeric(scale(mean_altitude)))

cat("\n=== INT vs altitude ===\n")
cat("populations with INT + altitude:", nrow(int_alt), "\n")

mod_int_alt <- lmerTest::lmer(INT ~ mean_altitude_scaled + (1 | species), data = int_alt)
if (isSingular(mod_int_alt)) mod_int_alt <- lm(INT ~ mean_altitude_scaled, data = int_alt)
print(summary(mod_int_alt))
print(anova(mod_int_alt))

#* GAM to check for a non-linear effect
gam_int_alt <- mgcv::gam(INT ~ s(mean_altitude, k = 4, bs = "cs"), data = int_alt)
cat("\n--- GAM sensitivity: INT ~ s(altitude) ---\n")
print(summary(gam_int_alt))

write_csv(int_alt, file.path(tab_dir, "10_integration_vs_altitude.csv"))

#* CR vs altitude (exploratory) ####
cr_alt <- dplyr::bind_rows(
  tubular          = cr_tub$population,
  non_tubular_deNA = cr_nontub_deNA$population,
  .id = "block"
) %>%
  dplyr::filter(!is.na(CR)) %>%
  dplyr::left_join(alt_sp_pop, by = c("species", "population")) %>%
  dplyr::filter(!is.na(mean_altitude))

cat("\n=== CR vs altitude (exploratory) ===\n")
for (b in unique(cr_alt$block)) {
  d <- dplyr::filter(cr_alt, block == b)
  cat("\n---", b, "| n =", nrow(d), "---\n")
  print(summary(lm(CR ~ mean_altitude, data = d))$coefficients)
  print(cor.test(d$CR, d$mean_altitude, method = "pearson"))
}

write_csv(cr_alt, file.path(tab_dir, "10_modularity_CR_vs_altitude.csv"))

#* CR vs number of pollinator groups (exploratory) ####
cr_ng <- cr_alt %>%
  dplyr::select(block, species, population, CR, n_ind) %>%
  dplyr::inner_join(n_groups_sp_pop, by = c("species", "population"),
                    relationship = "one-to-one")

cat("\n=== CR vs pollinator group richness (exploratory) ===\n")
for (b in unique(cr_ng$block)) {
  d <- dplyr::filter(cr_ng, block == b)
  cat("\n---", b, "| n =", nrow(d), "---\n")
  if (nrow(d) >= 4) {
    print(summary(lm(CR ~ n_groups, data = d))$coefficients)
    print(cor.test(d$CR, d$n_groups))
  } else {
    cat("too few matched populations to test\n")
  }
}

write_csv(cr_ng, file.path(tab_dir, "10_modularity_CR_vs_n_groups.csv"))

#* models for Table S9
mod_cr_ng_tub    <- lm(CR ~ n_groups, data = dplyr::filter(cr_ng, block == "tubular"))
mod_cr_ng_nontub <- lm(CR ~ n_groups, data = dplyr::filter(cr_ng, block == "non_tubular_deNA"))

#* Hansen-Houle i vs number of pollinator groups ####
i_poll <- int_poll %>%
  dplyr::inner_join(hh_i_pop, by = c("species", "population"))
mod_i <- lmerTest::lmer(i ~ n_groups + (1 | species), data = i_poll)
print(anova(mod_i))

#* Example of low and high integration (PCA of two populations) ####
plot_pca_example <- function(sp, pop, trait_set = traits_int) {
  df <- log_morph %>%
    dplyr::filter(species == sp, population == pop) %>%
    dplyr::select(dplyr::all_of(trait_set)) %>%
    tidyr::drop_na()

  pca <- prcomp(df, scale. = TRUE)
  scores <- as.data.frame(pca$x[, 1:2])

  int_val <- integration_pop %>%
    dplyr::filter(species == sp, population == pop) %>%
    dplyr::pull(INT) %>% round(3)

  ggplot(scores, aes(x = PC1, y = PC2)) +
    geom_point(size = 2.5, alpha = 0.7, colour = "#2a78d6") +
    stat_ellipse(colour = "black", linetype = "dashed") +
    coord_equal() +
    theme_classic() +
    labs(title = paste0(gsub("_", " ", sp), " (", pop, ")\nINT = ", int_val),
         x = "PC1", y = "PC2")
}

p_low  <- plot_pca_example("Miconia_stenostachya",   "Sandillani-Chairo_2")
p_high <- plot_pca_example("Clinopodium_bolivianum", "Camino_a_Palca_2")

p_int_example <- plot_grid(p_low, p_high, ncol = 2, labels = c("A", "B"))
p_int_example

#* INT vs principal pollinator (exploratory) ####
dominant_poll <- pollinators %>%
  dplyr::filter(!is.na(pollinator_group), pollinator_group != "", visitation_rate > 0) %>%
  dplyr::mutate(species = as.character(species_abundant), population = as.character(population)) %>%
  dplyr::group_by(species, population) %>%
  dplyr::slice_max(visitation_rate, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::select(species, population, dominant_pollinator = pollinator_group)

int_dom <- int_poll %>%
  dplyr::left_join(dominant_poll, by = c("species", "population")) %>%
  dplyr::filter(!is.na(dominant_pollinator), !dominant_pollinator %in% c("Ants", "Beetles")) %>%
  dplyr::mutate(dominant_pollinator = droplevels(factor(dominant_pollinator)))

cat("\n=== INT ~ principal pollinator ===\n")
print(table(int_dom$dominant_pollinator))
mod_int_dom <- lm(INT ~ dominant_pollinator, data = int_dom)
print(anova(mod_int_dom))

write_csv(int_dom, file.path(tab_dir, "10_integration_vs_dominant_pollinator.csv"))

#* INT vs visitation share of each pollinator group (exploratory) ####
poll_pct_int <- pollinators %>%
  dplyr::mutate(species = as.character(species_abundant), population = as.character(population)) %>%
  dplyr::group_by(species, population, pollinator_group) %>%
  dplyr::summarise(total_visits = sum(visitation_rate, na.rm = TRUE), .groups = "drop") %>%
  dplyr::group_by(species, population) %>%
  dplyr::mutate(visitation_pct = total_visits / sum(total_visits, na.rm = TRUE) * 100) %>%
  dplyr::ungroup() %>%
  dplyr::filter(visitation_pct > 0, !pollinator_group %in% c("Ants", "Beetles"))

int_pct <- int_poll %>%
  dplyr::inner_join(poll_pct_int, by = c("species", "population"))

cat("\n=== INT ~ visitation share, per pollinator group (exploratory) ===\n")
for (g in intersect(pollinator_group_levels, unique(int_pct$pollinator_group))) {
  d <- dplyr::filter(int_pct, pollinator_group == g)
  cat("\n---", g, "| n =", nrow(d), "---\n")
  if (nrow(d) >= 5) {
    print(cor.test(d$INT, d$visitation_pct, method = "pearson"))
  } else {
    cat("too few matched populations to test\n")
  }
}

write_csv(int_pct, file.path(tab_dir, "10_integration_vs_visitation_share.csv"))

#* INT vs ecoregion ####
ecoregion_sp_pop <- log_morph %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(eco_region = dplyr::first(eco_region), .groups = "drop")

int_eco <- int_poll %>%
  dplyr::left_join(ecoregion_sp_pop, by = c("species", "population")) %>%
  dplyr::filter(!is.na(eco_region)) %>%
  dplyr::mutate(eco_region = factor(eco_region))

cat("\n=== INT ~ eco_region (exploratory) ===\n")
print(table(int_eco$eco_region))
mod_int_eco <- lm(INT ~ eco_region, data = int_eco)
print(anova(mod_int_eco))

write_csv(int_eco, file.path(tab_dir, "10_integration_vs_ecoregion.csv"))

#* INT vs flower shape ####
int_shape <- int_poll %>%
  dplyr::left_join(shape_class, by = "species") %>%
  dplyr::filter(!is.na(shape))

cat("\n=== INT ~ flower shape (tubular vs non-tubular) ===\n")
print(table(int_shape$shape))
mod_int_shape <- lm(INT ~ shape, data = int_shape)
print(anova(mod_int_shape))
print(t.test(INT ~ shape, data = int_shape))

write_csv(int_shape, file.path(tab_dir, "10_integration_vs_flower_shape.csv"))

#* Tables S9 (F-tests) and S10 (correlations with visitation share) ####
S9_int_predictors <- tibble::tribble(
  ~Model,                                     ~NumDF, ~DenDF, ~`F value`, ~`p-value`,
  "Pollinator group richness (n_groups)",      1,      anova(mod_int)[1, "DenDF"],      anova(mod_int)[1, "F value"],       anova(mod_int)[1, "Pr(>F)"],
  "Altitude",                                  1,      mod_int_alt$df.residual,          summary(mod_int_alt)$fstatistic[["value"]], anova(mod_int_alt)[1, "Pr(>F)"],
  "Principal pollinator identity",             anova(mod_int_dom)[1, "Df"], anova(mod_int_dom)[2, "Df"], anova(mod_int_dom)[1, "F value"], anova(mod_int_dom)[1, "Pr(>F)"],
  "Eco-region",                                anova(mod_int_eco)[1, "Df"], anova(mod_int_eco)[2, "Df"], anova(mod_int_eco)[1, "F value"], anova(mod_int_eco)[1, "Pr(>F)"],
  "Flower shape (tubular vs non-tubular)",     1,      anova(mod_int_shape)[2, "Df"],    anova(mod_int_shape)[1, "F value"], anova(mod_int_shape)[1, "Pr(>F)"],
  "Hansen-Houle i ~ pollinator group richness", 1,     anova(mod_i)[1, "DenDF"],          anova(mod_i)[1, "F value"],         anova(mod_i)[1, "Pr(>F)"],
  "CR (tubular) ~ pollinator group richness",  1,      mod_cr_ng_tub$df.residual,        anova(mod_cr_ng_tub)[1, "F value"], anova(mod_cr_ng_tub)[1, "Pr(>F)"],
  "CR (non-tubular) ~ pollinator group richness", 1,   mod_cr_ng_nontub$df.residual,     anova(mod_cr_ng_nontub)[1, "F value"], anova(mod_cr_ng_nontub)[1, "Pr(>F)"]
) %>%
  dplyr::mutate(
    DenDF     = round(as.numeric(DenDF), 1),
    `F value` = round(as.numeric(`F value`), 3),
    `p-value` = fmt_p3(`p-value`)
  )

write_csv(S9_int_predictors, file.path(tab_dir, "S9_integration_vs_predictors_Ftests.csv"))

S10_visitation <- purrr::map_dfr(intersect(pollinator_group_levels, unique(int_pct$pollinator_group)), function(g) {
  d <- dplyr::filter(int_pct, pollinator_group == g)
  if (nrow(d) < 5) {
    return(tibble::tibble(`Pollinator group` = g, n = nrow(d), df = NA_real_,
                          r = NA_real_, `p-value` = NA_character_))
  }
  ct <- cor.test(d$INT, d$visitation_pct, method = "pearson")
  tibble::tibble(`Pollinator group` = g, n = nrow(d), df = unname(ct$parameter),
                 r = unname(ct$estimate), `p-value` = fmt_p3(ct$p.value))
}) %>%
  dplyr::mutate(r = round(as.numeric(r), 3))

write_csv(S10_visitation, file.path(tab_dir, "S10_integration_vs_visitation_share.csv"))

ggsave(file.path(fig_dir, "integration_PCA_example.png"),
       p_int_example, width = 10, height = 5, dpi = 300, bg = "white")
