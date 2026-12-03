# scripts/12_slope_variance_random_regression_Voje_comparison.R
# Variation in static allometric slopes among species and populations, compared
# with Voje et al. (2014). For each trait pair with an advertisement trait as
# predictor, a random regression
#   yc ~ xc + (1 + xc | species/population)
# with x centred within population (static slopes) and y centred on its mean.
# The SDs of the random slopes give the among-species and among-population SDs;
# sd_total = sqrt(SD_species^2 + SD_population^2), with parametric bootstrap CIs.
# Voje et al. (2014): SD 0.07 among populations and 0.27 among species.
# Also writes Table S11 (OLS slope per population, SE, n and R2) and Fig S1.

#* Loads options and datasets ####
source("scripts/00_setup.R")

log_morph <- read.csv(file.path(clean_dir, "all_species_log_morph.csv"),
                      stringsAsFactors = FALSE)

#* Settings ####
n_boot          <- 500   # bootstrap simulations per trait pair
voje_sd_pop     <- 0.07  # Voje et al. 2014: among populations within species
voje_sd_species <- 0.27  # Voje et al. 2014: among species

#* Check: each population name belongs to one species ####
shared_pops <- log_morph %>%
  dplyr::distinct(species, population) %>%
  dplyr::count(population, name = "n_species") %>%
  dplyr::filter(n_species > 1)
print(shared_pops)
stopifnot(nrow(shared_pops) == 0)

#* Species with two or more populations
multipop_species <- log_morph %>%
  dplyr::distinct(species, population) %>%
  dplyr::count(species, name = "n_pop") %>%
  dplyr::filter(n_pop >= 2)
print(multipop_species)

#* Trait pairs (predictor always an advertisement trait) ####
all_traits_direct <- c(advertisement_traits_direct, corolla_fit_traits_direct,
                       reproductive_fit_traits_direct)

directed_pairs <- expand.grid(predictor = advertisement_traits_direct,
                              response  = all_traits_direct,
                              stringsAsFactors = FALSE) %>%
  dplyr::filter(predictor != response) %>%
  dplyr::mutate(slope_type3 = dplyr::case_when(
    response %in% advertisement_traits_direct ~ "advertisement_on_advertisement",
    response %in% corolla_fit_traits_direct   ~ "corolla_fit_on_advertisement",
    response %in% reproductive_fit_traits_direct ~ "reproductive_fit_on_advertisement"
  ))
stopifnot(nrow(directed_pairs) == 10)

#* Data for one trait pair: x centred within population, y on the overall mean ####
prep_pair <- function(predictor, response) {
  log_morph %>%
    dplyr::transmute(species, population,
                     x     = .data[[paste0("log_", predictor)]],
                     log_y = .data[[paste0("log_", response)]]) %>%
    dplyr::filter(is.finite(x), is.finite(log_y)) %>%
    dplyr::group_by(population) %>%
    dplyr::filter(dplyr::n() >= n_min_flowers) %>%
    dplyr::mutate(xc = x - mean(x)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(yc = log_y - mean(log_y))
}

f_main <- yc ~ xc + (1 + xc | species/population)

#* SDs of the random slopes ####
slope_sds_lmer <- function(m) {
  vc <- as.data.frame(lme4::VarCorr(m))
  vc <- vc[!is.na(vc$var1) & vc$var1 == "xc" & is.na(vc$var2), ]
  pick <- function(g) {
    v <- vc$sdcor[vc$grp == g]
    if (length(v) == 1) v else NA_real_
  }
  c(species = pick("species"), population = pick("population:species"))
}

#* Model per trait pair ####
fit_pair <- function(predictor, response, slope_type3) {
  message("Fitting ", response, " ~ ", predictor)
  d <- prep_pair(predictor, response)
  m <- lme4::lmer(f_main, data = d, REML = TRUE,
                  control = lme4::lmerControl(optimizer = "bobyqa"))
  sds <- slope_sds_lmer(m)
  fe  <- summary(m)$coefficients["xc", ]

  # parametric bootstrap CIs for the slope SDs and their total
  stat_fun <- function(fit) {
    s <- slope_sds_lmer(fit)
    c(s, total = sqrt(sum(s^2, na.rm = TRUE)))
  }
  b <- suppressWarnings(suppressMessages(
    lme4::bootMer(m, stat_fun, nsim = n_boot, type = "parametric", seed = 1)))
  q <- apply(b$t, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)

  n_pop_per_sp <- d %>% dplyr::distinct(species, population) %>% dplyr::count(species)

  tibble::tibble(
    predictor_trait    = predictor,
    response_trait     = response,
    slope_type3        = slope_type3,
    n_flowers          = nrow(d),
    n_species          = dplyr::n_distinct(d$species),
    n_pop              = dplyr::n_distinct(d$population),
    n_species_multipop = sum(n_pop_per_sp$n >= 2),
    mean_slope         = unname(fe["Estimate"]),
    mean_slope_se      = unname(fe["Std. Error"]),
    sd_species         = unname(sds["species"]),
    sd_species_lwr     = q[1, 1],
    sd_species_upr     = q[2, 1],
    sd_pop             = unname(sds["population"]),
    sd_pop_lwr         = q[1, 2],
    sd_pop_upr         = q[2, 2],
    sd_total           = sqrt(sds[["species"]]^2 + sds[["population"]]^2),
    sd_total_lwr       = q[1, 3],
    sd_total_upr       = q[2, 3],
    sd_resid           = sigma(m),
    singular           = lme4::isSingular(m)
  )
}

sd_by_pair <- purrr::pmap_dfr(
  list(directed_pairs$predictor, directed_pairs$response, directed_pairs$slope_type3),
  fit_pair
) %>%
  dplyr::mutate(slope_type3 = factor(slope_type3, levels = slope_type3_levels))

print(sd_by_pair, n = Inf, width = Inf)

#* Summary per slope type ####
sd_by_type <- sd_by_pair %>%
  dplyr::group_by(slope_type3) %>%
  dplyr::summarise(
    n_pairs         = dplyr::n(),
    mean_slope      = mean(mean_slope),
    sd_species_mean = mean(sd_species),
    sd_species_min  = min(sd_species),
    sd_species_max  = max(sd_species),
    sd_pop_mean     = mean(sd_pop),
    sd_pop_min      = min(sd_pop),
    sd_pop_max      = max(sd_pop),
    sd_total_mean   = mean(sd_total),
    sd_total_lwr_min = min(sd_total_lwr),
    sd_total_upr_max = max(sd_total_upr),
    sd_total_min    = min(sd_total),
    sd_total_max    = max(sd_total),
    .groups = "drop"
  ) %>%
  dplyr::mutate(voje_sd_species = voje_sd_species,
                voje_sd_pop     = voje_sd_pop)

print(sd_by_type, width = Inf)

#* Fig S1: total SD of slopes vs Voje et al. (2014) ####
#* (many fits are singular, so only the total SD is shown)
sd_plot <- sd_by_pair %>%
  dplyr::mutate(
    pair = paste(trait_labels_cv[response_trait], "~", trait_labels_cv[predictor_trait]),
    slope_type3 = factor(slope_type3, levels = slope_type3_levels)
  )

p_sd <- ggplot(sd_plot, aes(x = sd_total, y = reorder(pair, sd_total), colour = slope_type3)) +
  geom_vline(xintercept = voje_sd_species, linetype = "dashed", colour = "grey40") +
  annotate("text", x = voje_sd_species, y = -Inf, label = "Voje et al. (2014)",
           hjust = -0.05, vjust = -0.6, size = 5, colour = "grey30") +
  geom_errorbar(aes(xmin = sd_total_lwr, xmax = sd_total_upr), width = 0,
                orientation = "y", linewidth = 0.9, na.rm = TRUE) +
  geom_point(size = 4) +
  scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels,
                      name = NULL) +
  guides(colour = guide_legend(ncol = 1)) +
  labs(x = "SD of allometric slope", y = NULL) +
  theme_classic() +
  theme(legend.position = "bottom",
        axis.title = element_text(size = 18),
        axis.text = element_text(size = 16),
        legend.text = element_text(size = 16),
        legend.justification = "center")

p_sd

ggsave(file.path(fig_dir, "figS1_slope_SD_vs_Voje.png"),
       plot = p_sd, width = 9, height = 7, units = "in", dpi = 300, bg = "white")

#* Table S11: OLS slope per population ####
ols_one_pair <- function(predictor, response, slope_type3) {
  log_morph %>%
    dplyr::transmute(species, population,
                     x = .data[[paste0("log_", predictor)]],
                     y = .data[[paste0("log_", response)]]) %>%
    dplyr::filter(is.finite(x), is.finite(y)) %>%
    dplyr::group_by(species, population) %>%
    dplyr::filter(dplyr::n() >= n_min_flowers) %>%
    dplyr::summarise(
      n   = dplyr::n(),
      fit = list(summary(stats::lm(y ~ x))),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      slope     = purrr::map_dbl(fit, ~ .x$coefficients["x", "Estimate"]),
      std.error = purrr::map_dbl(fit, ~ .x$coefficients["x", "Std. Error"]),
      r2        = purrr::map_dbl(fit, ~ .x$r.squared),
      predictor_trait = predictor,
      response_trait  = response,
      slope_type3     = slope_type3
    ) %>%
    dplyr::select(-fit)
}

slopes_supp <- purrr::pmap_dfr(
  list(directed_pairs$predictor, directed_pairs$response, directed_pairs$slope_type3),
  ols_one_pair
) %>%
  dplyr::mutate(slope_type3 = factor(slope_type3, levels = slope_type3_levels)) %>%
  dplyr::arrange(species, population, slope_type3, predictor_trait, response_trait) %>%
  dplyr::transmute(Species = species, Population = population,
                   `Trait type` = slope_type3,
                   Predictor = predictor_trait, Response = response_trait,
                   n, Slope = round(slope, 3), SE = round(std.error, 3),
                   R2 = round(r2, 2))

#* Summary per trait pair ####
slopes_supp_summary <- slopes_supp %>%
  dplyr::group_by(`Trait type`, Predictor, Response) %>%
  dplyr::summarise(
    `N populations` = dplyr::n(),
    `N species`     = dplyr::n_distinct(Species),
    `Median slope`  = median(Slope),
    `Slope IQR`     = sprintf("%.2f to %.2f", quantile(Slope, 0.25), quantile(Slope, 0.75)),
    `Median SE`     = median(SE),
    `Median R2`     = median(R2),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    sd_by_pair %>% dplyr::transmute(Predictor = predictor_trait, Response = response_trait,
                                    `Model mean slope` = mean_slope,
                                    `Model SE` = mean_slope_se,
                                    `SD total` = sd_total),
    by = c("Predictor", "Response")) %>%
  dplyr::mutate(dplyr::across(where(is.numeric) & !dplyr::starts_with("N "), ~ round(.x, 2)))

print(slopes_supp_summary, width = Inf)

#* Save ####
write_csv(sd_by_pair,     file.path(tab_dir, "12_slope_SD_by_pair.csv"))
write_csv(sd_by_type,     file.path(tab_dir, "12_slope_SD_by_type.csv"))
write_csv(slopes_supp,    file.path(tab_dir, "S11_slopes_per_population.csv"))
write_csv(slopes_supp_summary, file.path(tab_dir, "12_S_slopes_summary.csv"))
