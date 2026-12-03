# scripts/03_allometric_relationships.R
# 1. OLS slopes (log y ~ log x) per population for all pairs of the six measured
#    traits (populations with >= n_min_flowers flowers for the pair).
# 2. Slopes with an advertisement trait as predictor, grouped in three slope
#    types (advertisement, corolla fit and reproductive fit ~ advertisement):
#    slope ~ slope type + (1 | species/population), with sensitivity analyses.
# 3. Slope = r x (SD_y / SD_x): correlation vs relative variation.
# 4. Floral shape as covariate.
# 5. CV per trait and population. Figures 2B and 3.

source("scripts/00_setup.R")

log_morph <- read.csv(file.path(clean_dir, "all_species_log_morph.csv"),
                      stringsAsFactors = FALSE)

# Flower shape (four classes) and tubular vs non-tubular
flower_shapes <- read.csv(file.path(clean_dir, "flower_shape_classification.csv"),
                          stringsAsFactors = FALSE) %>%
  dplyr::select(species, flower_shape) %>%
  dplyr::mutate(
    flower_shape = factor(flower_shape, levels = c(
      "actinomorphic_tubular", "zygomorphic_tubular",
      "actinomorphic_open",    "zygomorphic_complex"
    )),
    corolla_tube = factor(
      dplyr::if_else(grepl("tubular", flower_shape), "tubular", "non_tubular"),
      levels = c("non_tubular", "tubular")
    )
  )

all_traits_to_use <- c(advertisement_traits_direct, corolla_fit_traits_direct,
                       reproductive_fit_traits_direct)

# 1. OLS slopes per population, all trait pairs ####
trait_pairs <- expand.grid(predictor = all_traits_to_use,
                           response  = all_traits_to_use,
                           stringsAsFactors = FALSE) %>%
  dplyr::filter(predictor != response)

run_species_pop_lm <- function(predictor, response) {
  log_morph %>%
    dplyr::transmute(species, genus, family, population,
                     x = .data[[paste0("log_", predictor)]],
                     y = .data[[paste0("log_", response)]]) %>%
    dplyr::filter(is.finite(x), is.finite(y)) %>%
    dplyr::group_by(species, genus, family, population) %>%
    dplyr::filter(dplyr::n() >= n_min_flowers) %>%
    dplyr::summarise(
      n        = dplyr::n(),
      fit      = list(summary(stats::lm(y ~ x))),
      r        = stats::cor(x, y),
      sd_ratio = stats::sd(y) / stats::sd(x),
      .groups  = "drop"
    ) %>%
    dplyr::mutate(
      predictor_trait = predictor,
      response_trait  = response,
      slope     = purrr::map_dbl(fit, ~ .x$coefficients["x", "Estimate"]),
      std.error = purrr::map_dbl(fit, ~ .x$coefficients["x", "Std. Error"]),
      p.value   = purrr::map_dbl(fit, ~ .x$coefficients["x", "Pr(>|t|)"]),
      r2        = purrr::map_dbl(fit, ~ .x$r.squared)
    ) %>%
    dplyr::select(-fit)
}

allometric_slopes <- purrr::pmap_dfr(trait_pairs, run_species_pop_lm)

cat("Populations with >=", n_min_flowers, "flowers in at least one pair:",
    dplyr::n_distinct(allometric_slopes$population), "\n")

write_csv(allometric_slopes, file.path(clean_dir, "allometric_slopes.csv"))

# 2. Slopes on advertisement traits ####
slopes_directed <- allometric_slopes %>%
  dplyr::filter(predictor_trait %in% advertisement_traits_direct) %>%
  dplyr::mutate(
    slope_type3 = dplyr::case_when(
      response_trait %in% advertisement_traits_direct    ~ "advertisement_on_advertisement",
      response_trait %in% corolla_fit_traits_direct      ~ "corolla_fit_on_advertisement",
      response_trait %in% reproductive_fit_traits_direct ~ "reproductive_fit_on_advertisement"
    ),
    slope_type3 = factor(slope_type3, levels = slope_type3_levels)
  ) %>%
  dplyr::left_join(flower_shapes, by = "species")

cat("Slopes:", nrow(slopes_directed), "from",
    dplyr::n_distinct(slopes_directed$population), "populations of",
    dplyr::n_distinct(slopes_directed$species), "species\n")
print(table(slopes_directed$slope_type3))

write_csv(slopes_directed, file.path(tab_dir, "03_slopes_directed_raw.csv"))

slopes_directed_summary <- slopes_directed %>%
  dplyr::group_by(slope_type3) %>%
  dplyr::summarise(n_slopes = dplyr::n(),
                   n_pops   = dplyr::n_distinct(population),
                   mean_slope   = mean(slope), sd_slope = sd(slope),
                   median_slope = median(slope),
                   median_r2    = median(r2), .groups = "drop")
print(slopes_directed_summary)
write_csv(slopes_directed_summary, file.path(tab_dir, "03_slopes_directed_summary.csv"))

# Main model
lm_dir3 <- lmer(slope ~ slope_type3 + (1 | species/population), data = slopes_directed)
anova_dir3 <- as.data.frame(anova(lm_dir3))
print(anova_dir3)

emm_dir3 <- emmeans(lm_dir3, pairwise ~ slope_type3, adjust = "tukey")
print(emm_dir3)

r2_dir3 <- r.squaredGLMM(lm_dir3)
print(r2_dir3)

# Variance components as % of total (fixed effects, random effects, residual)
vc_dir3 <- as.data.frame(VarCorr(lm_dir3))
vc_dir3 <- vc_dir3[is.na(vc_dir3$var2), c("grp", "vcov")]
var_fixed_dir3 <- var(as.vector(fixef(lm_dir3) %*% t(getME(lm_dir3, "X"))))
vc_dir3 <- rbind(data.frame(grp = "fixed effects", vcov = var_fixed_dir3), vc_dir3)
vc_dir3$pct <- round(100 * vc_dir3$vcov / sum(vc_dir3$vcov), 1)
print(vc_dir3)

# Sensitivity: slopes weighted by 1/SE^2
slopes_directed <- slopes_directed %>%
  dplyr::mutate(w_prec = (1 / std.error^2) / mean(1 / std.error^2))
lm_dir3_w <- lmer(slope ~ slope_type3 + (1 | species/population),
                  data = slopes_directed, weights = w_prec)
anova_dir3_w <- as.data.frame(anova(lm_dir3_w))
emm_dir3_w   <- emmeans(lm_dir3_w, pairwise ~ slope_type3, adjust = "tukey")
print(anova_dir3_w); print(emm_dir3_w)

# Sensitivity: random-effect structure
lm_dir3_sp  <- lmer(slope ~ slope_type3 + (1 | species),    data = slopes_directed)
lm_dir3_pop <- lmer(slope ~ slope_type3 + (1 | population), data = slopes_directed)

model_summary <- function(m) {
  a <- as.data.frame(anova(m))
  e <- as.data.frame(emmeans(m, ~ slope_type3))
  data.frame(F = a["slope_type3", "F value"], p = a["slope_type3", "Pr(>F)"],
             singular = isSingular(m),
             emm_adv = e$emmean[1], emm_corolla_fit = e$emmean[2],
             emm_reproductive_fit = e$emmean[3])
}

re_sensitivity <- dplyr::bind_rows(
  "species/population (main)" = model_summary(lm_dir3),
  "species only"              = model_summary(lm_dir3_sp),
  "population only"           = model_summary(lm_dir3_pop),
  .id = "random_structure")
print(re_sensitivity)

# Sensitivity: one population per species
# The model is refitted for every combination of one population per species.
pops_per_species <- slopes_directed %>%
  dplyr::distinct(species, population) %>%
  dplyr::count(species, name = "n_pops")
print(table(n_pops = pops_per_species$n_pops))
print(pops_per_species %>% dplyr::filter(n_pops > 1))

multi_pop_species <- pops_per_species %>%
  dplyr::filter(n_pops > 1) %>%
  dplyr::pull(species)
single_pop_keep <- slopes_directed %>%
  dplyr::distinct(species, population) %>%
  dplyr::filter(!species %in% multi_pop_species)
multi_pop_options <- slopes_directed %>%
  dplyr::distinct(species, population) %>%
  dplyr::filter(species %in% multi_pop_species)
pop_combinations <- expand.grid(split(multi_pop_options$population, multi_pop_options$species),
                                stringsAsFactors = FALSE)
cat("Combinations of one population per species:", nrow(pop_combinations), "\n")

one_pop_results <- purrr::map_dfr(seq_len(nrow(pop_combinations)), function(i) {
  pops_keep <- dplyr::bind_rows(
    single_pop_keep,
    data.frame(species    = names(pop_combinations),
               population = unlist(pop_combinations[i, ], use.names = FALSE))
  )
  df_one <- slopes_directed %>%
    dplyr::semi_join(pops_keep, by = c("species", "population"))
  m_one <- lmer(slope ~ slope_type3 + (1 | species), data = df_one)
  a_one <- as.data.frame(anova(m_one))
  e_one <- as.data.frame(emmeans(m_one, ~ slope_type3))
  c_one <- as.data.frame(pairs(emmeans(m_one, ~ slope_type3), adjust = "tukey"))
  data.frame(combination          = i,
             n_pops               = dplyr::n_distinct(df_one$population),
             F                    = a_one["slope_type3", "F value"],
             p                    = a_one["slope_type3", "Pr(>F)"],
             emm_adv              = e_one$emmean[1],
             emm_corolla_fit      = e_one$emmean[2],
             emm_reproductive_fit = e_one$emmean[3],
             p_adv_vs_cfit        = c_one$p.value[1],
             p_adv_vs_rfit        = c_one$p.value[2],
             p_cfit_vs_rfit       = c_one$p.value[3])
})

one_pop_summary <- one_pop_results %>%
  dplyr::summarise(
    n_combinations = dplyr::n(),
    dplyr::across(c(emm_adv, emm_corolla_fit, emm_reproductive_fit),
                  list(min = min, max = max)),
    max_p_type           = max(p),
    prop_adv_gt_cfit_sig = mean(p_adv_vs_cfit < 0.05),
    prop_adv_gt_rfit_sig = mean(p_adv_vs_rfit < 0.05),
    prop_cfit_rfit_ns    = mean(p_cfit_vs_rfit >= 0.05)
  )
print(t(one_pop_summary))

# 3. Slope = r x SD ratio ####
slope_decomposition <- slopes_directed %>%
  dplyr::group_by(slope_type3) %>%
  dplyr::summarise(n_slopes        = dplyr::n(),
                   median_slope    = median(slope),
                   median_r        = median(r),
                   median_sd_ratio = median(sd_ratio),
                   median_r2       = median(r2), .groups = "drop")
print(slope_decomposition)

# The product of the two reciprocal advertisement slopes equals r^2
recip_check <- slopes_directed %>%
  dplyr::filter(slope_type3 == "advertisement_on_advertisement") %>%
  dplyr::group_by(species, population) %>%
  dplyr::filter(dplyr::n() == 2) %>%
  dplyr::summarise(product = prod(slope), r2 = mean(r2), .groups = "drop")
cat("Median product of reciprocal advertisement slopes:", round(median(recip_check$product), 3),
    "| median r2:", round(median(recip_check$r2), 3), "\n")

# Tables
write_csv(anova_dir3 %>% rownames_to_column("term"),
          file.path(tab_dir, "03_anova_directed_3level.csv"))
write_csv(as.data.frame(emm_dir3$emmeans), file.path(tab_dir, "03_emmeans_directed_3level.csv"))
write_csv(as.data.frame(emm_dir3$contrasts), file.path(tab_dir, "03_contrasts_directed_3level.csv"))
write_csv(as.data.frame(r2_dir3), file.path(tab_dir, "03_r2_directed_3level.csv"))
write_csv(vc_dir3, file.path(tab_dir, "03_variance_components_directed_3level.csv"))
write_csv(anova_dir3_w %>% rownames_to_column("term"),
          file.path(tab_dir, "03_anova_directed_3level_weighted.csv"))
write_csv(as.data.frame(emm_dir3_w$emmeans), file.path(tab_dir, "03_emmeans_directed_3level_weighted.csv"))
write_csv(re_sensitivity, file.path(tab_dir, "03_random_structure_sensitivity.csv"))
write_csv(one_pop_results, file.path(tab_dir, "03_sensitivity_one_population_per_species.csv"))
write_csv(one_pop_summary, file.path(tab_dir, "03_sensitivity_one_population_per_species_summary.csv"))
write_csv(slope_decomposition, file.path(tab_dir, "03_slope_decomposition_by_type.csv"))

# 4. Floral shape (slopes) ####
# F-tests from REML fits, AIC from ML fits
slopes_shape_data <- slopes_directed %>% dplyr::filter(!is.na(flower_shape))

lm_slopes_shape_fixed <- lmer(slope ~ slope_type3 + flower_shape + (1 | species/population),
                              data = slopes_shape_data)
lm_slopes_tube_fixed  <- lmer(slope ~ slope_type3 + corolla_tube + (1 | species/population),
                              data = slopes_shape_data)
anova_slopes_shape <- as.data.frame(anova(lm_slopes_shape_fixed))["flower_shape", ]
anova_slopes_tube  <- as.data.frame(anova(lm_slopes_tube_fixed))["corolla_tube", ]
emm_slopes_tube    <- as.data.frame(emmeans(lm_slopes_tube_fixed, ~ corolla_tube))
print(anova_slopes_shape); print(anova_slopes_tube); print(emm_slopes_tube)

lm_slopes_baseline_ml     <- lmer(slope ~ slope_type3 + (1 | species/population),
                                  data = slopes_shape_data, REML = FALSE)
lm_slopes_shape_fixed_ml  <- lmer(slope ~ slope_type3 + flower_shape + (1 | species/population),
                                  data = slopes_shape_data, REML = FALSE)
lm_slopes_shape_random_ml <- lmer(slope ~ slope_type3 + (1 | species/population) + (1 | flower_shape),
                                  data = slopes_shape_data, REML = FALSE)
lm_slopes_tube_fixed_ml   <- lmer(slope ~ slope_type3 + corolla_tube + (1 | species/population),
                                  data = slopes_shape_data, REML = FALSE)
lm_slopes_tube_random_ml  <- lmer(slope ~ slope_type3 + (1 | species/population) + (1 | corolla_tube),
                                  data = slopes_shape_data, REML = FALSE)
aic_slopes_shape <- AIC(lm_slopes_baseline_ml, lm_slopes_shape_fixed_ml, lm_slopes_shape_random_ml,
                        lm_slopes_tube_fixed_ml, lm_slopes_tube_random_ml)
aic_slopes_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                           "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                           "Tubular vs non-tubular (random intercept)")
aic_slopes_shape$model <- "Core trait-type model (slopes)"
aic_slopes_shape$dAIC  <- aic_slopes_shape$AIC - aic_slopes_shape$AIC[1]
print(aic_slopes_shape)

write_csv(aic_slopes_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "03_aic_slopes_shape_tube.csv"))
write_csv(dplyr::bind_rows(anova_slopes_shape, anova_slopes_tube) %>%
            dplyr::mutate(model = "Core trait-type model (slopes)") %>%
            rownames_to_column("term"),
          file.path(tab_dir, "03_anova_slopes_shape_tube.csv"))
write_csv(emm_slopes_tube %>% dplyr::mutate(model = "Core trait-type model (slopes)"),
          file.path(tab_dir, "03_emmeans_slopes_corolla_tube.csv"))

# 5. CV per trait and population ####
combined_clean <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"),
                           stringsAsFactors = FALSE)

cv_data <- combined_clean %>%
  tidyr::pivot_longer(dplyr::all_of(trait_levels_direct),
                      names_to = "trait", values_to = "value") %>%
  dplyr::filter(!is.na(value)) %>%
  dplyr::group_by(species, population, trait) %>%
  dplyr::summarise(n = dplyr::n(), CV = sd(value) / mean(value), .groups = "drop") %>%
  dplyr::filter(n >= n_min_flowers) %>%
  dplyr::mutate(
    trait      = factor(trait, levels = trait_levels_direct),
    trait_type = factor(trait_type_map[as.character(trait)], levels = trait_type_levels)
  ) %>%
  dplyr::left_join(flower_shapes, by = "species")

lmm_cv <- lmer(CV ~ trait + (1 | species/population), data = cv_data)
anova_cv <- as.data.frame(anova(lmm_cv))
print(anova_cv)
emm_cv <- emmeans(lmm_cv, ~ trait)
cld_cv <- as.data.frame(cld(emm_cv, Letters = letters, adjust = "tukey")) %>%
  dplyr::mutate(trait = factor(trait, levels = trait_levels_direct))
print(cld_cv)

# Floral shape (CV)
cv_shape_data <- cv_data %>% dplyr::filter(!is.na(flower_shape))

lmm_cv_shape_fixed <- lmer(CV ~ trait + flower_shape + (1 | species/population), data = cv_shape_data)
lmm_cv_tube_fixed  <- lmer(CV ~ trait + corolla_tube + (1 | species/population), data = cv_shape_data)
anova_cv_shape <- as.data.frame(anova(lmm_cv_shape_fixed))["flower_shape", ]
anova_cv_tube  <- as.data.frame(anova(lmm_cv_tube_fixed))["corolla_tube", ]
print(anova_cv_shape); print(anova_cv_tube)

lmm_cv_baseline_ml     <- lmer(CV ~ trait + (1 | species/population),
                               data = cv_shape_data, REML = FALSE)
lmm_cv_shape_fixed_ml  <- lmer(CV ~ trait + flower_shape + (1 | species/population),
                               data = cv_shape_data, REML = FALSE)
lmm_cv_shape_random_ml <- lmer(CV ~ trait + (1 | species/population) + (1 | flower_shape),
                               data = cv_shape_data, REML = FALSE)
lmm_cv_tube_fixed_ml   <- lmer(CV ~ trait + corolla_tube + (1 | species/population),
                               data = cv_shape_data, REML = FALSE)
lmm_cv_tube_random_ml  <- lmer(CV ~ trait + (1 | species/population) + (1 | corolla_tube),
                               data = cv_shape_data, REML = FALSE)
aic_cv_shape <- AIC(lmm_cv_baseline_ml, lmm_cv_shape_fixed_ml, lmm_cv_shape_random_ml,
                    lmm_cv_tube_fixed_ml, lmm_cv_tube_random_ml)
aic_cv_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                       "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                       "Tubular vs non-tubular (random intercept)")
aic_cv_shape$model <- "Core trait model (CV)"
aic_cv_shape$dAIC  <- aic_cv_shape$AIC - aic_cv_shape$AIC[1]
print(aic_cv_shape)

write_csv(aic_cv_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "03_aic_CV_shape_tube.csv"))
write_csv(dplyr::bind_rows(anova_cv_shape, anova_cv_tube) %>%
            dplyr::mutate(model = "Core trait model (CV)") %>%
            rownames_to_column("term"),
          file.path(tab_dir, "03_anova_CV_shape_tube.csv"))
write_csv(anova_cv %>% rownames_to_column("term"), file.path(tab_dir, "03_anova_CV_trait.csv"))
write_csv(cld_cv, file.path(tab_dir, "03_emmeans_CV_trait.csv"))

# Figures ####
p_type_label <- fmt_p(anova_dir3["slope_type3", "Pr(>F)"])
mean_slopes_dir3 <- as.data.frame(emm_dir3$emmeans) %>%
  dplyr::select(slope_type3, mean_slope = emmean)

# Fig 2B: slopes drawn as lines through the origin
p_fan_zero_directed3 <- ggplot(slopes_directed, aes(color = slope_type3)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "black", linewidth = 0.8) +
  geom_segment(aes(x = -1, xend = 1, y = -slope, yend = slope),
               alpha = 0.04, linewidth = 0.4) +
  geom_segment(data = mean_slopes_dir3,
               aes(x = -1, xend = 1, y = -mean_slope, yend = mean_slope),
               linewidth = 1.8) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  annotate("text", x = 0.01, y = Inf,
           label = paste0("LMM: slope ~ slope type + (1|species/population)",
                          "\nSlope type: ", p_type_label,
                          "\nR²m = ", round(r2_dir3[1, "R2m"], 2),
                          ", R²c = ", round(r2_dir3[1, "R2c"], 2)),
           hjust = 0, vjust = 1.2, size = 4) +
  scale_color_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_y_continuous(breaks = c(0.25, 0.5, 0.75, 1)) +
  guides(color = guide_legend(nrow = 2)) +
  theme_classic() +
  theme(legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 12), axis.title = element_text(size = 14),
        axis.text = element_text(size = 12)) +
  labs(x = "log(advertisement trait)", y = "log(response trait)")

ggsave(file.path(fig_dir, "fig2B_directed_slopes_3level_zero.png"),
       plot = p_fan_zero_directed3, width = 7.2, height = 6, units = "in", dpi = 300)

# Fig 3A: slopes by slope type
cld_dir3 <- as.data.frame(cld(emmeans(lm_dir3, ~ slope_type3), Letters = letters,
                              adjust = "tukey"))

# letters in the order of the x axis (first group = "a")
cld_dir3 <- cld_dir3 %>%
  dplyr::arrange(slope_type3) %>%
  dplyr::mutate(.group = trimws(.group))
old_letters <- unique(unlist(strsplit(paste(cld_dir3$.group, collapse = ""), "")))
letter_map  <- setNames(letters[seq_along(old_letters)], old_letters)
cld_dir3$.group <- vapply(strsplit(cld_dir3$.group, ""),
                          function(x) paste(sort(letter_map[x]), collapse = ""),
                          character(1))
print(cld_dir3 %>% dplyr::select(slope_type3, emmean, .group))

p_box_fig3 <- ggplot(slopes_directed, aes(x = slope_type3, y = slope, fill = slope_type3)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1.2, aes(colour = slope_type3)) +
  geom_text(data = cld_dir3, aes(x = slope_type3, label = trimws(.group)),
            y = max(slopes_directed$slope) + 0.1, inherit.aes = FALSE, size = 6.5) +
  annotate("text", x = 0.5, y = Inf,
           label = paste0("LMM: slope ~ slope type + (1|species/population)\nSlope type: ",
                          p_type_label),
           hjust = 0, vjust = 1.2, size = 5.5) +
  scale_fill_manual(values = slope_type3_colors) +
  scale_colour_manual(values = slope_type3_colors) +
  scale_x_discrete(labels = slope_type3_labels_wrap) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 16), axis.text.y = element_text(size = 16),
        axis.title = element_text(size = 18), legend.position = "none") +
  labs(x = NULL, y = "Allometric slope (OLS, log-log)")

# Fig 3B: CV by trait
whisker_tops <- cv_data %>%
  dplyr::group_by(trait) %>%
  dplyr::summarise(whisker_top = boxplot.stats(CV)$stats[5], .groups = "drop")
cld_cv_plot <- cld_cv %>% dplyr::left_join(whisker_tops, by = "trait")

p_cv <- ggplot(cv_data, aes(x = trait, y = CV, fill = trait_type, colour = trait_type)) +
  geom_jitter(position = position_jitter(width = 0.2), alpha = 0.4, size = 1.5) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, colour = "black") +
  geom_text(data = cld_cv_plot,
            aes(x = trait, y = whisker_top + 0.015, label = trimws(.group)),
            inherit.aes = FALSE, size = 6.5) +
  annotate("text", x = 0.5, y = Inf,
           label = paste0("LMM: CV ~ trait + (1|species/population)\nTrait: ",
                          fmt_p(anova_cv["trait", "Pr(>F)"])),
           hjust = 0, vjust = 1.2, size = 5.5) +
  scale_x_discrete(labels = trait_labels_cv) +
  scale_fill_manual(values = trait_type_colors, labels = trait_type_labels) +
  scale_colour_manual(values = trait_type_colors, labels = trait_type_labels) +
  labs(x = NULL, y = "CV", fill = NULL, colour = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 16),
        axis.text.y = element_text(size = 16), axis.title = element_text(size = 18),
        legend.position = "bottom",
        legend.text = element_text(size = 16, margin = margin(r = 15)))

fig3 <- cowplot::plot_grid(p_box_fig3, NULL, p_cv, ncol = 3,
                           labels = c("A", "", "B"), label_size = 20,
                           rel_widths = c(1, 0.05, 1))
ggsave(file.path(fig_dir, "fig3_slopes_CV.png"),
       plot = fig3, width = 14, height = 7, units = "in", dpi = 300)
