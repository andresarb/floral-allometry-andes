# scripts/07_trait_CV_vs_altitude_pollinators.R
# Within-population trait variation (CV) and generalisation:
#   1. CV ~ trait (Table 1)
#   2. CV ~ trait * altitude
#   3. CV ~ trait * number of pollinator groups
#   4. slope ~ slope type * number of pollinator groups (Fig 5)
# All models include (1 | species/population).

source("scripts/00_setup.R")

#* Load datasets ####
pollinators    <- read.csv(file.path(clean_dir, "pollinators_clean.csv"), stringsAsFactors = FALSE)
combined_clean <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"),
                           stringsAsFactors = FALSE)
slopes_directed <- read.csv(file.path(tab_dir, "03_slopes_directed_raw.csv"),
                            stringsAsFactors = FALSE) %>%
  dplyr::mutate(slope_type3 = factor(slope_type3, levels = slope_type3_levels))

flower_shapes <- read.csv(file.path(clean_dir, "flower_shape_classification.csv"),
                          stringsAsFactors = FALSE) %>%
  dplyr::select(species, flower_shape) %>%
  dplyr::mutate(
    flower_shape = factor(flower_shape, levels = c(
      "actinomorphic_tubular", "zygomorphic_tubular",
      "actinomorphic_open",    "zygomorphic_complex")),
    corolla_tube = factor(
      dplyr::if_else(grepl("tubular", flower_shape), "tubular", "non_tubular"),
      levels = c("non_tubular", "tubular"))
  )

#* Number of pollinator groups per population ####
poll_summary <- pollinators %>%
  dplyr::mutate(species = as.character(species_abundant), population = as.character(population)) %>%
  dplyr::filter(!pollinator_group %in% excluded_pollinator_groups) %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(n_pollinator_groups = dplyr::n_distinct(pollinator_group[visitation_rate > 0]),
                   .groups = "drop")

altitude_data <- combined_clean %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(altitude = mean(altitude, na.rm = TRUE), .groups = "drop")

#* CV per trait per population (n >= n_min_flowers) ####
cv_long <- combined_clean %>%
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
  dplyr::left_join(altitude_data, by = c("species", "population")) %>%
  dplyr::left_join(poll_summary,  by = c("species", "population")) %>%
  dplyr::left_join(flower_shapes, by = "species") %>%
  dplyr::mutate(altitude_scaled = as.numeric(scale(altitude)))

#* 1. CV among traits (Table 1) ####
lmm_cv_traits <- lmer(CV ~ trait + (1 | species/population), data = cv_long)
anova_cv_traits <- as.data.frame(anova(lmm_cv_traits))
print(anova_cv_traits)
cld_traits <- as.data.frame(cld(emmeans(lmm_cv_traits, ~ trait), Letters = letters,
                                adjust = "tukey")) %>%
  dplyr::mutate(trait = factor(trait, levels = trait_levels_direct)) %>%
  dplyr::arrange(trait)
print(cld_traits)

write_csv(anova_cv_traits %>% rownames_to_column("term"), file.path(tab_dir, "07_anova_CV_trait.csv"))
write_csv(cld_traits, file.path(tab_dir, "07_emmeans_CV_trait.csv"))

#* Table 1: raw medians, emmeans, Cresswell (1998) categories ####
cresswell_lookup <- tibble::tribble(
  ~trait,             ~cresswell_category,  ~cresswell_median,
  "height_corolla",   "advertising",        0.16,
  "width_corolla",    "advertising",        0.16,
  "diameter_opening", "vector matching",    0.13,
  "flower_length",    "vector matching",    0.13,
  "dist_to_anther",   "sexual dimensions",  0.11,
  "dist_to_stigma",   "sexual dimensions",  0.11
)
table1 <- cld_traits %>%
  dplyr::mutate(trait = as.character(trait)) %>%
  dplyr::select(trait, emmean, lower.CL, upper.CL, .group) %>%
  dplyr::left_join(cv_long %>% dplyr::mutate(trait = as.character(trait)) %>% dplyr::group_by(trait) %>%
                     dplyr::summarise(n = n(), raw_median = median(CV), .groups = "drop"), by = "trait") %>%
  dplyr::left_join(cresswell_lookup, by = "trait") %>%
  dplyr::mutate(trait = trait_labels_cv[trait]) %>%
  dplyr::select(trait, n, raw_median, emmean, lower.CL, upper.CL, .group,
                cresswell_category, cresswell_median)
print(table1)
cat("Median CV across all traits and populations:", round(median(cv_long$CV), 3), "\n")
write_csv(table1, file.path(tab_dir, "Table1_07_CV_raw_vs_emmeans_WITH_CRESSWELL.csv"))

#* Corolla length vs opening diameter within tubular populations ####
#* Same populations for both traits
cv_tubular_contrast <- cv_long %>%
  dplyr::filter(corolla_tube == "tubular",
                trait %in% c("flower_length", "diameter_opening")) %>%
  dplyr::group_by(species, population) %>%
  dplyr::filter(dplyr::n_distinct(trait) == 2) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(trait) %>%
  dplyr::summarise(n = dplyr::n(), raw_median = median(CV), .groups = "drop") %>%
  dplyr::mutate(trait = trait_labels_cv[as.character(trait)])
print(cv_tubular_contrast)
cv_length_by_tube <- cv_long %>%
  dplyr::filter(trait == "flower_length", !is.na(corolla_tube)) %>%
  dplyr::group_by(corolla_tube) %>%
  dplyr::summarise(n = dplyr::n(), raw_median = median(CV), .groups = "drop")
print(cv_length_by_tube)
write_csv(cv_tubular_contrast, file.path(tab_dir, "07_CV_length_vs_opening_tubular.csv"))
write_csv(cv_length_by_tube,   file.path(tab_dir, "07_CV_length_by_corolla_tube.csv"))

#* 2. CV ~ altitude ####
lmm_cv_alt <- lmer(CV ~ trait * altitude_scaled + (1 | species/population), data = cv_long)
anova_cv_alt <- as.data.frame(anova(lmm_cv_alt))
print(anova_cv_alt)
write_csv(anova_cv_alt %>% rownames_to_column("term"),
          file.path(tab_dir, "07_anova_CV_altitude_interaction.csv"))
write_csv(as.data.frame(emtrends(lmm_cv_alt, ~ trait, var = "altitude_scaled")),
          file.path(tab_dir, "07_emtrends_CV_altitude.csv"))

plot_CV_alt <- ggplot(cv_long, aes(x = altitude, y = CV, colour = trait_type, fill = trait_type)) +
  geom_point(size = 2, alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  annotate("text", x = Inf, y = Inf,
           label = paste0("LMM: CV ~ trait * altitude\n+ (1|species/population)",
                          "\nAltitude: ", fmt_p(anova_cv_alt["altitude_scaled", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_cv_alt["trait:altitude_scaled", "Pr(>F)"])),
           hjust = 1.05, vjust = 1.3, size = 3.5) +
  scale_colour_manual(values = trait_type_colors, labels = trait_type_labels) +
  scale_fill_manual(values = trait_type_colors, labels = trait_type_labels) +
  labs(x = "Altitude (m)", y = "CV", colour = NULL, fill = NULL) +
  theme_classic(base_size = 14) + theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "CV_vs_altitude.png"), plot_CV_alt, width = 5, height = 6, dpi = 300)

#* 3. CV ~ generalisation (number of pollinator groups) ####
cv_poll <- cv_long %>% dplyr::filter(!is.na(n_pollinator_groups))
cat("CV x pollinator data:", dplyr::n_distinct(cv_poll$population), "populations\n")

lmm_cv_poll <- lmer(CV ~ trait * n_pollinator_groups + (1 | species/population), data = cv_poll)
lmm_cv_poll_add <- lmer(CV ~ trait + n_pollinator_groups + (1 | species/population), data = cv_poll)
anova_cv_poll <- as.data.frame(anova(lmm_cv_poll))
print(anova_cv_poll)
print(summary(lmm_cv_poll_add)$coefficients["n_pollinator_groups", ])
trends_cv_poll <- as.data.frame(test(emtrends(lmm_cv_poll, ~ trait, var = "n_pollinator_groups")))
print(trends_cv_poll)

write_csv(anova_cv_poll %>% rownames_to_column("term"),
          file.path(tab_dir, "07_anova_CV_pollinator_continuous.csv"))
write_csv(as.data.frame(summary(lmm_cv_poll_add)$coefficients) %>% rownames_to_column("term"),
          file.path(tab_dir, "07_coefs_CV_pollinator_additive.csv"))
write_csv(trends_cv_poll, file.path(tab_dir, "07_emtrends_CV_pollinator.csv"))

#* 4. Allometric slopes ~ generalisation ####
slopes_poll <- slopes_directed %>%
  dplyr::inner_join(poll_summary, by = c("species", "population"))

lmm_slope_poll <- lmer(slope ~ slope_type3 * n_pollinator_groups + (1 | species/population),
                       data = slopes_poll)
anova_slope_poll <- as.data.frame(anova(lmm_slope_poll))
print(anova_slope_poll)
trends_slope_poll <- as.data.frame(test(emtrends(lmm_slope_poll, ~ slope_type3,
                                                 var = "n_pollinator_groups")))
print(trends_slope_poll)

write_csv(anova_slope_poll %>% rownames_to_column("term"),
          file.path(tab_dir, "07_anova_slopes_pollinator_continuous.csv"))
write_csv(trends_slope_poll, file.path(tab_dir, "07_emtrends_slopes_pollinator.csv"))

#* GAMs to check for non-linear effects ####
gam_slope_poll <- mgcv::gam(
  slope ~ slope_type3 + s(n_pollinator_groups, by = slope_type3, k = 4, bs = "cs") +
    s(species, bs = "re") + s(population, bs = "re"),
  data = slopes_poll %>% dplyr::mutate(species = factor(species), population = factor(population)),
  method = "REML")
gam_cv_poll <- mgcv::gam(
  CV ~ trait + s(n_pollinator_groups, by = trait_type, k = 4, bs = "cs") +
    s(species, bs = "re") + s(population, bs = "re"),
  data = cv_poll %>% dplyr::mutate(species = factor(species), population = factor(population)),
  method = "REML")
gam_tab <- dplyr::bind_rows(
  as.data.frame(summary(gam_slope_poll)$s.table) %>% rownames_to_column("term") %>%
    dplyr::mutate(model = "slope ~ s(n_groups, by = trait type) + RE"),
  as.data.frame(summary(gam_cv_poll)$s.table) %>% rownames_to_column("term") %>%
    dplyr::mutate(model = "CV ~ s(n_groups, by = trait type) + RE")) %>%
  dplyr::filter(!grepl("species|population", term))
print(gam_tab)
write_csv(gam_tab, file.path(tab_dir, "07_gam_pollinator_diversity_with_RE.csv"))

#* Floral shape ####
#* F-tests from REML fits, AIC from ML fits
cv_shape_data <- cv_poll %>% dplyr::filter(!is.na(flower_shape))

lmm_cv_shape_fixed <- lmer(CV ~ trait + n_pollinator_groups + flower_shape +
                             (1 | species/population), data = cv_shape_data)
lmm_cv_tube_fixed  <- lmer(CV ~ trait + n_pollinator_groups + corolla_tube +
                             (1 | species/population), data = cv_shape_data)

lmm_cv_baseline_ml     <- lmer(CV ~ trait + n_pollinator_groups + (1 | species/population),
                               data = cv_shape_data, REML = FALSE)
lmm_cv_shape_fixed_ml  <- lmer(CV ~ trait + n_pollinator_groups + flower_shape +
                                 (1 | species/population), data = cv_shape_data, REML = FALSE)
lmm_cv_shape_random_ml <- lmer(CV ~ trait + n_pollinator_groups + (1 | species/population) +
                                 (1 | flower_shape), data = cv_shape_data, REML = FALSE)
lmm_cv_tube_fixed_ml   <- lmer(CV ~ trait + n_pollinator_groups + corolla_tube +
                                 (1 | species/population), data = cv_shape_data, REML = FALSE)
lmm_cv_tube_random_ml  <- lmer(CV ~ trait + n_pollinator_groups + (1 | species/population) +
                                 (1 | corolla_tube), data = cv_shape_data, REML = FALSE)

aic_shape <- AIC(lmm_cv_baseline_ml, lmm_cv_shape_fixed_ml, lmm_cv_shape_random_ml,
                 lmm_cv_tube_fixed_ml, lmm_cv_tube_random_ml)
aic_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                    "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                    "Tubular vs non-tubular (random intercept)")
aic_shape$model <- "Generalisation model (CV)"
aic_shape$dAIC  <- aic_shape$AIC - aic_shape$AIC[1]
anova_shape <- dplyr::bind_rows(
  as.data.frame(anova(lmm_cv_shape_fixed))["flower_shape", ],
  as.data.frame(anova(lmm_cv_tube_fixed))["corolla_tube", ]) %>%
  dplyr::mutate(model = "Generalisation model (CV)")
print(aic_shape); print(anova_shape)
write_csv(aic_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "07_aic_CV_shape_tube.csv"))
write_csv(anova_shape %>% rownames_to_column("term"),
          file.path(tab_dir, "07_anova_CV_shape_tube.csv"))

#* Fig 5: slopes (A) and CV (B) ~ number of pollinator groups ####
#* LMM predictions with 95% CI; solid lines if the trend is significant
x_seq <- seq(min(slopes_poll$n_pollinator_groups), max(slopes_poll$n_pollinator_groups),
             length.out = 50)

pred_slope <- as.data.frame(emmeans(lmm_slope_poll, ~ slope_type3 | n_pollinator_groups,
                                    at = list(n_pollinator_groups = x_seq))) %>%
  dplyr::left_join(trends_slope_poll %>% dplyr::select(slope_type3, p.value), by = "slope_type3") %>%
  dplyr::mutate(linetype = ifelse(p.value < 0.05, "solid", "dashed"))

lmm_cv_poll_type <- lmer(CV ~ trait_type * n_pollinator_groups + (1 | species/population),
                         data = cv_poll)
trends_cv_type <- as.data.frame(test(emtrends(lmm_cv_poll_type, ~ trait_type,
                                              var = "n_pollinator_groups")))
pred_cv <- as.data.frame(emmeans(lmm_cv_poll_type, ~ trait_type | n_pollinator_groups,
                                 at = list(n_pollinator_groups = x_seq))) %>%
  dplyr::left_join(trends_cv_type %>% dplyr::select(trait_type, p.value), by = "trait_type") %>%
  dplyr::mutate(linetype = ifelse(p.value < 0.05, "solid", "dashed"))
write_csv(trends_cv_type, file.path(tab_dir, "07_emtrends_CV_pollinator_by_type.csv"))

p_slopes <- ggplot() +
  geom_jitter(data = slopes_poll, aes(x = n_pollinator_groups, y = slope, colour = slope_type3),
              width = 0.1, alpha = 0.4, size = 2.5) +
  geom_ribbon(data = pred_slope, aes(x = n_pollinator_groups, ymin = lower.CL, ymax = upper.CL,
                                     fill = slope_type3), alpha = 0.1) +
  geom_line(data = pred_slope, aes(x = n_pollinator_groups, y = emmean, colour = slope_type3,
                                   linetype = linetype), linewidth = 1.6) +
  scale_linetype_identity() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.8) +
  annotate("text", x = min(x_seq), y = Inf, hjust = 0, vjust = 1.2, size = 4.6,
           label = paste0("LMM: slope ~ slope type * n groups + (1|species/population)",
                          "\nn groups: ", fmt_p(anova_slope_poll["n_pollinator_groups", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_slope_poll["slope_type3:n_pollinator_groups", "Pr(>F)"]))) +
  scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_x_continuous(breaks = 1:max(slopes_poll$n_pollinator_groups)) +
  scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Number of pollinator groups", y = "Allometric slope", colour = NULL, fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom", axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        axis.line = element_line(linewidth = 0.8), axis.ticks = element_line(linewidth = 0.8),
        legend.text = element_text(size = 16, margin = margin(r = 6)),
        legend.key.width = unit(1.2, "cm")) +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1))

p_cv <- ggplot() +
  geom_jitter(data = cv_poll, aes(x = n_pollinator_groups, y = CV, colour = trait_type),
              width = 0.1, alpha = 0.4, size = 2.5) +
  geom_ribbon(data = pred_cv, aes(x = n_pollinator_groups, ymin = lower.CL, ymax = upper.CL,
                                  fill = trait_type), alpha = 0.1) +
  geom_line(data = pred_cv, aes(x = n_pollinator_groups, y = emmean, colour = trait_type,
                                linetype = linetype), linewidth = 1.6) +
  scale_linetype_identity() +
  annotate("text", x = min(x_seq), y = Inf, hjust = 0, vjust = 1.2, size = 4.6,
           label = paste0("LMM: CV ~ trait * n groups + (1|species/population)",
                          "\nn groups: ", fmt_p(anova_cv_poll["n_pollinator_groups", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_cv_poll["trait:n_pollinator_groups", "Pr(>F)"]))) +
  scale_colour_manual(values = trait_type_colors, labels = trait_type_labels) +
  scale_fill_manual(values = trait_type_colors, labels = trait_type_labels) +
  scale_x_continuous(breaks = 1:max(cv_poll$n_pollinator_groups)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Number of pollinator groups", y = "CV", colour = NULL, fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom", axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        axis.line = element_line(linewidth = 0.8), axis.ticks = element_line(linewidth = 0.8),
        legend.text = element_text(size = 16, margin = margin(r = 6)),
        legend.key.width = unit(1.2, "cm")) +
  guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1))

fig5 <- cowplot::plot_grid(p_slopes, p_cv, ncol = 2, labels = c("A", "B"), label_size = 22,
                           align = "hv", axis = "tblr")
ggsave(file.path(fig_dir, "fig5_slopes_CV_vs_n_pollinators.png"),
       fig5, width = 13, height = 7.5, units = "in", dpi = 300)
