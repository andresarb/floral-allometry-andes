# scripts/04.1_allometry_vs_altitude.R
# Effect of altitude on allometric slopes (slopes from 03):
#   slope ~ altitude + slope type + (1 | species/population)
#   slope ~ altitude * slope type + (1 | species/population)
# AIC comparison with the null model (ML fits) and floral shape as covariate.

source("scripts/00_setup.R")

combined_clean <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"),
                           stringsAsFactors = FALSE)

altitude_data <- combined_clean %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(mean_altitude = mean(altitude, na.rm = TRUE), .groups = "drop")

#* Slopes from 03 ####
slopes_directed <- read.csv(file.path(tab_dir, "03_slopes_directed_raw.csv"),
                            stringsAsFactors = FALSE) %>%
  dplyr::mutate(
    slope_type3  = factor(slope_type3, levels = slope_type3_levels),
    flower_shape = factor(flower_shape, levels = c(
      "actinomorphic_tubular", "zygomorphic_tubular",
      "actinomorphic_open",    "zygomorphic_complex")),
    corolla_tube = factor(corolla_tube, levels = c("non_tubular", "tubular"))
  )

slopes_alt <- slopes_directed %>%
  dplyr::left_join(altitude_data, by = c("species", "population")) %>%
  dplyr::mutate(mean_altitude_scaled = as.numeric(scale(mean_altitude)))
stopifnot(!anyNA(slopes_alt$mean_altitude))

#* Models ####
lm_alt     <- lmer(slope ~ mean_altitude_scaled + slope_type3 + (1 | species/population),
                   data = slopes_alt)
lm_alt_int <- lmer(slope ~ mean_altitude_scaled * slope_type3 + (1 | species/population),
                   data = slopes_alt)
anova_alt     <- as.data.frame(anova(lm_alt))
anova_alt_int <- as.data.frame(anova(lm_alt_int))
print(anova_alt); print(anova_alt_int)

#* Altitude trend per slope type
trends_alt <- as.data.frame(emtrends(lm_alt_int, ~ slope_type3, var = "mean_altitude_scaled"))
print(trends_alt)

#* AIC vs null model (ML)
lm_null_ml    <- lmer(slope ~ slope_type3 + (1 | species/population),
                      data = slopes_alt, REML = FALSE)
lm_alt_ml     <- lmer(slope ~ mean_altitude_scaled + slope_type3 + (1 | species/population),
                      data = slopes_alt, REML = FALSE)
lm_alt_int_ml <- lmer(slope ~ mean_altitude_scaled * slope_type3 + (1 | species/population),
                      data = slopes_alt, REML = FALSE)
aic_alt <- AIC(lm_null_ml, lm_alt_ml, lm_alt_int_ml)
aic_alt$model <- c("null: trait type", "+ altitude", "+ altitude x trait type")
aic_alt$dAIC  <- aic_alt$AIC - aic_alt$AIC[1]
print(aic_alt)

r2_alt <- r.squaredGLMM(lm_alt)

#* Floral shape ####
#* F-tests from REML fits, AIC from ML fits
lm_alt_shape_data <- slopes_alt %>% dplyr::filter(!is.na(flower_shape))

lm_alt_shape_fixed <- lmer(slope ~ mean_altitude_scaled + slope_type3 + flower_shape + (1 | species/population),
                         data = lm_alt_shape_data)
lm_alt_tube_fixed  <- lmer(slope ~ mean_altitude_scaled + slope_type3 + corolla_tube + (1 | species/population),
                         data = lm_alt_shape_data)

lm_alt_baseline_ml     <- lmer(slope ~ mean_altitude_scaled + slope_type3 + (1 | species/population),
                             data = lm_alt_shape_data, REML = FALSE)
lm_alt_shape_fixed_ml  <- lmer(slope ~ mean_altitude_scaled + slope_type3 + flower_shape + (1 | species/population),
                             data = lm_alt_shape_data, REML = FALSE)
lm_alt_shape_random_ml <- lmer(slope ~ mean_altitude_scaled + slope_type3 + (1 | species/population) + (1 | flower_shape),
                             data = lm_alt_shape_data, REML = FALSE)
lm_alt_tube_fixed_ml   <- lmer(slope ~ mean_altitude_scaled + slope_type3 + corolla_tube + (1 | species/population),
                             data = lm_alt_shape_data, REML = FALSE)
lm_alt_tube_random_ml  <- lmer(slope ~ mean_altitude_scaled + slope_type3 + (1 | species/population) + (1 | corolla_tube),
                             data = lm_alt_shape_data, REML = FALSE)

aic_shape <- AIC(lm_alt_baseline_ml, lm_alt_shape_fixed_ml, lm_alt_shape_random_ml,
                 lm_alt_tube_fixed_ml, lm_alt_tube_random_ml)
aic_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                    "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                    "Tubular vs non-tubular (random intercept)")
aic_shape$model <- "Altitude model (slopes)"
aic_shape$dAIC  <- aic_shape$AIC - aic_shape$AIC[1]
anova_shape <- dplyr::bind_rows(
  as.data.frame(anova(lm_alt_shape_fixed))["flower_shape", ],
  as.data.frame(anova(lm_alt_tube_fixed))["corolla_tube", ]) %>%
  dplyr::mutate(model = "Altitude model (slopes)")
#* Altitude x corolla tube
lm_alt_tube_int <- lmer(slope ~ mean_altitude_scaled * corolla_tube + slope_type3 +
                          (1 | species/population), data = lm_alt_shape_data)
anova_shape <- dplyr::bind_rows(
  anova_shape,
  as.data.frame(anova(lm_alt_tube_int))["mean_altitude_scaled:corolla_tube", ] %>%
    dplyr::mutate(model = "Altitude model (slopes)"))
print(aic_shape); print(anova_shape)

#* Save ####
write_csv(anova_alt %>% rownames_to_column("term"),
          file.path(tab_dir, "04.1_anova_altitude_type_directed.csv"))
write_csv(anova_alt_int %>% rownames_to_column("term"),
          file.path(tab_dir, "04.1_anova_altitude_type_interaction_directed.csv"))
write_csv(trends_alt, file.path(tab_dir, "04.1_emtrends_altitude_by_type.csv"))
write_csv(aic_alt, file.path(tab_dir, "04.1_aic_altitude_vs_null.csv"))
write_csv(as.data.frame(r2_alt), file.path(tab_dir, "04.1_r2_lmer_directed.csv"))
write_csv(aic_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "04.1_aic_slopes_shape_tube.csv"))
write_csv(anova_shape %>% rownames_to_column("term"),
          file.path(tab_dir, "04.1_anova_slopes_shape_tube.csv"))

#* Plot ####
plot_alt_dir <- ggplot(slopes_alt, aes(x = mean_altitude, y = slope,
                                       colour = slope_type3, fill = slope_type3)) +
  geom_point(alpha = 0.3, size = 1.5) +
  geom_smooth(method = "lm", alpha = 0.1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  annotate("text", x = -Inf, y = Inf,
           label = paste0("LMM: slope ~ altitude * trait type + (1|species/population)",
                          "\nAltitude: ", fmt_p(anova_alt["mean_altitude_scaled", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_alt_int["mean_altitude_scaled:slope_type3", "Pr(>F)"])),
           hjust = -0.02, vjust = 1.3, size = 3.5) +
  scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  guides(colour = guide_legend(nrow = 3), fill = guide_legend(nrow = 3)) +
  labs(x = "Altitude (m)", y = "Allometric slope", colour = NULL, fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom", axis.title = element_text(size = 15),
        axis.text = element_text(size = 13), legend.text = element_text(size = 12))

ggsave(file.path(fig_dir, "allometric_slopes_vs_altitude_directed.png"),
       plot = plot_alt_dir, width = 5, height = 6, units = "in", dpi = 300)
