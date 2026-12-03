# scripts/05_allometry_vs_altitude_ecoregion.R
# Effect of ecoregion on allometric slopes (slopes from 03):
#   slope ~ ecoregion + slope type + (1 | species/population)
#   slope ~ ecoregion * slope type + (1 | species/population)
# AIC comparison with the null model (ML fits) and floral shape as covariate.

source("scripts/00_setup.R")

combined_clean <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"),
                           stringsAsFactors = FALSE)

eco_levels <- c("submontane_forest", "humid_montane_forest", "cloud_forest",
                "dry_valley", "puna")
eco_labels <- c(
  "submontane_forest"    = "Submontane\nforest\n<1500m",
  "humid_montane_forest" = "Humid montane\nforest\n1501-2400m",
  "cloud_forest"         = "Cloud\nforest\n2401-3000m",
  "dry_valley"           = "Inter-Andean\ndry valley\n2200-3600m",
  "puna"                 = "Andean\npuna\n3001-4500m"
)

eco_region_data <- combined_clean %>%
  dplyr::group_by(species, population) %>%
  dplyr::summarise(eco_region = dplyr::first(eco_region), .groups = "drop")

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

slopes_eco <- slopes_directed %>%
  dplyr::left_join(eco_region_data, by = c("species", "population")) %>%
  dplyr::mutate(eco_region = factor(eco_region, levels = eco_levels))
stopifnot(!anyNA(slopes_eco$eco_region))
print(slopes_eco %>% dplyr::distinct(population, eco_region) %>% dplyr::count(eco_region))

#* Models ####
mod_eco     <- lmer(slope ~ eco_region + slope_type3 + (1 | species/population), data = slopes_eco)
mod_eco_int <- lmer(slope ~ eco_region * slope_type3 + (1 | species/population), data = slopes_eco)
anova_eco     <- as.data.frame(anova(mod_eco))
anova_eco_int <- as.data.frame(anova(mod_eco_int))
print(anova_eco); print(anova_eco_int)

emm_eco <- emmeans(mod_eco, pairwise ~ eco_region, adjust = "tukey")
print(emm_eco)

mod_null_ml    <- lmer(slope ~ slope_type3 + (1 | species/population),
                       data = slopes_eco, REML = FALSE)
mod_eco_ml     <- lmer(slope ~ eco_region + slope_type3 + (1 | species/population),
                       data = slopes_eco, REML = FALSE)
mod_eco_int_ml <- lmer(slope ~ eco_region * slope_type3 + (1 | species/population),
                       data = slopes_eco, REML = FALSE)
aic_eco <- AIC(mod_null_ml, mod_eco_ml, mod_eco_int_ml)
aic_eco$model <- c("null: trait type", "+ ecoregion", "+ ecoregion x trait type")
aic_eco$dAIC  <- aic_eco$AIC - aic_eco$AIC[1]
print(aic_eco)

r2_eco <- r.squaredGLMM(mod_eco)

#* Floral shape ####
#* F-tests from REML fits, AIC from ML fits
mod_eco_shape_data <- slopes_eco %>% dplyr::filter(!is.na(flower_shape))

mod_eco_shape_fixed <- lmer(slope ~ eco_region + slope_type3 + flower_shape + (1 | species/population),
                         data = mod_eco_shape_data)
mod_eco_tube_fixed  <- lmer(slope ~ eco_region + slope_type3 + corolla_tube + (1 | species/population),
                         data = mod_eco_shape_data)

mod_eco_baseline_ml     <- lmer(slope ~ eco_region + slope_type3 + (1 | species/population),
                             data = mod_eco_shape_data, REML = FALSE)
mod_eco_shape_fixed_ml  <- lmer(slope ~ eco_region + slope_type3 + flower_shape + (1 | species/population),
                             data = mod_eco_shape_data, REML = FALSE)
mod_eco_shape_random_ml <- lmer(slope ~ eco_region + slope_type3 + (1 | species/population) + (1 | flower_shape),
                             data = mod_eco_shape_data, REML = FALSE)
mod_eco_tube_fixed_ml   <- lmer(slope ~ eco_region + slope_type3 + corolla_tube + (1 | species/population),
                             data = mod_eco_shape_data, REML = FALSE)
mod_eco_tube_random_ml  <- lmer(slope ~ eco_region + slope_type3 + (1 | species/population) + (1 | corolla_tube),
                             data = mod_eco_shape_data, REML = FALSE)

aic_shape <- AIC(mod_eco_baseline_ml, mod_eco_shape_fixed_ml, mod_eco_shape_random_ml,
                 mod_eco_tube_fixed_ml, mod_eco_tube_random_ml)
aic_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                    "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                    "Tubular vs non-tubular (random intercept)")
aic_shape$model <- "Ecoregion model (slopes)"
aic_shape$dAIC  <- aic_shape$AIC - aic_shape$AIC[1]
anova_shape <- dplyr::bind_rows(
  as.data.frame(anova(mod_eco_shape_fixed))["flower_shape", ],
  as.data.frame(anova(mod_eco_tube_fixed))["corolla_tube", ]) %>%
  dplyr::mutate(model = "Ecoregion model (slopes)")
print(aic_shape); print(anova_shape)

#* Save ####
write_csv(anova_eco %>% rownames_to_column("term"), file.path(tab_dir, "05_anova_ecoregion_type.csv"))
write_csv(anova_eco_int %>% rownames_to_column("term"),
          file.path(tab_dir, "05_anova_ecoregion_type_interaction.csv"))
write_csv(as.data.frame(emm_eco$emmeans), file.path(tab_dir, "05_emmeans_ecoregion.csv"))
write_csv(as.data.frame(emm_eco$contrasts), file.path(tab_dir, "05_tukey_contrasts_ecoregion.csv"))
write_csv(aic_eco, file.path(tab_dir, "05_aic_ecoregion_vs_null.csv"))
write_csv(as.data.frame(r2_eco), file.path(tab_dir, "05_r2_lmer.csv"))
write_csv(aic_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "05_aic_slopes_shape_tube.csv"))
write_csv(anova_shape %>% rownames_to_column("term"),
          file.path(tab_dir, "05_anova_slopes_shape_tube.csv"))

#* Plot ####
boxplot_eco_region <- ggplot(slopes_eco, aes(x = eco_region, y = slope, fill = slope_type3)) +
  geom_jitter(aes(colour = slope_type3),
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
              alpha = 0.5, size = 2) +
  geom_boxplot(outlier.shape = NA, colour = "black", position = position_dodge(width = 0.8)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  annotate("text", x = 0.6, y = -Inf,
           label = paste0("LMM: slope ~ ecoregion * trait type + (1|species/population)",
                          "\nEcoregion: ", fmt_p(anova_eco["eco_region", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_eco_int["eco_region:slope_type3", "Pr(>F)"])),
           hjust = 0, vjust = -0.2, size = 3) +
  scale_x_discrete(labels = eco_labels) +
  scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  theme_classic() +
  theme(legend.position = "bottom", legend.text = element_text(size = 12),
        axis.text.x = element_text(size = 12), axis.title.y = element_text(size = 15)) +
  labs(x = NULL, y = "Allometric slope", fill = NULL, colour = NULL)

ggsave(file.path(fig_dir, "allometric_slopes_vs_eco_region.png"),
       plot = boxplot_eco_region, width = 8.5, height = 6, units = "in", dpi = 300)
