# scripts/06.1_allometry_and_altitude_vs_pollinators.R
# 1. Pollinator visitation along the altitudinal gradient (Fig 1B): negative
#    binomial GAM of visits with log(observation time) as offset, one altitude
#    smooth per pollinator group and a population random effect. Records with
#    zero visits and ants/beetles are excluded.
# 2. Share of the visits made by each group vs altitude (beta-binomial GLM).
# 3. Allometric slopes vs principal pollinator (group with the highest
#    visitation rate in each population):
#    slope ~ principal pollinator * slope type + (1 | species/population).
# Crocosmia has different names in the morphology and pollinator files and is
# not included in the pollinator analyses.

#* Loads options and datasets ####
source("scripts/00_setup.R")

overview <- read.csv(file.path(clean_dir, "overview_clean.csv"), stringsAsFactors = TRUE) %>% clean_names()
pollinators <- read.csv(file.path(clean_dir, "pollinators_clean.csv"), stringsAsFactors = TRUE) %>%
  dplyr::mutate(pollinator_group = factor(pollinator_group, levels = pollinator_group_levels))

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

#* Prepare pollinator datasets ####
poll_summary <- pollinators %>%
  dplyr::mutate(
    species    = as.character(species_abundant),
    population = as.character(population)
  ) %>%
  dplyr::group_by(species, population, pollinator_group) %>%
  dplyr::summarise(
    visitation_rate     = sum(visitation_rate, na.rm = TRUE),
    n_flowers_measured  = first(n_flowers_measured),
    .groups = "drop"
  )

pop_altitude <- overview %>%
  dplyr::select(population, altitude) %>%
  group_by(population) %>%
  summarise(altitude = mean(altitude, na.rm = TRUE), .groups = "drop")

#* Build poll_alt ####
poll_alt <- pollinators %>%
  clean_names() %>%
  filter(!is.na(pollinator_group) & pollinator_group != "") %>%
  dplyr::select(-altitude) %>%
  left_join(pop_altitude, by = "population") %>%
  mutate(altitude_scaled = as.numeric(scale(altitude)))

#* How do pollinator visits vary with altitude? ####
poll_alt_nozero <- poll_alt %>% filter(n_visits > 0)

poll_alt_nozero_filtered <- poll_alt_nozero %>%
  filter(!pollinator_group %in% excluded_pollinator_groups) %>%
  mutate(pollinator_group = droplevels(factor(pollinator_group)),
         population = factor(population))

mod_gam_nozero_filtered <- gam(
  n_visits ~ s(altitude_scaled, by = pollinator_group, k = 3) +
    pollinator_group + s(population, bs = "re") + offset(log(time_obs)),
  family = nb(), data = poll_alt_nozero_filtered, method = "REML"
)

summary(mod_gam_nozero_filtered)

#* Save tables ####
gam_summary <- summary(mod_gam_nozero_filtered)
write_csv(
  as.data.frame(gam_summary$s.table) %>% rownames_to_column("term"),
  file.path(tab_dir, "06.1_gam_smooth_terms.csv")
)
write_csv(
  as.data.frame(gam_summary$p.table) %>% rownames_to_column("term"),
  file.path(tab_dir, "06.1_gam_parametric_terms.csv")
)

#* Predictions for Fig 1B (population average, visits per hour) ####
groups_filtered <- levels(factor(poll_alt_nozero_filtered$pollinator_group))

pred_gam <- expand.grid(
  altitude_scaled  = seq(min(poll_alt_nozero_filtered$altitude_scaled, na.rm = TRUE),
                         max(poll_alt_nozero_filtered$altitude_scaled, na.rm = TRUE),
                         length.out = 200),
  pollinator_group = groups_filtered,
  time_obs         = 60,
  population       = levels(poll_alt_nozero_filtered$population)[1]
)

#* Back-transform with the mean and SD used to scale altitude (all of poll_alt)
pred_gam$altitude <- pred_gam$altitude_scaled *
  sd(poll_alt$altitude, na.rm = TRUE) +
  mean(poll_alt$altitude, na.rm = TRUE)

#* Predict on the log (link) scale and back-transform, so the CI stays positive
preds <- predict(mod_gam_nozero_filtered, newdata = pred_gam,
                 type = "link", se.fit = TRUE,
                 exclude = "s(population)")   # population-average curves
pred_gam$predicted <- exp(as.numeric(preds$fit))
pred_gam$lower     <- exp(as.numeric(preds$fit - 1.96 * preds$se.fit))
pred_gam$upper     <- exp(as.numeric(preds$fit + 1.96 * preds$se.fit))

#* Keep each group's curve within the altitude range where it was observed
alt_range_group <- poll_alt_nozero_filtered %>%
  group_by(pollinator_group) %>%
  summarise(alt_min = min(altitude, na.rm = TRUE),
            alt_max = max(altitude, na.rm = TRUE), .groups = "drop")

pred_gam <- pred_gam %>%
  left_join(alt_range_group, by = "pollinator_group") %>%
  filter(altitude >= alt_min, altitude <= alt_max) %>%
  dplyr::select(-alt_min, -alt_max)

write_csv(pred_gam, file.path(tab_dir, "06.1_visitation_gam_predictions.csv"))

#* Share of visits vs altitude ####
#* Share of all visits made by each group per population (zeros included).
#* Beta-binomial GLM per group; one row per population, so no random effect.
share_alt <- poll_alt %>%
  dplyr::filter(!pollinator_group %in% excluded_pollinator_groups) %>%
  dplyr::mutate(species          = as.character(species_abundant),
                population       = as.character(population),
                pollinator_group = as.character(pollinator_group)) %>%
  dplyr::group_by(species, population, altitude, pollinator_group) %>%
  dplyr::summarise(visits = sum(n_visits, na.rm = TRUE), .groups = "drop") %>%
  tidyr::complete(tidyr::nesting(species, population, altitude), pollinator_group,
                  fill = list(visits = 0)) %>%
  dplyr::group_by(species, population) %>%
  dplyr::mutate(total = sum(visits)) %>%
  dplyr::ungroup() %>%
  dplyr::filter(total > 0, !is.na(altitude)) %>%
  dplyr::mutate(altitude_km = altitude / 1000)

share_models <- purrr::map_dfr(intersect(pollinator_group_levels, unique(share_alt$pollinator_group)), function(grp) {
  df <- share_alt %>% dplyr::filter(pollinator_group == grp)
  m  <- glmmTMB::glmmTMB(cbind(visits, total - visits) ~ altitude_km,
                         family = glmmTMB::betabinomial(), data = df)
  co <- summary(m)$coefficients$cond
  data.frame(pollinator_group = grp,
             n_pops           = nrow(df),
             n_pops_present   = sum(df$visits > 0),
             estimate_per_km  = round(co["altitude_km", "Estimate"], 3),   # logit scale
             se               = round(co["altitude_km", "Std. Error"], 3),
             z                = round(co["altitude_km", "z value"], 2),
             p                = round(co["altitude_km", "Pr(>|z|)"], 4))
})
print(share_models)

write_csv(share_models, file.path(tab_dir, "06.1_visitation_share_vs_altitude.csv"))

#* Share predictions and data for Fig 1B (drawn in 09.1) ####
share_grid <- seq(min(share_alt$altitude_km), max(share_alt$altitude_km), length.out = 200)
share_preds <- purrr::map_dfr(intersect(pollinator_group_levels, unique(share_alt$pollinator_group)), function(grp) {
  df <- share_alt %>% dplyr::filter(pollinator_group == grp)
  m  <- glmmTMB::glmmTMB(cbind(visits, total - visits) ~ altitude_km,
                         family = glmmTMB::betabinomial(), data = df)
  nd <- data.frame(altitude_km = share_grid)
  pr <- predict(m, newdata = nd, type = "link", se.fit = TRUE)
  data.frame(pollinator_group = grp,
             altitude = nd$altitude_km * 1000,
             share    = plogis(pr$fit),
             lower    = plogis(pr$fit - 1.96 * pr$se.fit),
             upper    = plogis(pr$fit + 1.96 * pr$se.fit))
})
write_csv(share_preds, file.path(tab_dir, "06.1_visitation_share_predictions.csv"))
write_csv(share_alt %>%
            dplyr::mutate(share = visits / total) %>%
            dplyr::select(species, population, altitude, pollinator_group, share),
          file.path(tab_dir, "06.1_visitation_share_data.csv"))

#* Do allometric slopes depend on the principal pollinator? ####
#* Principal pollinator = group with the highest visitation rate in each
#* population. The interaction tests whether the difference between
#* advertisement and fit slopes depends on the principal pollinator.

poll_summary <- poll_summary %>%
  filter(!pollinator_group %in% excluded_pollinator_groups)

ties <- poll_summary %>%
  filter(visitation_rate > 0) %>%
  group_by(species, population) %>%
  filter(visitation_rate == max(visitation_rate)) %>%
  filter(n() > 1)
cat("Populations with tied principal pollinators:", n_distinct(ties$population), "\n")

#* Ties: the group that is most often principal pollinator in the other
#* populations is assigned (wild bees in both tied populations)
principal_candidates <- poll_summary %>%
  filter(visitation_rate > 0) %>%
  group_by(species, population) %>%
  filter(visitation_rate == max(visitation_rate)) %>%
  ungroup()
principal_frequency <- principal_candidates %>%
  group_by(species, population) %>%
  filter(dplyr::n() == 1) %>%
  ungroup() %>%
  dplyr::count(pollinator_group, name = "n_principal_untied")
principal_poll <- principal_candidates %>%
  left_join(principal_frequency, by = "pollinator_group") %>%
  mutate(n_principal_untied = dplyr::coalesce(n_principal_untied, 0L)) %>%
  group_by(species, population) %>%
  slice_max(n_principal_untied, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(species, population, principal_pollinator = pollinator_group)
print(principal_poll %>% dplyr::semi_join(ties, by = c("species", "population")))

slopes_principal <- slopes_directed %>%
  inner_join(principal_poll, by = c("species", "population")) %>%
  mutate(principal_pollinator = droplevels(factor(principal_pollinator)))

n_principal <- slopes_principal %>%
  distinct(species, population, principal_pollinator) %>%
  count(principal_pollinator, name = "n_pops")
print(n_principal)

#* Main model ####
mod_poll_dom <- lmer(slope ~ principal_pollinator * slope_type3 + (1 | species/population),
                     data = slopes_principal)
anova_poll_dom <- as.data.frame(anova(mod_poll_dom))
print(anova_poll_dom)
r2_poll_dom <- r.squaredGLMM(mod_poll_dom)

#* AIC comparison (ML) ####
mod_type_only_ml <- lmer(slope ~ slope_type3 + (1 | species/population),
                         data = slopes_principal, REML = FALSE)
mod_poll_add_ml  <- lmer(slope ~ principal_pollinator + slope_type3 + (1 | species/population),
                         data = slopes_principal, REML = FALSE)
mod_poll_int_ml  <- lmer(slope ~ principal_pollinator * slope_type3 + (1 | species/population),
                         data = slopes_principal, REML = FALSE)
aic_poll_dom <- AIC(mod_type_only_ml, mod_poll_add_ml, mod_poll_int_ml)
aic_poll_dom$model <- c("trait type only", "+ principal pollinator",
                        "+ principal pollinator x trait type")
aic_poll_dom$dAIC  <- aic_poll_dom$AIC - min(aic_poll_dom$AIC)
print(aic_poll_dom)

#* Fit - advertisement differences per principal pollinator ####
#* Only interpreted for groups that are principal pollinator in at least
#* n_min_pops_group populations
emm_dom <- emmeans(mod_poll_dom, ~ slope_type3 | principal_pollinator)
emm_dom_df <- as.data.frame(emm_dom) %>%
  left_join(n_principal, by = "principal_pollinator")
gaps_dom <- as.data.frame(contrast(emm_dom, method = "trt.vs.ctrl", ref = 1)) %>%
  left_join(n_principal, by = "principal_pollinator") %>%
  mutate(reliable = n_pops >= n_min_pops_group)
print(emm_dom_df); print(gaps_dom)
cat("Range of advertisement - fit gaps among well-sampled principal pollinators:\n")
print(gaps_dom %>% filter(reliable) %>% group_by(contrast) %>%
        summarise(min = min(-estimate), max = max(-estimate), .groups = "drop"))

#* Floral shape ####
#* F-tests from REML fits, AIC from ML fits
dom_shape_data <- slopes_principal %>% dplyr::filter(!is.na(flower_shape))

mod_dom_shape_fixed <- lmer(slope ~ principal_pollinator + slope_type3 + flower_shape +
                              (1 | species/population), data = dom_shape_data)
mod_dom_tube_fixed  <- lmer(slope ~ principal_pollinator + slope_type3 + corolla_tube +
                              (1 | species/population), data = dom_shape_data)

mod_dom_baseline_ml     <- lmer(slope ~ principal_pollinator + slope_type3 +
                                  (1 | species/population), data = dom_shape_data, REML = FALSE)
mod_dom_shape_fixed_ml  <- lmer(slope ~ principal_pollinator + slope_type3 + flower_shape +
                                  (1 | species/population), data = dom_shape_data, REML = FALSE)
mod_dom_shape_random_ml <- lmer(slope ~ principal_pollinator + slope_type3 +
                                  (1 | species/population) + (1 | flower_shape),
                                data = dom_shape_data, REML = FALSE)
mod_dom_tube_fixed_ml   <- lmer(slope ~ principal_pollinator + slope_type3 + corolla_tube +
                                  (1 | species/population), data = dom_shape_data, REML = FALSE)
mod_dom_tube_random_ml  <- lmer(slope ~ principal_pollinator + slope_type3 +
                                  (1 | species/population) + (1 | corolla_tube),
                                data = dom_shape_data, REML = FALSE)

aic_shape <- AIC(mod_dom_baseline_ml, mod_dom_shape_fixed_ml, mod_dom_shape_random_ml,
                 mod_dom_tube_fixed_ml, mod_dom_tube_random_ml)
aic_shape$term <- c("No floral shape (baseline)", "Floral shape (fixed effect)",
                    "Floral shape (random intercept)", "Tubular vs non-tubular (fixed effect)",
                    "Tubular vs non-tubular (random intercept)")
aic_shape$model <- "Principal-pollinator model (slopes)"
aic_shape$dAIC  <- aic_shape$AIC - aic_shape$AIC[1]
anova_shape <- dplyr::bind_rows(
  as.data.frame(anova(mod_dom_shape_fixed))["flower_shape", ],
  as.data.frame(anova(mod_dom_tube_fixed))["corolla_tube", ]) %>%
  dplyr::mutate(model = "Principal-pollinator model (slopes)")
print(aic_shape); print(anova_shape)

#* Save ####
write_csv(n_principal, file.path(tab_dir, "06.1_principal_pollinator_n_pops.csv"))
write_csv(anova_poll_dom %>% rownames_to_column("term"),
          file.path(tab_dir, "06.1_anova_slopes_principal_pollinator.csv"))
write_csv(aic_poll_dom, file.path(tab_dir, "06.1_aic_slopes_principal_pollinator.csv"))
write_csv(as.data.frame(r2_poll_dom),
          file.path(tab_dir, "06.1_r2_slopes_principal_pollinator.csv"))
write_csv(emm_dom_df, file.path(tab_dir, "06.1_emmeans_slopes_by_principal_pollinator.csv"))
write_csv(gaps_dom, file.path(tab_dir, "06.1_gaps_adv_minus_fit_by_principal_pollinator.csv"))
write_csv(aic_shape[, c("model", "term", "df", "AIC", "dAIC")],
          file.path(tab_dir, "06.1_aic_slopes_shape_tube.csv"))
write_csv(anova_shape %>% rownames_to_column("term"),
          file.path(tab_dir, "06.1_anova_slopes_shape_tube.csv"))

#* Plot: slopes by principal pollinator ####
cld_dom <- as.data.frame(cld(emm_dom, Letters = letters, adjust = "tukey")) %>%
  left_join(n_principal, by = "principal_pollinator") %>%
  mutate(.group = ifelse(n_pops >= n_min_pops_group, trimws(.group), ""))

#* Letters in the order of the x axis within each pollinator (first = "a")
recode_letters <- function(groups) {
  old_letters <- unique(unlist(strsplit(paste(groups, collapse = ""), "")))
  letter_map  <- setNames(letters[seq_along(old_letters)], old_letters)
  vapply(strsplit(groups, ""),
         function(x) paste(sort(letter_map[x]), collapse = ""), character(1))
}

cld_dom <- cld_dom %>%
  dplyr::arrange(principal_pollinator, slope_type3) %>%
  dplyr::group_by(principal_pollinator) %>%
  dplyr::mutate(.group = recode_letters(.group)) %>%
  dplyr::ungroup()
print(cld_dom %>% dplyr::select(principal_pollinator, slope_type3, .group))

box_dominant <- ggplot(slopes_principal,
                       aes(x = principal_pollinator, y = slope, fill = slope_type3)) +
  geom_jitter(aes(colour = slope_type3),
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
              alpha = 0.5, size = 2) +
  geom_boxplot(outlier.shape = NA, colour = "black", position = position_dodge(width = 0.8)) +
  geom_text(data = cld_dom,
            aes(x = principal_pollinator, y = max(slopes_principal$slope) + 0.15,
                label = .group, group = slope_type3),
            inherit.aes = FALSE, position = position_dodge(width = 0.8), size = 4) +
  geom_text(data = n_principal, aes(x = principal_pollinator, y = -Inf,
                                    label = paste0("n=", n_pops)),
            inherit.aes = FALSE, vjust = -0.5, size = 3.5) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  annotate("text", x = 0.6, y = Inf,
           label = paste0("LMM: slope ~ principal pollinator * slope type + (1|species/population)",
                          "\nPrincipal pollinator: ",
                          fmt_p(anova_poll_dom["principal_pollinator", "Pr(>F)"]),
                          "  |  Interaction: ",
                          fmt_p(anova_poll_dom["principal_pollinator:slope_type3", "Pr(>F)"])),
           hjust = 0, vjust = 1.2, size = 3) +
  scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2))) +
  labs(x = NULL, y = "Allometric slope", fill = NULL, colour = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
        legend.position = "bottom", legend.text = element_text(size = 12),
        axis.text.y = element_text(size = 14), axis.title.y = element_text(size = 15))

ggsave(file.path(fig_dir, "allometric_slopes_vs_principal_pollinator.png"),
       box_dominant, width = 10, height = 6, dpi = 300)
