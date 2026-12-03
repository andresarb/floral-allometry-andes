# scripts/08_slopes_vs_visitation_by_pollinator.R
# Allometric slopes and trait CV vs the visitation share (%) of each pollinator
# group (share of all visits in the population). One model per group:
#   slope ~ s(share) + slope type + s(species) + s(population)            (GAM)
#   slope ~ share * slope type + (1 | species/population)                 (LMM)
#   CV ~ s(share, by = trait) + trait + s(species) + s(population)  (GAM, Gamma(log))
# Floral shape as covariate (Table S3), Tables S13-S14 and Fig 4.

source("scripts/00_setup.R")

#* Load datasets ####
pollinators       <- read.csv(file.path(clean_dir, "pollinators_clean.csv"),
                              stringsAsFactors = TRUE) %>%
  dplyr::mutate(pollinator_group = factor(pollinator_group, levels = pollinator_group_levels))
combined_clean    <- read.csv(file.path(clean_dir, "all_species_combined_clean.csv"),
                              stringsAsFactors = FALSE)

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

#* Visitation share (%) per population and pollinator group ####
poll_pct <- pollinators %>%
  dplyr::mutate(
    species    = as.character(species_abundant),
    population = as.character(population)
  ) %>%
  dplyr::group_by(species, population, pollinator_group) %>%
  dplyr::summarise(total_visits = sum(visitation_rate, na.rm = TRUE), .groups = "drop") %>%
  dplyr::group_by(species, population) %>%
  dplyr::mutate(visitation_pct = total_visits / sum(total_visits, na.rm = TRUE) * 100) %>%
  dplyr::ungroup() %>%
  dplyr::filter(visitation_pct > 0)

#* Slopes with visitation share ####
slopes_pct <- slopes_directed %>%
  dplyr::filter(!is.na(slope_type3)) %>%
  dplyr::left_join(poll_pct, by = c("species", "population"),
                   relationship = "many-to-many") %>%
  dplyr::filter(!is.na(visitation_pct))

#* Groups present in at least n_min_pops_group populations ####
print(slopes_pct %>% dplyr::group_by(pollinator_group) %>%
        dplyr::summarise(n_rows = n(), n_sp_pop = dplyr::n_distinct(species, population),
                         .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(n_sp_pop)))

groups_to_keep <- slopes_pct %>%
  dplyr::group_by(pollinator_group) %>%
  dplyr::summarise(n_sp_pop = dplyr::n_distinct(species, population), .groups = "drop") %>%
  dplyr::filter(n_sp_pop >= n_min_pops_group) %>%
  dplyr::pull(pollinator_group)

slopes_pct <- slopes_pct %>%
  dplyr::filter(pollinator_group %in% groups_to_keep) %>%
  dplyr::mutate(species = factor(species), population = factor(population)) %>%
  droplevels()

poll_groups <- levels(slopes_pct$pollinator_group)

#* CV per trait and population ####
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
  )

#* CV with visitation share ####
cv_pct <- cv_data %>%
  dplyr::left_join(poll_pct, by = c("species", "population"),
                   relationship = "many-to-many") %>%
  dplyr::left_join(flower_shapes, by = "species") %>%
  dplyr::filter(!is.na(visitation_pct)) %>%
  dplyr::filter(pollinator_group %in% groups_to_keep) %>%
  dplyr::mutate(species = factor(species), population = factor(population)) %>%
  droplevels()

#* Slope models per pollinator group ####
model_results <- purrr::map(poll_groups, function(grp) {

  df <- slopes_pct %>% dplyr::filter(pollinator_group == grp)

  mod <- mgcv::gam(slope ~ s(visitation_pct, k = 5, bs = "cs") + slope_type3 +
                     s(species, bs = "re") + s(population, bs = "re"),
                   data = df, method = "REML")
  lmm <- lmer(slope ~ visitation_pct * slope_type3 + (1 | species/population), data = df)

  cat("Slopes, pollinator group:", grp, "\n")
  print(anova(lmm))
  print(summary(mod)$s.table)
  print(summary(mod)$p.table)

  list(group = grp, mod = mod, lmm = lmm, data = df)
})

names(model_results) <- poll_groups
#* CV models per pollinator group (Gamma, log link) ####

cv_model_results <- purrr::map(poll_groups, function(grp) {

  df <- cv_pct %>% dplyr::filter(pollinator_group == grp)

  mod <- mgcv::gam(CV ~ s(visitation_pct, by = trait, k = 5, bs = "cs") + trait +
                     s(species, bs = "re") + s(population, bs = "re"),
                   family = Gamma(link = "log"), data = df, method = "REML")

  cat("CV, pollinator group:", grp, "\n")
  print(summary(mod)$s.table)
  print(summary(mod)$p.table)

  list(group = grp, mod = mod, data = df)
})

names(cv_model_results) <- poll_groups

#* Tables ####
dir.create(file.path(tab_dir, "08_slopes_vs_visitation"), showWarnings = FALSE)

clean_slope_term <- function(x) {
  x <- gsub("^slope_type3", "", x)
  x <- gsub("_on_", " on ", x)
  x <- gsub("_", " ", x)
  x
}

clean_cv_term <- function(x) {
  x <- gsub("^trait", "", x)
  ifelse(x %in% names(trait_labels_cv), unname(trait_labels_cv[x]), gsub("_", " ", x))
}

#* Slopes: smooth terms
slopes_smooth <- purrr::map_dfr(model_results, function(res) {
  s <- summary(res$mod)
  as.data.frame(s$s.table) %>%
    rownames_to_column("term") %>%
    dplyr::filter(!grepl("species|population", term)) %>%
    mutate(
      pollinator_group = res$group,
      edf              = round(edf, 3),
      Ref.df           = round(Ref.df, 3),
      F                = round(F, 3),
      p_value          = fmt_p3(`p-value`)
    ) %>%
    dplyr::select(pollinator_group, term, edf, Ref.df, F, p_value)
})
write_csv(slopes_smooth,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_gam_slopes_smooth.csv"))

#* Slopes: LMMs
slopes_lmm <- purrr::map_dfr(model_results, function(res) {
  as.data.frame(anova(res$lmm)) %>% rownames_to_column("term") %>%
    mutate(pollinator_group = res$group,
           n_pops = dplyr::n_distinct(res$data$population),
           p_value = fmt_p3(`Pr(>F)`)) %>%
    dplyr::select(pollinator_group, n_pops, term, NumDF, DenDF, `F value`, p_value)
})
print(slopes_lmm)
write_csv(slopes_lmm,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_lmm_slopes_share_x_type.csv"))

#* Slopes: parametric terms
slopes_parametric <- purrr::map_dfr(model_results, function(res) {
  s <- summary(res$mod)
  as.data.frame(s$p.table) %>%
    rownames_to_column("term") %>%
    mutate(
      pollinator_group = res$group,
      term             = clean_slope_term(term),
      Estimate         = round(Estimate, 3),
      Std.Error        = round(`Std. Error`, 3),
      t_value          = round(`t value`, 3),
      p_value          = fmt_p3(`Pr(>|t|)`)
    ) %>%
    dplyr::select(pollinator_group, term, Estimate, Std.Error, t_value, p_value)
})
write_csv(slopes_parametric,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_gam_slopes_parametric.csv"))

#* CV: smooth terms
cv_smooth <- purrr::map_dfr(cv_model_results, function(res) {
  s <- summary(res$mod)
  as.data.frame(s$s.table) %>%
    rownames_to_column("term") %>%
    dplyr::filter(!grepl("species|population", term)) %>%
    mutate(
      pollinator_group = res$group,
      edf              = round(edf, 3),
      Ref.df           = round(Ref.df, 3),
      F                = round(F, 3),
      p_value          = fmt_p3(`p-value`)
    ) %>%
    dplyr::select(pollinator_group, term, edf, Ref.df, F, p_value)
})
write_csv(cv_smooth,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_gam_cv_smooth.csv"))

#* CV: parametric terms
cv_parametric <- purrr::map_dfr(cv_model_results, function(res) {
  s <- summary(res$mod)
  as.data.frame(s$p.table) %>%
    rownames_to_column("term") %>%
    mutate(
      pollinator_group = res$group,
      term             = clean_cv_term(term),
      Estimate         = round(Estimate, 3),
      Std.Error        = round(`Std. Error`, 3),
      t_value          = round(`t value`, 3),
      p_value          = fmt_p3(`Pr(>|t|)`)
    ) %>%
    dplyr::select(pollinator_group, term, Estimate, Std.Error, t_value, p_value)
})
write_csv(cv_parametric,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_gam_cv_parametric.csv"))

#* Table S13: smooth terms for slopes and CV, and the LMM interaction
combined_smooth <- slopes_smooth %>%
  rename_with(~ paste0("slope_", .), -pollinator_group) %>%
  dplyr::left_join(
    cv_smooth %>% rename_with(~ paste0("cv_", .), -pollinator_group),
    by = "pollinator_group"
  )
lmm_interaction <- slopes_lmm %>%
  dplyr::filter(term == "visitation_pct:slope_type3") %>%
  dplyr::transmute(pollinator_group,
                   lmm_n_pops = n_pops,
                   lmm_share_x_type_F = round(`F value`, 3),
                   lmm_share_x_type_p = p_value)
combined_smooth <- combined_smooth %>%
  dplyr::left_join(lmm_interaction, by = "pollinator_group")

write_csv(combined_smooth,
          file.path(tab_dir, "08_slopes_vs_visitation", "S13_gam_combined_smooth.csv"))

#* Table S14: parametric terms for slopes and CV side by side
slopes_parametric_idx <- slopes_parametric %>%
  dplyr::group_by(pollinator_group) %>%
  dplyr::mutate(row_id = dplyr::row_number()) %>%
  dplyr::ungroup()

cv_parametric_idx <- cv_parametric %>%
  dplyr::group_by(pollinator_group) %>%
  dplyr::mutate(row_id = dplyr::row_number()) %>%
  dplyr::ungroup()

combined_parametric <- dplyr::full_join(
  slopes_parametric_idx %>% rename_with(~ paste0("slope_", .), -c(pollinator_group, row_id)),
  cv_parametric_idx     %>% rename_with(~ paste0("cv_", .),    -c(pollinator_group, row_id)),
  by = c("pollinator_group", "row_id")
) %>%
  dplyr::mutate(pollinator_group = factor(pollinator_group, levels = poll_groups)) %>%
  dplyr::arrange(pollinator_group, row_id) %>%
  dplyr::mutate(pollinator_group = as.character(pollinator_group)) %>%
  dplyr::select(-row_id)

write_csv(combined_parametric,
          file.path(tab_dir, "08_slopes_vs_visitation", "S14_gam_combined_parametric.csv"))
#* Floral shape as covariate in the GAMs ####
shape_slope_results <- purrr::map_dfr(poll_groups, function(grp) {
  df <- slopes_pct %>%
    dplyr::filter(pollinator_group == grp, !is.na(flower_shape)) %>%
    dplyr::mutate(flower_shape = droplevels(flower_shape))
  if (nrow(df) < 30) return(NULL)
  # reference level differs among groups (not all shapes are present)
  ref_level <- levels(df$flower_shape)[1]
  mod <- tryCatch(
    mgcv::gam(slope ~ s(visitation_pct, k = 5, bs = "cs") + slope_type3 + flower_shape +
                s(species, bs = "re") + s(population, bs = "re"),
              data = df, method = "REML"),
    error = function(e) NULL
  )
  if (is.null(mod)) return(NULL)
  p_tab <- as.data.frame(summary(mod)$p.table)
  shape_rows <- p_tab[grep("flower_shape", rownames(p_tab)), c("Estimate", "Pr(>|t|)"), drop = FALSE]
  if (nrow(shape_rows) == 0) return(NULL)
  data.frame(
    pollinator_group = grp,
    term             = rownames(shape_rows),
    n                = nrow(df),
    reference_level  = ref_level,
    estimate         = round(shape_rows[, "Estimate"], 3),
    p_value          = fmt_p3(shape_rows[, "Pr(>|t|)"])
  )
})

cat("\n--- Flower shape effect on slopes per pollinator group ---\n")
print(shape_slope_results)

shape_cv_results <- purrr::map_dfr(poll_groups, function(grp) {
  df <- cv_pct %>%
    dplyr::filter(pollinator_group == grp, !is.na(flower_shape)) %>%
    dplyr::mutate(flower_shape = droplevels(flower_shape))
  if (nrow(df) < 30) return(NULL)
  ref_level <- levels(df$flower_shape)[1]
  mod <- tryCatch(
    mgcv::gam(CV ~ s(visitation_pct, by = trait, k = 5, bs = "cs") + trait + flower_shape +
                s(species, bs = "re") + s(population, bs = "re"),
              family = Gamma(link = "log"), data = df, method = "REML"),
    error = function(e) NULL
  )
  if (is.null(mod)) return(NULL)
  p_tab <- as.data.frame(summary(mod)$p.table)
  shape_rows <- p_tab[grep("flower_shape", rownames(p_tab)), c("Estimate", "Pr(>|t|)"), drop = FALSE]
  if (nrow(shape_rows) == 0) return(NULL)
  data.frame(
    pollinator_group = grp,
    term             = rownames(shape_rows),
    n                = nrow(df),
    reference_level  = ref_level,
    estimate         = round(shape_rows[, "Estimate"], 3),
    p_value          = fmt_p3(shape_rows[, "Pr(>|t|)"])
  )
})

cat("\n--- Flower shape effect on CV per pollinator group ---\n")
print(shape_cv_results)

write_csv(shape_slope_results,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_flower_shape_slopes.csv"))
write_csv(shape_cv_results,
          file.path(tab_dir, "08_slopes_vs_visitation", "08_flower_shape_cv.csv"))

#* Table S3 ####
combined_shape_gam <- shape_slope_results %>%
  dplyr::rename(n_slope = n, reference_slope = reference_level,
                estimate_slope = estimate, p_slope = p_value) %>%
  dplyr::full_join(
    shape_cv_results %>%
      dplyr::rename(n_cv = n, reference_cv = reference_level,
                    estimate_cv = estimate, p_cv = p_value),
    by = c("pollinator_group", "term")
  ) %>%
  dplyr::mutate(term = gsub("flower_shape", "", term)) %>%
  dplyr::select(
    `Pollinator group`      = pollinator_group,
    `Floral shape category` = term,
    `Reference (slopes)`    = reference_slope,
    `n (slopes)`            = n_slope,
    `Estimate (slopes)`     = estimate_slope,
    `p (slopes)`            = p_slope,
    `Reference (CV)`        = reference_cv,
    `n (CV)`                = n_cv,
    `Estimate (CV)`         = estimate_cv,
    `p (CV)`                = p_cv
  )

write_csv(combined_shape_gam,
          file.path(tab_dir, "08_slopes_vs_visitation", "S3_floral_shape_GAM.csv"))

#* Fig 4 ####
#* Model predictions without random effects
pred_gam <- function(res, by_var) {
  df <- res$data
  grid <- expand.grid(
    visitation_pct = seq(min(df$visitation_pct), max(df$visitation_pct), length.out = 100),
    lev = levels(droplevels(df[[by_var]])))
  names(grid)[2] <- by_var
  grid$species    <- as.character(df$species[1])
  grid$population <- as.character(df$population[1])
  pr <- predict(res$mod, newdata = grid, se.fit = TRUE,
                exclude = c("s(species)", "s(population)"))
  grid$fit <- pr$fit
  grid$lower <- pr$fit - 1.96 * pr$se.fit
  grid$upper <- pr$fit + 1.96 * pr$se.fit
  grid
}

#* Slopes, one panel per pollinator group
slope_plots <- purrr::map(poll_groups, function(grp) {
  res <- model_results[[grp]]
  pr  <- pred_gam(res, "slope_type3")
  p_s <- summary(res$mod)$s.table["s(visitation_pct)", "p-value"]
  ggplot() +
    geom_point(data = res$data, aes(x = visitation_pct, y = slope, colour = slope_type3),
               alpha = 0.3, size = 1.5) +
    geom_ribbon(data = pr, aes(x = visitation_pct, ymin = lower, ymax = upper, fill = slope_type3),
                alpha = 0.08) +
    geom_line(data = pr, aes(x = visitation_pct, y = fit, colour = slope_type3),
              linewidth = 0.9, linetype = ifelse(p_s < 0.05, "solid", "dashed")) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels) +
    scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels) +
    labs(x = "Visitation share (%)", y = "Allometric slope", title = grp, colour = NULL) +
    theme_classic() +
    theme(legend.position = "none", axis.title = element_text(size = 17),
          axis.text = element_text(size = 16),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 17))
})
names(slope_plots) <- poll_groups

#* CV, one panel per pollinator group. Curves within the observed range of each
#* trait; confidence bands only for significant smooths.
cv_plots <- purrr::map(poll_groups, function(grp) {
  res <- cv_model_results[[grp]]
  rng <- res$data %>%
    dplyr::group_by(trait) %>%
    dplyr::summarise(lo = min(visitation_pct), hi = max(visitation_pct), .groups = "drop")
  pr <- rng %>%
    dplyr::group_by(trait) %>%
    dplyr::reframe(visitation_pct = seq(lo, hi, length.out = 100)) %>%
    as.data.frame()
  pr$species    <- as.character(res$data$species[1])
  pr$population <- as.character(res$data$population[1])
  pp <- predict(res$mod, newdata = pr, type = "link", se.fit = TRUE,
                exclude = c("s(species)", "s(population)"))
  pr$fit   <- exp(pp$fit)
  pr$lower <- exp(pp$fit - 1.96 * pp$se.fit)
  pr$upper <- exp(pp$fit + 1.96 * pp$se.fit)
  st <- as.data.frame(summary(res$mod)$s.table) %>% rownames_to_column("term")
  sig_terms <- st$term[st$`p-value` < 0.05]
  pr$linetype <- ifelse(paste0("s(visitation_pct):trait", pr$trait) %in% sig_terms,
                        "solid", "dashed")
  pr_sig <- pr %>% dplyr::filter(linetype == "solid")
  ggplot() +
    geom_point(data = res$data, aes(x = visitation_pct, y = CV, colour = trait),
               alpha = 0.3, size = 1.5) +
    {if (nrow(pr_sig) > 0)
      geom_ribbon(data = pr_sig,
                  aes(x = visitation_pct, ymin = lower, ymax = upper, fill = trait),
                  alpha = 0.10)} +
    geom_line(data = pr, aes(x = visitation_pct, y = fit, colour = trait, linetype = linetype),
              linewidth = 0.9) +
    scale_linetype_identity() +
    scale_colour_manual(values = trait_colors, labels = trait_labels_cv) +
    scale_fill_manual(values = trait_colors, labels = trait_labels_cv) +
    labs(x = "Visitation share (%)", y = "CV", title = grp, colour = NULL) +
    theme_classic() +
    theme(legend.position = "none", axis.title = element_text(size = 17),
          axis.text = element_text(size = 16),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 17))
})
names(cv_plots) <- poll_groups

#* Legends
slope_legend_plot <- cowplot::get_legend(
  ggplot(slopes_pct, aes(x = visitation_pct, y = slope, colour = slope_type3, fill = slope_type3)) +
    geom_point() +
    scale_colour_manual(values = slope_type3_colors, labels = slope_type3_labels, name = "Slope type") +
    scale_fill_manual(values = slope_type3_colors, labels = slope_type3_labels, name = "Slope type") +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    theme_classic() +
    theme(legend.text = element_text(size = 16), legend.title = element_text(size = 17))
)

cv_legend_plot <- cowplot::get_legend(
  ggplot(cv_pct, aes(x = visitation_pct, y = CV, colour = trait, fill = trait)) +
    geom_point() +
    scale_colour_manual(values = trait_colors, labels = trait_labels_cv, name = "Trait") +
    scale_fill_manual(values = trait_colors, labels = trait_labels_cv, name = "Trait") +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    theme_classic() +
    theme(legend.text = element_text(size = 16), legend.title = element_text(size = 17))
)

#* Rows: slopes 1-4, slopes 5-7 + legend, CV 1-4, CV 5-7 + legend
slope_row1 <- cowplot::plot_grid(plotlist = slope_plots[1:4], ncol = 4,
                                 labels = paste0("A", 1:4),
                                 label_size = 17, align = "hv", axis = "tblr")
slope_row2 <- cowplot::plot_grid(plotlist = c(slope_plots[5:7], list(slope_legend_plot)), ncol = 4,
                                 labels = c(paste0("A", 5:7), ""),
                                 label_size = 17, align = "hv", axis = "tblr")
cv_row1 <- cowplot::plot_grid(plotlist = cv_plots[1:4], ncol = 4,
                              labels = paste0("B", 1:4),
                              label_size = 17, align = "hv", axis = "tblr")
cv_row2 <- cowplot::plot_grid(plotlist = c(cv_plots[5:7], list(cv_legend_plot)), ncol = 4,
                              labels = c(paste0("B", 5:7), ""),
                              label_size = 17, align = "hv", axis = "tblr")

fig4_grid <- cowplot::plot_grid(
  slope_row1, slope_row2,
  NULL,
  cv_row1,    cv_row2,
  nrow        = 5,
  rel_heights = c(1, 1, 0.1, 1, 1)
)

fig4_grid

ggsave(
  filename = file.path(fig_dir, "fig4_grid_slopes_CV_vs_visitation.png"),
  plot     = fig4_grid,
  width    = 16,
  height   = 16,
  units    = "in", dpi = 300,
  bg = "white"
)
