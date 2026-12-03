# scripts/09.1_Figure_and_table_making_for_manuscript.R
# Fig 1 (A: populations on the altitudinal profile; B: pollinator visitation
# along the gradient), the trait table of Fig 2A and Tables S4-S6.

source("scripts/00_setup.R")

# Load data ####
overview <- read.csv(file.path(clean_dir, "overview_clean.csv"),
                     stringsAsFactors = FALSE) %>%
  clean_names()

pollinators <- read.csv(file.path(clean_dir, "pollinators_clean.csv"),
                        stringsAsFactors = TRUE)

pop_altitude <- overview %>%
  group_by(population) %>%
  summarise(altitude = mean(altitude, na.rm = TRUE), .groups = "drop")

# Mountain profile data ####
pop_data <- overview %>%
  group_by(population) %>%
  summarise(
    altitude   = mean(altitude, na.rm = TRUE),
    long       = mean(long,     na.rm = TRUE),
    eco_region = first(eco_region),
    .groups    = "drop"
  ) %>%
  filter(!is.na(altitude), !is.na(long), !is.na(eco_region))

peak_pop  <- pop_data %>% slice_max(altitude, n = 1, with_ties = FALSE)
peak_long <- peak_pop$long
peak_alt  <- peak_pop$altitude
long_min  <- min(pop_data$long)
long_max  <- max(pop_data$long)

x_left_A  <- long_min - 0.01
x_right_A <- long_max + 0.01

# Shared altitude limits (used in both panels)
alt_min <- 0
alt_max <- peak_alt * 1.08

# Mountain silhouette
path_orig <- read.csv(file.path(clean_dir, "mountain_path.csv"))

factor <- 0.12  # tilts the silhouette so that it stays below the points

path_norm <- path_orig %>%
  mutate(y_norm = pmin(y_norm + factor * x_norm, 1.0))

curve_x_A <- x_left_A + path_norm$x_norm * (x_right_A - x_left_A)
curve_y_A <- alt_min  + path_norm$y_norm * alt_max

mountain_line_A <- tibble(x = curve_x_A, y = curve_y_A)

curve_y_at_A <- function(x) {
  sapply(x, function(xi) {
    idx <- which.min(abs(curve_x_A - xi))
    curve_y_A[idx]
  })
}

# Ecoregion colours ####
eco_colours <- c(
  "submontane_forest"    = "#2d9e4a",
  "humid_montane_forest" = "#1a5c8a",
  "cloud_forest"         = "#7b3fa0",
  "dry_valley"           = "#d4820a",
  "puna"                 = "#c0392b"
)

eco_labels <- c(
  "submontane_forest"    = "Submontane forest",
  "humid_montane_forest" = "Humid montane forest",
  "cloud_forest"         = "Cloud forest",
  "dry_valley"           = "Dry valley",
  "puna"                 = "Puna"
)

eco_order <- c("submontane_forest", "humid_montane_forest",
               "cloud_forest", "dry_valley", "puna")

pop_data <- pop_data %>%
  mutate(eco_region = factor(eco_region, levels = eco_order))

# Plot A: mountain profile ####
pop_data_lollipop <- pop_data %>%
  mutate(
    y_on_curve = curve_y_at_A(long),
    y_seg_end  = if_else(y_on_curve > 0 & y_on_curve < altitude,
                         y_on_curve, altitude)
  )

p_mountain <- ggplot() +
  geom_ribbon(data = mountain_line_A,
              aes(x = x, ymin = 0, ymax = y),
              fill = "grey80", alpha = 0.5) +
  geom_line(data = mountain_line_A,
            aes(x = x, y = y),
            colour = "grey30", linewidth = 0.9) +
  geom_segment(data = pop_data_lollipop,
               aes(x = long, xend = long,
                   y = altitude, yend = y_seg_end,
                   colour = eco_region),
               linewidth = 0.4, alpha = 0.6) +
  geom_point(data = pop_data,
             aes(x = long, y = altitude, fill = eco_region),
             shape = 21, size = 3, stroke = 0.7, colour = "white") +
  scale_fill_manual(values = eco_colours, labels = eco_labels,
                    breaks = eco_order, name = NULL) +
  scale_colour_manual(values = eco_colours, labels = eco_labels,
                      breaks = eco_order, name = NULL, guide = "none") +
  scale_x_continuous(
    name   = "Longitude",
    limits = c(x_left_A, x_right_A),
    expand = c(0, 0),
    labels = function(x) paste0(abs(round(x, 1)), "\u00b0W")
  ) +
  scale_y_continuous(
    name   = "Altitude (m a.s.l.)",
    limits = c(alt_min, alt_max),
    expand = c(0, 0)
  ) +
  theme_classic() +
  theme(
    legend.position    = "bottom",
    legend.text        = element_text(size = 15),
    axis.text          = element_text(size = 16),
    axis.title         = element_text(size = 18),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3)
  ) +
  guides(fill = guide_legend(nrow = 2))

# Pollinator data ####
poll_data <- pollinators %>%
  clean_names() %>%
  filter(!is.na(pollinator_group) & pollinator_group != "") %>%
  filter(!pollinator_group %in% c("Ants", "Beetles")) %>%
  filter(n_visits > 0) %>%
  dplyr::select(-any_of("altitude")) %>%
  left_join(pop_altitude, by = "population") %>%
  filter(!is.na(altitude)) %>%
  mutate(
    visits_per_hour = n_visits / time_obs * 60,
    pollinator_group = as.character(pollinator_group)
  )

poll_groups <- intersect(pollinator_group_levels, unique(poll_data$pollinator_group))

visit_gam_pred <- read.csv(file.path(tab_dir, "06.1_visitation_gam_predictions.csv"),
                           stringsAsFactors = FALSE)

#* Visitation rates and shares from 06.1 ####
share_data  <- read.csv(file.path(tab_dir, "06.1_visitation_share_data.csv"),
                        stringsAsFactors = FALSE)
share_pred  <- read.csv(file.path(tab_dir, "06.1_visitation_share_predictions.csv"),
                        stringsAsFactors = FALSE)
share_p     <- read.csv(file.path(tab_dir, "06.1_visitation_share_vs_altitude.csv"),
                        stringsAsFactors = FALSE)
visit_gam_p <- read.csv(file.path(tab_dir, "06.1_gam_smooth_terms.csv"),
                        stringsAsFactors = FALSE)

col_visits <- "steelblue"
col_share  <- "#D55E00"

# Pollinator subplots ####
#* x-axis ticks: min, mean and max altitude of the populations
alt_pops_B   <- poll_data %>% dplyr::distinct(population, altitude) %>% dplyr::pull(altitude)
alt_breaks_B <- round(c(min(alt_pops_B), mean(alt_pops_B), max(alt_pops_B)))
print(alt_breaks_B)
#* Left axis: visits per hour (negative binomial GAM). Right axis: share of
#* visits (beta-binomial GLM), scaled so that 100% = top of the left axis.
#* Solid lines where the altitude effect is significant.
poll_plots <- lapply(poll_groups, function(grp) {
  df <- poll_data %>% filter(pollinator_group == grp)
  pred_df <- visit_gam_pred %>%
    filter(pollinator_group == grp) %>%
    dplyr::select(altitude, visits_per_hour = predicted)
  share_pts  <- share_data %>% filter(pollinator_group == grp, share > 0)
  share_line <- share_pred %>% filter(pollinator_group == grp)
  p_visits <- visit_gam_p$p.value[visit_gam_p$term == paste0("s(altitude_scaled):pollinator_group", grp)]
  p_share  <- share_p$p[share_p$pollinator_group == grp]
  lt_visits <- ifelse(length(p_visits) == 1 && p_visits < 0.05, "solid", "dashed")
  lt_share  <- ifelse(length(p_share)  == 1 && p_share  < 0.05, "solid", "dashed")
  k <- max(c(df$visits_per_hour, pred_df$visits_per_hour), na.rm = TRUE)
  ggplot(df, aes(x = altitude, y = visits_per_hour)) +
    geom_point(data = share_pts, aes(x = altitude, y = share * k),
               inherit.aes = FALSE, colour = col_share, alpha = 0.35, size = 1.5) +
    geom_line(data = share_line, aes(x = altitude, y = share * k),
              inherit.aes = FALSE, colour = col_share, linewidth = 0.9, linetype = lt_share) +
    geom_point(alpha = 0.5, size = 1.8, colour = col_visits) +
    geom_line(data = pred_df, aes(x = altitude, y = visits_per_hour),
              colour = col_visits, linewidth = 0.9, linetype = lt_visits) +
    scale_x_continuous(
      name   = NULL,
      breaks = alt_breaks_B,
      limits = c(alt_breaks_B[1] - 250, alt_breaks_B[3] + 250),
      expand = c(0, 0)
    ) +
    scale_y_continuous(name = NULL,
                       sec.axis = sec_axis(~ . / k * 100, name = NULL)) +
    labs(title = grp) +
    theme_classic() +
    theme(
      plot.title         = element_text(size = 16, hjust = 0.5),
      axis.text          = element_text(size = 15),
      axis.title         = element_text(size = 16),
      axis.title.y.left  = element_text(colour = col_visits),
      axis.text.y.left   = element_text(colour = col_visits),
      axis.title.y.right = element_text(colour = col_share),
      axis.text.y.right  = element_text(colour = col_share),
      panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3)
    )
})

names(poll_plots) <- poll_groups

# Combine into Fig 1 ####
right_grid <- cowplot::plot_grid(
  plotlist = poll_plots,
  ncol     = 2,
  align    = "v",
  axis     = "lr"
)

#* Shared axis titles for panel B
right_panel <- cowplot::ggdraw() +
  cowplot::draw_plot(right_grid, x = 0.03, y = 0.03, width = 0.94, height = 0.97) +
  cowplot::draw_label("Visits / hour", x = 0.018, y = 0.52, angle = 90,
                      colour = col_visits, size = 16) +
  cowplot::draw_label("Share of visits (%)", x = 0.982, y = 0.52, angle = 270,
                      colour = col_share, size = 16) +
  cowplot::draw_label("Altitude (m a.s.l.)", x = 0.50, y = 0.015, size = 16)

fig1 <- cowplot::plot_grid(
  p_mountain,
  right_panel,
  ncol        = 2,
  rel_widths  = c(1.1, 1),
  labels      = c("A", "B"),
  label_size  = 14
)

fig1

ggsave(
  filename = file.path(fig_dir, "fig1_combined.png"),
  plot     = fig1,
  width    = 14, height = 10, units = "in", dpi = 300, bg = "white"
)

# Trait table for Fig 2A ####
trait_table <- data.frame(
  Abbreviation = c("CH", "CW", "CL", "OD", "DA", "DS"),
  Trait = c("Corolla height", "Corolla width", "Corolla length",
            "Opening diameter", "Distance to anther", "Distance to stigma"),
  Type = c("Advertisement", "Advertisement", "Corolla fit",
           "Corolla fit", "Reproductive fit", "Reproductive fit")
)

library(ggpubr)
tbl <- ggtexttable(trait_table, rows = NULL,
                   theme = ttheme("blank", base_size = 26))
ggsave(file.path(fig_dir, "trait_table_fig2.png"), tbl, width = 8, height = 5, dpi = 300, bg = "white")

# Tables S4-S6: floral shape in the slope models (03, 04.1, 05, 06.1) and
# CV models (03, 07). AIC from ML fits, dAIC relative to the model without shape.

## S5: AIC, slope models with/without floral shape ####
S5 <- dplyr::bind_rows(
  read_csv(file.path(tab_dir, "03_aic_slopes_shape_tube.csv"),   show_col_types = FALSE),
  read_csv(file.path(tab_dir, "04.1_aic_slopes_shape_tube.csv"), show_col_types = FALSE),
  read_csv(file.path(tab_dir, "05_aic_slopes_shape_tube.csv"),   show_col_types = FALSE),
  read_csv(file.path(tab_dir, "06.1_aic_slopes_shape_tube.csv"), show_col_types = FALSE)) %>%
  dplyr::transmute(Model = model, `Floral shape term` = term, df,
                   AIC = round(AIC, 1), dAIC = round(dAIC, 1))
write_csv(S5, file.path(tab_dir, "S5_AIC_floral_shape_slopes.csv"))

## S6: AIC, CV models with/without floral shape ####
S6 <- dplyr::bind_rows(
  read_csv(file.path(tab_dir, "03_aic_CV_shape_tube.csv"), show_col_types = FALSE),
  read_csv(file.path(tab_dir, "07_aic_CV_shape_tube.csv"), show_col_types = FALSE)) %>%
  dplyr::transmute(Model = model, `Floral shape term` = term, df,
                   AIC = round(AIC, 1), dAIC = round(dAIC, 1))
write_csv(S6, file.path(tab_dir, "S6_AIC_floral_shape_CV.csv"))

## S4: F-tests of floral shape / corolla tube as fixed effects ####
S4 <- dplyr::bind_rows(
  read_csv(file.path(tab_dir, "03_anova_slopes_shape_tube.csv"),   show_col_types = FALSE),
  read_csv(file.path(tab_dir, "04.1_anova_slopes_shape_tube.csv"), show_col_types = FALSE),
  read_csv(file.path(tab_dir, "05_anova_slopes_shape_tube.csv"),   show_col_types = FALSE),
  read_csv(file.path(tab_dir, "06.1_anova_slopes_shape_tube.csv"), show_col_types = FALSE),
  read_csv(file.path(tab_dir, "03_anova_CV_shape_tube.csv"),       show_col_types = FALSE),
  read_csv(file.path(tab_dir, "07_anova_CV_shape_tube.csv"),       show_col_types = FALSE)) %>%
  dplyr::transmute(Model = model,
                   Term = dplyr::recode(term, flower_shape = "Floral shape",
                                        corolla_tube = "Tubular vs non-tubular",
                                        `mean_altitude_scaled:corolla_tube` = "Altitude x tubular"),
                   NumDF, DenDF = round(DenDF, 1), F = round(`F value`, 2),
                   p = fmt_p3(`Pr(>F)`))
write_csv(S4, file.path(tab_dir, "S4_ANOVA_floral_shape.csv"))
