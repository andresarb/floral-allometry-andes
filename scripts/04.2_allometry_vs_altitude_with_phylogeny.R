# scripts/04.2_allometry_vs_altitude_with_phylogeny.R
# Effect of altitude on allometric slopes accounting for phylogeny (PGLS).
# The phylogeny is taken from the Open Tree of Life (internet needed).
# Slopes are averaged per species, and PGLS is run (1) for each slope type and
# (2) for the mean slope over all types (caper::pgls needs one row per species).

#* Loads options and datasets ####
source("scripts/00_setup.R")

#* Phylogenetic packages
library(rotl)
library(ape)
library(caper)

combined_clean_file <- file.path(clean_dir, "all_species_combined_clean.csv")
combined_clean <- read.csv(combined_clean_file, stringsAsFactors = FALSE)

#* Slopes from 03 ####
slopes_directed <- read.csv(file.path(tab_dir, "03_slopes_directed_raw.csv"),
                            stringsAsFactors = FALSE) %>%
  dplyr::mutate(slope_type3 = factor(slope_type3, levels = slope_type3_levels))

#* Mean altitude per species
altitude_data <- combined_clean %>%
  group_by(species) %>%
  summarise(mean_altitude = round(mean(altitude, na.rm = TRUE)), .groups = "drop")

#* Mean slope per species and slope type ####
slopes_species <- slopes_directed %>%
  dplyr::group_by(species, slope_type3) %>%
  dplyr::summarise(slope = mean(slope, na.rm = TRUE), .groups = "drop") %>%
  dplyr::left_join(altitude_data, by = "species") %>%
  dplyr::rename(type = slope_type3) %>%
  dplyr::mutate(mean_altitude_scaled = as.numeric(scale(mean_altitude)))

#* Query Open Tree of Life ####
species_names <- unique(slopes_species$species) %>%
  str_replace("_", " ")

cat("Querying Open Tree of Life for", length(species_names), "species...\n")
taxa_matched <- tnrs_match_names(species_names, context_name = "Land plants")

#* Check matches
match_summary <- taxa_matched %>%
  dplyr::select(search_string, unique_name, approximate_match, score, flags) %>%
  mutate(
    status = case_when(
      is.na(unique_name)        ~ "NOT FOUND",
      approximate_match == TRUE ~ "APPROXIMATE MATCH - check manually",
      score < 0.9               ~ "LOW CONFIDENCE - check manually",
      TRUE                      ~ "OK"
    )
  )

cat("\n--- Species match summary ---\n")
print(match_summary)

cat("\nNot found or problematic:\n")
print(match_summary %>% filter(status != "OK"))

n_not_found <- sum(match_summary$status == "NOT FOUND")
if (n_not_found > 5) {
  warning(paste(n_not_found, "species not found in OTL. Fix species names before proceeding."))
}

#* Get phylogeny ####
taxa_ok <- taxa_matched %>%
  filter(!is.na(ott_id), !grepl("extinct", flags))

cat("\nRetrieving phylogeny for", nrow(taxa_ok), "species...\n")
tree <- tol_induced_subtree(ott_ids = taxa_ok$ott_id, label_format = "name")

#* Clean tip labels
tree$tip.label <- str_replace_all(tree$tip.label, "_ott\\d+", "")
tree$tip.label <- str_replace_all(tree$tip.label, " ", "_")

cat("\nSpecies in tree:\n")
print(tree$tip.label)

cat("\nSpecies NOT in tree:\n")
missing_from_tree <- setdiff(str_replace(species_names, " ", "_"), tree$tip.label)
print(missing_from_tree)

#* Branch lengths (Grafen)
tree <- compute.brlen(tree)

#* Prepare data for PGLS ####
slopes_pgls <- slopes_species %>%
  filter(str_replace(species, "_", " ") %in% taxa_ok$search_string |
           species %in% tree$tip.label)

#* PGLS approach 1: separately per slope type ####
run_pgls <- function(slope_type, data, tree) {

  df <- data %>%
    filter(type == slope_type) %>%
    group_by(species) %>%
    summarise(
      slope                = mean(slope, na.rm = TRUE),
      mean_altitude_scaled = mean(mean_altitude_scaled, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    as.data.frame() %>%
    filter(species %in% tree$tip.label)

  tree_sub <- drop.tip(tree, setdiff(tree$tip.label, df$species))

  if (nrow(df) < 5) {
    cat("Not enough species for PGLS in type:", slope_type, "\n")
    return(NULL)
  }

  comp_data <- comparative.data(
    phy       = tree_sub,
    data      = df,
    names.col = "species",
    vcv       = TRUE
  )

  pgls_mod <- pgls(slope ~ mean_altitude_scaled, data = comp_data, lambda = "ML")

  cat("\n--- PGLS results for type:", slope_type, "---\n")
  cat("Lambda (ML estimate):", pgls_mod$param["lambda"], "\n")
  print(summary(pgls_mod))

  return(pgls_mod)
}

pgls_results <- list()
for (slope_type in levels(slopes_pgls$type)) {
  pgls_results[[slope_type]] <- run_pgls(slope_type, slopes_pgls, tree)
}

#* Summary table ####
pgls_summary <- purrr::map_dfr(names(pgls_results), function(type_name) {
  mod <- pgls_results[[type_name]]
  if (is.null(mod)) {
    return(data.frame(type = type_name, lambda = NA, p_altitude = NA,
                      estimate = NA, stringsAsFactors = FALSE))
  }
  s <- summary(mod)
  data.frame(
    type       = type_name,
    lambda     = round(mod$param["lambda"], 3),
    estimate   = round(s$coefficients["mean_altitude_scaled", "Estimate"], 4),
    p_altitude = round(s$coefficients["mean_altitude_scaled", "Pr(>|t|)"], 4),
    stringsAsFactors = FALSE
  )
})

print(pgls_summary)

#* PGLS approach 2: combined (slopes averaged across all types) ####
slopes_avg <- slopes_pgls %>%
  group_by(species) %>%
  summarise(
    slope                = mean(slope, na.rm = TRUE),
    mean_altitude_scaled = mean(mean_altitude_scaled, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  as.data.frame() %>%
  filter(species %in% tree$tip.label)

tree_avg <- drop.tip(tree, setdiff(tree$tip.label, slopes_avg$species))

comp_data_avg <- comparative.data(
  phy       = tree_avg,
  data      = slopes_avg,
  names.col = "species",
  vcv       = TRUE
)

pgls_avg <- pgls(slope ~ mean_altitude_scaled, data = comp_data_avg, lambda = "ML")

cat("\n--- PGLS combined (slopes averaged across types) ---\n")
cat("Lambda (ML estimate):", pgls_avg$param["lambda"], "\n")
print(summary(pgls_avg))

s_avg <- summary(pgls_avg)
pgls_combined_row <- data.frame(
  type       = "combined_all_types",
  lambda     = round(pgls_avg$param["lambda"], 3),
  estimate   = round(s_avg$coefficients["mean_altitude_scaled", "Estimate"], 4),
  p_altitude = round(s_avg$coefficients["mean_altitude_scaled", "Pr(>|t|)"], 4),
  stringsAsFactors = FALSE
)

#* Table S2 ####
pgls_table_S2 <- rbind(pgls_summary, pgls_combined_row)
write_csv(pgls_table_S2,
          file.path(tab_dir, "S2_pgls_altitude_slope.csv"))

write_csv(match_summary,
          file.path(tab_dir, "04.2_otl_species_match_summary.csv"))

#* Plot ####
plot_phylo <- ggplot(slopes_species, aes(x = mean_altitude, y = slope, color = type)) +
  geom_point(alpha = 0.5, size = 2) +
  geom_smooth(method = "lm") +
  coord_cartesian(ylim = c(-2, 3.2)) +
  annotate("text", x = Inf, y = -Inf,
           label = paste0("PGLS per type (lambda estimated by ML)\n"),
           hjust = 1.02, vjust = -0.3, size = 3) +
  scale_color_manual(values = slope_type3_colors, labels = slope_type3_labels) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.text  = element_text(size = 10),
    legend.title = element_text(size = 11),
    plot.title   = element_text(hjust = 0.5)
  ) +
  labs(
    x     = "Altitude (m)",
    y     = "Allometric slope (species mean)",
    color = NULL,
    title = "Altitude vs allometric slopes (species means, PGLS)"
  )

plot_phylo

ggsave(
  filename = file.path(fig_dir, "allometric_slopes_vs_altitude_Phylo.png"),
  plot   = plot_phylo,
  width  = 6, height = 5, units = "in", dpi = 300
)
