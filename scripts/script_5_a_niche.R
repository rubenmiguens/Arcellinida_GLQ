#!/usr/bin/env Rscript
# OTU ecological niche PCA and niche breadth comparison
# ----------------------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------------------
#   • Merge abiotic metadata with Mediterranean and Temperate OTU tables.
#   • Compute the mean environmental conditions (niche centroid) per OTU in
#     each region, then run a PCA to visualise regional separation.
#   • Calculate niche breadth for every OTU (mean SD of abiotic variables) and
#     compare distributions between regions via boxplot + jitter.
#
# Inputs --------------------------------------------------------------------
#   • metadata                       – columns: id_sample, bio_* variables, elevation.
#   • abundances_unique_mediterranean, abundances_unique_Temperate – contain
#       OTU, Localities, Haplotipo, lat, lon, etc.
#
# Outputs -------------------------------------------------------------------
#   • PCA plot (autoplot from ggfortify) of OTU niche centroids coloured by region.
#   • Boxplot of niche breadth (mean SD) per region.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(sf)
  library(ggfortify)  # autoplot for prcomp
})

# ---------------------------------------------------------------------------
# 1. Join environmental metadata to abundance tables ------------------------
# ---------------------------------------------------------------------------

env_vars <- metadata %>%
  dplyr::select(Localities = id_sample, starts_with("bio_"), elevation) %>%
  mutate(Localities = tolower(Localities))

abu_med  <- abundances_unique_mediterranean %>% mutate(Localities = tolower(Localities))
abu_temp <- abundances_unique_Temperate       %>% mutate(Localities = tolower(Localities))

med  <- left_join(abu_med,  env_vars, by = "Localities")
temp <- left_join(abu_temp, env_vars, by = "Localities")

# ---------------------------------------------------------------------------
# 2. Niche centroids (mean abiotic values) per OTU × region ------------------
# ---------------------------------------------------------------------------

niche_med  <- med  %>% group_by(OTU) %>% summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE)) %>% mutate(region = "Mediterranean")
niche_temp <- temp %>% group_by(OTU) %>% summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE)) %>% mutate(region = "Temperate")

niche_all <- bind_rows(niche_med, niche_temp)

# ---------------------------------------------------------------------------
# 3. PCA on niche centroids --------------------------------------------------
# ---------------------------------------------------------------------------

niche_pca <- prcomp(niche_all %>% select(-OTU, -region), scale. = TRUE)

autoplot(niche_pca, data = niche_all, colour = "region") +
  theme_minimal() +
  labs(title = "PCA of OTU ecological niches", colour = "Region")

# ---------------------------------------------------------------------------
# 4. Niche breadth (mean SD of abiotic vars) per OTU × region ---------------
# ---------------------------------------------------------------------------

occurrences <- bind_rows(
  med  %>% mutate(region = "Mediterranean"),
  temp %>% mutate(region = "Temperate")
)

niche_breadth <- occurrences %>%
  group_by(OTU, region) %>%
  summarise(across(c(starts_with("bio_"), elevation), sd, na.rm = TRUE), .groups = "drop") %>%
  rowwise() %>%
  mutate(niche_breadth = mean(c_across(c(starts_with("bio_"), elevation)), na.rm = TRUE)) %>%
  ungroup() %>%
  filter(!is.na(niche_breadth))

# ---------------------------------------------------------------------------
# 5. Plot niche breadth comparison ------------------------------------------
# ---------------------------------------------------------------------------

ggplot(niche_breadth, aes(region, niche_breadth, fill = region)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.8, shape = 21, colour = "black") +
  scale_fill_manual(values = c(Mediterranean = "#DDCC77", Temperate = "#332288")) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Ecological niche breadth by region",
       x = "Region",
       y = "Niche breadth (mean SD of abiotic variables)")