#!/usr/bin/env Rscript
# OTU niche PCA, variable importance, and regional contrasts
# ----------------------------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------------------
#   • Merge abiotic metadata (bio_* vars + elevation) with Mediterranean and
#     Temperate OTU tables.
#   • Compute the niche centroid (mean abiotic conditions) per OTU × region.
#   • Run a global PCA on all centroids and inspect loadings.
#   • Test each variable for regional differences via one‑way ANOVA and plot
#     significant variables ranked by F‑statistic.
#   • Perform separate PCAs for each region and visualise the PC1 loadings side
#     by side to highlight which abiotic factors drive niches within each biome.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, ggplot2, tidyr, tibble
  library(ggfortify)   # autoplot() for prcomp
  library(broom)       # tidy() for ANOVA output
})

# ---------------------------------------------------------------------------
# 1. Merge metadata with abundance tables -----------------------------------
# ---------------------------------------------------------------------------

meta_vars <- metadata %>%
  select(Localities = id_sample, starts_with("bio_"), elevation) %>%
  mutate(Localities = tolower(Localities))

abu_med  <- abundances_unique_mediterranean %>% mutate(Localities = tolower(Localities))
abu_temp <- abundances_unique_Temperate       %>% mutate(Localities = tolower(Localities))

med  <- left_join(abu_med,  meta_vars, by = "Localities")
temp <- left_join(abu_temp, meta_vars, by = "Localities")

# ---------------------------------------------------------------------------
# 2. Niche centroids per OTU × region ---------------------------------------
# ---------------------------------------------------------------------------

niche_med  <- med  %>% group_by(OTU) %>% summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE), .groups = "drop") %>% mutate(region = "Mediterranean")
niche_temp <- temp %>% group_by(OTU) %>% summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE), .groups = "drop") %>% mutate(region = "Temperate")

niche_all <- bind_rows(niche_med, niche_temp) %>% mutate(OTU = as.character(OTU))

# ---------------------------------------------------------------------------
# 3. Global PCA and biplot ---------------------------------------------------
# ---------------------------------------------------------------------------

global_pca <- prcomp(niche_all %>% select(-OTU, -region), scale. = TRUE)

autoplot(global_pca, data = niche_all, colour = "region", loadings = TRUE, loadings.label = TRUE) +
  theme_minimal() +
  labs(title = "Global PCA of OTU niche centroids", colour = "Region")

# Inspect top loadings for PC1 / PC2 ---------------------------------------
loadings_tbl <- as_tibble(global_pca$rotation, rownames = "Variable")
print(
  loadings_tbl %>%
    arrange(desc(abs(PC1))) %>%
    select(Variable, PC1, PC2) %>%
    slice_head(n = 10)
)

# ---------------------------------------------------------------------------
# 4. One‑way ANOVA per variable (Mediterranean vs Temperate) -----------------
# ---------------------------------------------------------------------------

anova_results <- niche_all %>%
  pivot_longer(cols = -c(OTU, region), names_to = "variable", values_to = "value") %>%
  group_by(variable) %>%
  do(broom::tidy(aov(value ~ region, data = .))) %>%
  ungroup() %>%
  filter(term == "region")

signif_vars <- anova_results %>% filter(p.value < 0.05) %>% arrange(desc(statistic))

# Bar plot of significant variables ----------------------------------------

ggplot(signif_vars, aes(reorder(variable, statistic), statistic)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Abiotic variables differing between regions (ANOVA)",
       x = "Abiotic variable", y = "F‑statistic")

# ---------------------------------------------------------------------------
# 5. Separate PCAs by region and compare loadings ---------------------------
# ---------------------------------------------------------------------------

pca_med  <- prcomp(select(med,  starts_with("bio_"), elevation),  scale. = TRUE)
pca_temp <- prcomp(select(temp, starts_with("bio_"), elevation),  scale. = TRUE)

load_med  <- as_tibble(pca_med$rotation[, 1, drop = FALSE],  rownames = "variable") %>% mutate(region = "Mediterranean", abs_PC1 = abs(PC1))
load_temp <- as_tibble(pca_temp$rotation[, 1, drop = FALSE], rownames = "variable") %>% mutate(region = "Temperate",     abs_PC1 = abs(PC1))

loadings_total <- bind_rows(load_med, load_temp) %>% arrange(desc(abs_PC1))

# Stacked bar plot of PC1 loadings -----------------------------------------

ggplot(loadings_total, aes(reorder(variable, abs_PC1), PC1, fill = region)) +
  geom_col(position = position_dodge(width = 0.8)) +
  coord_flip() +
  scale_fill_manual(values = c(Mediterranean = "#DDCC77", Temperate = "#332288")) +
  theme_minimal() +
  labs(title = "PC1 loadings by region", x = "Abiotic variable", y = "PC1 loading")
