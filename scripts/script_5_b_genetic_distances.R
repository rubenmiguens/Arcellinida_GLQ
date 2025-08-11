#!/usr/bin/env Rscript
# Intra‑OTU genetic diversity by region
# -------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------------------
#   • Merge Mediterranean and Temperate abundance tables with environmental
#     metadata (bio_* variables + elevation), mainly so region labels are set.
#   • For each OTU, calculate the mean pairwise raw p‑distance (intra‑OTU
#     diversity) from the alignment.
#   • Produce a box‑and‑jitter plot comparing intra‑OTU diversity between
#     Mediterranean and Temperate regions.
#
# Inputs --------------------------------------------------------------------
#   • metadata – columns: id_sample, bio_* variables, elevation (for join key)
#   • abundances_unique_mediterranean, abundances_unique_Temperate
#   • alignment_dnabin – DNAbin object with names matching UniqueID
#
# Output --------------------------------------------------------------------
#   • Boxplot of intra‑OTU mean pairwise distance per region
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ape)    # dist.dna()
})

# ---------------------------------------------------------------------------
# 1. Join metadata just to standardise locality keys ------------------------
# ---------------------------------------------------------------------------

metadata_clean <- metadata %>%
  select(Localities = id_sample) %>%
  mutate(Localities = tolower(Localities))

abu_med  <- abundances_unique_mediterranean %>% mutate(Localities = tolower(Localities))
abu_temp <- abundances_unique_Temperate       %>% mutate(Localities = tolower(Localities))

med  <- left_join(abu_med,  metadata_clean, by = "Localities") %>% mutate(region = "Mediterranean")
temp <- left_join(abu_temp, metadata_clean, by = "Localities") %>% mutate(region = "Temperate")

# ---------------------------------------------------------------------------
# 2. Mean pairwise genetic distance per OTU ---------------------------------
# ---------------------------------------------------------------------------

all_abund <- bind_rows(med, temp)
otus      <- unique(all_abund$OTU)

mean_distances <- numeric(length(otus))
for (i in seq_along(otus)) {
  otu <- otus[i]
  ids <- all_abund$UniqueID[all_abund$OTU == otu]
  aln <- alignment_dnabin[names(alignment_dnabin) %in% ids]
  mean_distances[i] <- if (length(aln) > 1) mean(dist.dna(aln, model = "raw")) else NA_real_
}

mol_div <- tibble(OTU = as.character(otus), mean_distance = mean_distances)

# ---------------------------------------------------------------------------
# 3. Attach region info per OTU (based on where centroid was computed) ------
# ---------------------------------------------------------------------------

otu_region <- all_abund %>%
  group_by(OTU) %>%
  summarise(region = dplyr::first(region), .groups = "drop") %>%
  mutate(OTU = as.character(OTU))

mol_div <- mol_div %>% left_join(otu_region, by = "OTU")

# ---------------------------------------------------------------------------
# 4. Plot -------------------------------------------------------------------
# ---------------------------------------------------------------------------

ggplot(mol_div, aes(region, mean_distance, fill = region)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.8, shape = 21, colour = "black") +
  scale_fill_manual(values = c(Mediterranean = "#DDCC77", Temperate = "#332288")) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Intra‑OTU genetic diversity by region",
       x = "Region", y = "Mean pairwise distance (raw model)")
