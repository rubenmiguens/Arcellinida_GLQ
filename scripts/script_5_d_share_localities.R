#!/usr/bin/env Rscript
# OTU co-occurrence patterns across locality types and main biome
# ---------------------------------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------
#   Combines Mediterranean and Temperate abundance tables (provided in the
#   workspace) to analyse how each OTU co‑occurs across different locality
#   types—‘Solo’, ‘Shared same biome’, ‘Shared other biome’—and plots the
#   proportions per OTU, faceted by its dominant biome.
#
#   **Note:** we avoid naming any object `df` because that masks the built‑in
#   stats::df() function. Instead we use `abund_df`.
#
# Inputs --------------------------------------------------------
#   • abundances_unique_Temperate
#   • abundances_unique_mediterranean
#       columns required: OTU, Localities, BiomaGeneral (added below)
#
# Output --------------------------------------------------------
#   • Stacked‑bar ggplot printed to the active device
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# ---------------------------------------------------------------------------
# 1. Merge tables and tag biome ---------------------------------------------
# ---------------------------------------------------------------------------

abundances_unique_Temperate      <- abundances_unique_Temperate      %>% mutate(BiomaGeneral = "Temperate")
abundances_unique_mediterranean <- abundances_unique_mediterranean %>% mutate(BiomaGeneral = "Mediterranean")

abund_df <- bind_rows(abundances_unique_Temperate, abundances_unique_mediterranean)

# ---------------------------------------------------------------------------
# 2. Locality classification -------------------------------------------------
# ---------------------------------------------------------------------------

otu_localities <- abund_df %>% distinct(OTU, Localities, BiomaGeneral)

locality_status <- otu_localities %>%
  group_by(Localities) %>%
  summarise(n_OTUs   = n_distinct(OTU),
            n_biomes = n_distinct(BiomaGeneral), .groups = "drop") %>%
  mutate(LocalityType = case_when(
    n_OTUs == 1       ~ "Solo",
    n_biomes == 1     ~ "Shared same biome",
    n_biomes  > 1     ~ "Shared other biome"
  ))

# ---------------------------------------------------------------------------
# 3. OTU × locality‑type proportions ----------------------------------------
# ---------------------------------------------------------------------------

otu_status <- otu_localities %>%
  left_join(locality_status %>% select(Localities, LocalityType), by = "Localities") %>%
  group_by(OTU, LocalityType) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(OTU) %>% mutate(prop = n / sum(n)) %>% ungroup()

# ---------------------------------------------------------------------------
# 4. Dominant biome for each OTU --------------------------------------------
# ---------------------------------------------------------------------------

otu_biome <- abund_df %>%
  group_by(OTU, BiomaGeneral) %>% summarise(n = n(), .groups = "drop") %>%
  group_by(OTU) %>% slice_max(n, with_ties = FALSE) %>% ungroup()

otu_status <- otu_status %>% mutate(OTU = as.character(OTU))
otu_biome  <- otu_biome  %>% mutate(OTU = as.character(OTU))

otu_status <- otu_status %>%
  left_join(otu_biome, by = "OTU")

# ---------------------------------------------------------------------------
# 5. Plot --------------------------------------------------------------------
# ---------------------------------------------------------------------------

ggplot(otu_status, aes(OTU, prop, fill = LocalityType)) +
  geom_bar(stat = "identity") +
  facet_wrap(~ BiomaGeneral, scales = "free_x") +
  scale_fill_manual(values = c(
    "Solo"                = "gray60",
    "Shared same biome"   = "#0072B2",
    "Shared other biome"  = "#D55E00"
  )) +
  labs(title = "OTU co‑occurrence across locality types and main biome",
       x = "OTU", y = "Proportion of localities", fill = "Co‑occurrence type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text = element_text(face = "bold"))
