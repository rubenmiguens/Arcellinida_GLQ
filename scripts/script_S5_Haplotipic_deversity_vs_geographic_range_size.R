#!/usr/bin/env Rscript
# Molecular Diversity vs Geographic Range Size
# -------------------------------------------------------------
# Date   : 2025‑04‑29
#
# Description --------------------------------------------------
# This script illustrates how to
#   1. merge per‑region abundance tables,
#   2. quantify haplotype richness per OTU & region,
#   3. estimate geographic range size (km²) via convex‑hull area,
#   4. test Spearman rank correlations between log10(area) and
#      haplotype richness for each region, and
#   5. create a publication‑ready ggplot2 figure.
#
# Input --------------------------------------------------------
# ‑ Two data frames already present in the workspace:
#     * `abundances_unique_mediterranean`
#     * `abundances_unique_temperate`
#   Each must contain the variables:
#     OTU | Haplotipo | lat | lon
#
# Output -------------------------------------------------------
# ‑ Printed correlation statistics for each region
# ‑ Saved figure: "haplotype_diversity_vs_area.png"
#

library(tidyverse)   # dplyr, ggplot2, etc.
library(sf)          # spatial operations
library(glue)        # string interpolation for annotations

# -------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------

# Build convex‑hull polygons per OTU × region --------------------
create_polygons_by_otu_region <- function(df, crs_from = 4326, crs_to = 3857) {
  df_sf <- st_as_sf(df, coords = c("lon", "lat"), crs = crs_from) %>%
    st_transform(crs_to)
  
  df_sf %>%
    group_by(OTU, region) %>%
    summarise(geometry = st_combine(geometry), .groups = "drop") %>%
    st_convex_hull()
}

# Spearman correlation wrapper -----------------------------------
calc_spearman <- function(area, haplotype_richness) {
  cor.test(area, haplotype_richness, method = "spearman")
}

# -------------------------------------------------------------
# Data wrangling
# -------------------------------------------------------------

message("[1/5] Tagging data frames with region labels…")

abund_mediterranean <- abundances_unique_mediterranean %>%
  mutate(region = "Mediterranean")

abund_temperate <- abundances_unique_Temperate %>%
  mutate(region = "Temperate")

abund_total <- bind_rows(abund_mediterranean, abund_temperate)

# Haplotype richness per OTU × region ---------------------------
message("[2/5] Calculating haplotype richness…")

haplo_div <- abund_total %>%
  group_by(OTU, region) %>%
  summarise(haplotype_n = n_distinct(Haplotipo), .groups = "drop")

# Range area per OTU × region -----------------------------------
message("[3/5] Building convex‑hull polygons…")

polygons_all <- create_polygons_by_otu_region(abund_total)
areas_m2     <- st_area(polygons_all)

range_area <- polygons_all %>%
  st_drop_geometry() %>%
  mutate(area_km2 = as.numeric(areas_m2) / 1e6)  # m² → km²

# Merge diversity + area ----------------------------------------
message("[4/5] Merging diversity and area tables…")

haplo_area <- range_area %>%
  left_join(haplo_div, by = c("OTU", "region"))

# -------------------------------------------------------------
# Correlation analyses
# -------------------------------------------------------------

message("[5/5] Running Spearman correlations…")

cor_mediterranean <- calc_spearman(
  haplo_area$area_km2[haplo_area$region == "Mediterranean"],
  haplo_area$haplotype_n[haplo_area$region == "Mediterranean"]
)

cor_temperate <- calc_spearman(
  haplo_area$area_km2[haplo_area$region == "Temperate"],
  haplo_area$haplotype_n[haplo_area$region == "Temperate"]
)

print(list(Mediterranean = cor_mediterranean, Temperate = cor_temperate))

# -------------------------------------------------------------
# Plot
# -------------------------------------------------------------

rho_m <- round(cor_mediterranean$estimate, 3)
p_m   <- format.pval(cor_mediterranean$p.value, digits = 3, eps = .001)
anno_m <- glue("Mediterranean\nρ = {rho_m}\np = {p_m}")

rho_t <- round(cor_temperate$estimate, 3)
p_t   <- format.pval(cor_temperate$p.value, digits = 3, eps = .001)
anno_t <- glue("Temperate\nρ = {rho_t}\np = {p_t}")

fig <- ggplot(haplo_area, aes(x = area_km2, y = haplotype_n)) +
  geom_point(aes(fill = region, shape = region),
             size = 5, alpha = 0.85, colour = "black", stroke = 0.5) +
  scale_x_log10() +
  geom_smooth(aes(colour = region), method = "lm", formula = y ~ log(x),
              se = FALSE, linetype = "dashed", size = 1) +
  scale_fill_manual(values = c(Temperate = "#332288", Mediterranean = "#DDCC77")) +
  scale_shape_manual(values = c(Temperate = 21, Mediterranean = 24)) +
  scale_colour_manual(values = c(Temperate = "#332288", Mediterranean = "#DDCC77")) +
  labs(
    title = "Molecular diversity vs geographic range size by region",
    x = "Range size (km², log10 scale)",
    y = "Number of haplotypes",
    fill   = "Region",
    shape  = "Region",
    colour = "Trend"
  ) +
  annotate("text",
           x = min(haplo_area$area_km2, na.rm = TRUE) * 1.3,
           y = max(haplo_area$haplotype_n, na.rm = TRUE) * 0.95,
           label = anno_m, hjust = 0, size = 4.5,
           colour = "#DDCC77") +
  annotate("text",
           x = min(haplo_area$area_km2, na.rm = TRUE) * 1.3,
           y = max(haplo_area$haplotype_n, na.rm = TRUE) * 0.75,
           label = anno_t, hjust = 0, size = 4.5,
           colour = "#332288") +
  theme_minimal(base_size = 14)

# Save -----------------------------------------------------------

ggsave("haplotype_diversity_vs_area.png", fig, width = 8, height = 6, dpi = 300)

message("Plot saved → haplotype_diversity_vs_area.png")
