#!/usr/bin/env Rscript
# Local haplotype richness by biome visualised as offset pie charts over Iberia
# ---------------------------------------------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------------------
#   • Combine Mediterranean and Temperate abundance tables and tag them with a
#     general biome label.
#   • For each locality, count the number of unique haplotypes contributed by
#     each biome.
#   • Compute proportions so they can be plotted as small pie charts. Each pie
#     is jittered away from the true coordinates to avoid overlap, with a thin
#     connector segment back to the real location.
#   • Overlay kernel‑density contours for Temperate (blue) and Mediterranean
#     (brown) points on a grey Iberian basemap.
#
# Inputs --------------------------------------------------------------------
#   • `abundances_unique_Temperate` and `abundances_unique_mediterranean`
#     containing at least: Haplotipo, Localities, lat, lon.
#
# Output --------------------------------------------------------------------
#   • A ggplot object printed to the active device: map + KDE + offset pies.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(sf)
  library(ggforce)     # geom_arc_bar()
  library(tidyr)
  library(rnaturalearth)
  library(rnaturalearthdata)
})

# ---------------------------------------------------------------------------
# 1. Data preparation --------------------------------------------------------
# ---------------------------------------------------------------------------

abundances_unique_Temperate$BiomeGeneral      <- "Temperate"
abundances_unique_mediterranean$BiomeGeneral <- "Mediterranean"

df <- bind_rows(abundances_unique_Temperate, abundances_unique_mediterranean)

# Iberian basemap -----------------------------------------------------------
iberia <- ne_countries(scale = "medium", country = c("Spain", "Portugal"),
                       returnclass = "sf")

# Haplotype richness per locality × biome -----------------------------------
haplo_summary <- df %>%
  group_by(Localities, lat, lon, BiomeGeneral) %>%
  summarise(unique_haplotypes = n_distinct(Haplotipo), .groups = "drop")

# Convert to proportional slices -------------------------------------------
haplo_props <- haplo_summary %>%
  group_by(Localities) %>%
  mutate(total = sum(unique_haplotypes),
         prop  = unique_haplotypes / total,
         end   = cumsum(prop),
         start = lag(end, default = 0)) %>%
  ungroup()

# Jitter pies to avoid overlap ---------------------------------------------
set.seed(42)
haplo_props <- haplo_props %>%
  group_by(Localities) %>%
  mutate(lon_jit = lon + runif(1, -0.4, 0.4),
         lat_jit = lat + runif(1, -0.4, 0.4)) %>%
  ungroup()

# Keep original & jittered coords for link segments -------------------------
centers <- haplo_props %>%
  distinct(Localities, lon_orig = lon, lat_orig = lat, lon_jit, lat_jit)

# ---------------------------------------------------------------------------
# 2. Visualisation -----------------------------------------------------------
# ---------------------------------------------------------------------------

ggplot() +
  # 2.1. Basemap
  geom_sf(data = iberia, fill = "gray90", colour = "gray30", linewidth = 0.6) +
  
  # 2.2. KDE contours – Temperate
  stat_density_2d(data = df %>% filter(BiomeGeneral == "Temperate"),
                  aes(lon, lat), colour = "#332288", linewidth = 0.4,
                  geom = "density_2d", n = 200, show.legend = FALSE) +
  
  # 2.3. KDE contours – Mediterranean
  stat_density_2d(data = df %>% filter(BiomeGeneral == "Mediterranean"),
                  aes(lon, lat), colour = "#B8860B", linewidth = 0.4,
                  geom = "density_2d", n = 200, show.legend = FALSE) +
  
  # 2.4. Connector segments
  geom_segment(data = centers,
               aes(x = lon_orig, y = lat_orig, xend = lon_jit, yend = lat_jit),
               colour = "grey40", linewidth = 0.3, alpha = 0.8) +
  
  # 2.5. Offset pie charts
  geom_arc_bar(data = haplo_props,
               aes(x0 = lon_jit, y0 = lat_jit,
                   r0 = 0, r = 0.3,
                   start = 2 * pi * start,
                   end   = 2 * pi * end,
                   fill  = BiomeGeneral),
               colour = "black", size = 0.2, alpha = 0.95) +
  
  # 2.6. Styling
  scale_fill_manual(values = c(Temperate = "#332288", Mediterranean = "#DDCC77")) +
  coord_sf(xlim = c(-10, 5), ylim = c(35, 45), expand = FALSE) +
  theme_minimal() +
  theme(legend.position = "none", panel.grid = element_blank()) +
  labs(title = "Local haplotype richness by biome (offset pies)",
       x = "Longitude", y = "Latitude")
