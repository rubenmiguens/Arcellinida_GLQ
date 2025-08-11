#!/usr/bin/env Rscript
# Spatial KDE, Moran's I and lag plot for OTU / unique‑sequence ratio
# -------------------------------------------------------------------
# Date   : 2025-04-29
#
# Inputs  (objects already in workspace)
#   • metadata – data frame with columns: lat, lon, country2, ecology,
#                total_arcellinida_otus, Secuencias_Unicas_Arcellnida, Biome2
#   • coordinates are in WGS84 (lon/lat)
#
# Outputs
#   • KDE map over Iberia highlighting sites with ratio < 0.5
#   • Global & biome‑specific Moran's I
#   • Lag–ratio scatter plot coloured by biome
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, ggplot2, tidyr
  library(sf)          # vector GIS
  library(maps)        # world polygons
  library(MASS)        # kde2d()
  library(ggspatial)   # north arrow & scale bar
  library(spdep)       # Moran's I
  library(ggtext)      # markdown axis labels if needed
})

# ---------------------------------------------------------------------------
# 1. Pre‑filter metadata -----------------------------------------------------
# ---------------------------------------------------------------------------

metadata <- metadata %>%
  separate(coordenates2, into = c("lat", "lon"), sep = ",", convert = TRUE)

filtered_data2 <- metadata %>%
  filter(ecology == "soil", country2 %in% c("Spain", "Portugal")) %>%
  mutate(ratio = total_arcellinida_otus / Secuencias_Unicas_Arcellnida)

# ---------------------------------------------------------------------------
# 2. Iberian basemap ---------------------------------------------------------
# ---------------------------------------------------------------------------

iberia <- st_as_sf(map("world", plot = FALSE, fill = TRUE)) %>%
  filter(ID %in% c("Spain", "Portugal")) %>%
  st_transform(4326)

# ---------------------------------------------------------------------------
# 3. KDE for ratio < 0.5 -----------------------------------------------------
# ---------------------------------------------------------------------------


metadata <- metadata %>%
  filter(!is.na(lat), !is.na(lon), !is.na(ecology))  # seguridad por si hay NAs


filtered_data2 <- metadata %>%
  filter(ecology == "soil", country2 %in% c("Spain", "Portugal")) %>%
  mutate(ratio = total_arcellinida_otus / Secuencias_Unicas_Arcellnida)


df_sf <- st_as_sf(filtered_data2, coords = c("lon", "lat"), crs = 4326)


world <- st_as_sf(map("world", plot = FALSE, fill = TRUE))
iberia <- world %>% filter(ID %in% c("Spain", "Portugal")) %>%
  st_transform(crs = 4326)


filtered_low_ratio <- filtered_data2 %>% filter(ratio < 0.5)
coords <- as.matrix(filtered_low_ratio[, c("lon", "lat")])


lims <- st_bbox(iberia)

kde <- kde2d(
  x = coords[, 1],
  y = coords[, 2],
  h = c(bandwidth.nrd(coords[, 1]), bandwidth.nrd(coords[, 2])),
  lims = c(lims$xmin, lims$xmax, lims$ymin, lims$ymax),
  n = 400
)


kde_df <- expand.grid(lon = kde$x, lat = kde$y)
kde_df$density <- as.vector(kde$z)


kde_sf <- st_as_sf(kde_df, coords = c("lon", "lat"), crs = 4326)
kde_masked <- st_intersection(kde_sf, iberia)

kde_masked_df <- kde_masked %>%
  mutate(lon = st_coordinates(.)[, 1],
         lat = st_coordinates(.)[, 2],
         density = as.numeric(density)) %>% 
  st_drop_geometry()

gradiente_colores <- c("#e0f3db", "#a8ddb5", "#7bccc4", "#43a2ca", "#0868ac")



ggplot() +
  geom_sf(data = iberia, fill = "gray90", color = "black") +
  geom_tile(data = kde_masked_df, aes(x = lon, y = lat, fill = density), alpha = 0.9) +
  geom_contour(data = kde_masked_df, aes(x = lon, y = lat, z = density), color = "black", size = 0.3) +
  scale_fill_gradientn(colors = gradiente_colores, name = "Densidad\n(ratio < 0.5)") +
  geom_point(data = filtered_data2,
             aes(x = as.numeric(lon), y = as.numeric(lat), color = ratio),
             size = 6, alpha = 0.9) +
  scale_color_viridis_c(option = "plasma", name = "Ratio\nOTUs/Únicas") +
  
  coord_sf(xlim = c(-10, 5), ylim = c(35, 45), expand = FALSE) +
  labs(title = "Spatial distribution (KDE and non-overlapping points with ratio < 0.5)",
       x = "Longitude", y = "Latitude") +
  theme_minimal() +
  annotation_scale(location = "bl") +
  annotation_north_arrow(location = "tl", which_north = "true", style = north_arrow_fancy_orienteering())

# ---------------------------------------------------------------------------
# 5. Global Moran's I --------------------------------------------------------
# ---------------------------------------------------------------------------

coords <- as.matrix(filtered_data2[ , c("lon", "lat")])
nb      <- knn2nb(knearneigh(coords, k = 4))
listw   <- nb2listw(nb, style = "W")

global_moran <- moran.test(filtered_data2$ratio, listw)
print(global_moran)

# Monte‑Carlo permutation (999 reps)
moran.mc(filtered_data2$ratio, listw, nsim = 999)

# ---------------------------------------------------------------------------
# 6. Biome‑specific Moran's I and lag plot -----------------------------------
# ---------------------------------------------------------------------------

filtered_data2 <- filtered_data2 %>% filter(!is.na(Biome2))
lag_ratio <- lag.listw(listw, filtered_data2$ratio)

moran_df <- filtered_data2 %>%
  mutate(lagged_ratio = lag_ratio, Biome2 = as.factor(Biome2))

calc_moran <- function(df) {
  nb  <- knn2nb(knearneigh(as.matrix(df[ , c("lon", "lat")]), k = 4))
  lw  <- nb2listw(nb, style = "W")
  mt  <- moran.test(df$ratio, lw)
  tibble(moran_I = mt$estimate[["Moran I statistic"]], p_value = mt$p.value)
}

biome_stats <- moran_df %>%
  group_by(Biome2) %>%
  filter(n() >= 6) %>%
  group_modify(~ calc_moran(.x)) %>%
  ungroup()
print(biome_stats)

# colours / shapes -----------------------------------------------------------
col_biome <- c("Mediterranean Forests, Woodlands & Scrub"  = "#DDCC77",
               "Temperate Broadleaf & Mixed Forests"       = "#332288")
shape_biome <- c("Mediterranean Forests, Woodlands & Scrub"  = 24,
                 "Temperate Broadleaf & Mixed Forests"       = 21)

# lag‑ratio scatter ----------------------------------------------------------

ggplot(moran_df, aes(ratio, lagged_ratio)) +
  geom_smooth(method = "lm", colour = "black", linetype = "dashed", se = FALSE, size = 1) +
  geom_smooth(aes(colour = Biome2), method = "lm", se = FALSE, size = 1) +
  geom_point(aes(fill = Biome2, shape = Biome2), colour = "black", size = 6, stroke = 0.4, alpha = 0.85) +
  scale_fill_manual(values = col_biome) +
  scale_colour_manual(values = col_biome) +
  scale_shape_manual(values = shape_biome) +
  labs(title = "Spatial lag vs. ratio by biome",
       subtitle = sprintf("Global Moran's I ≈ %.3f, p ≈ %.3g", global_moran$estimate[["Moran I statistic"]], global_moran$p.value),
       x = "OTUs / unique sequences ratio", y = "Spatial lag (mean of neighbors)") +
  theme_minimal() +
  theme(legend.position = "none")
