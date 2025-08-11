#!/usr/bin/env Rscript
# Environmental PCA and Haplotype Network in Climate Space
# --------------------------------------------------------
# Date    : 2025-04-29
#
# This script keeps the exact logic of your original Spanish code; only
# inline comments and axis labels have been translated to English. All
# object names (metadata, points_df, edges_df, poblaciones_otu) remain
# unchanged, so you can run it directly in your existing workspace.
# --------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)  # dplyr, ggplot2, tidyr, etc.
})

# 1. Select environmental variables for each sample -------------------------
env_vars <- metadata %>%
  dplyr::select(id_sample, starts_with("bio_"), elevation) %>%
  distinct(id_sample, .keep_all = TRUE) %>%
  drop_na()

# 2. Lower‑case locality names to match metadata IDs -------------------------
points_df <- points_df %>% mutate(id_sample = tolower(Localities))

# 3. Join points with environmental variables -------------------------------
pts_env <- points_df %>% left_join(env_vars, by = "id_sample")

# 4. PCA on scaled environmental variables ----------------------------------
pca_out <- prcomp(pts_env %>% dplyr::select(starts_with("bio_"), elevation) %>% scale(),
                  center = TRUE)

pc_scores <- as.data.frame(pca_out$x)
pts_env$PC1 <- pc_scores$PC1
pts_env$PC2 <- pc_scores$PC2
pts_env$PC3 <- pc_scores$PC3

# Create a rounded lat‑lon key for robust joins -----------------------------
pts_env <- pts_env %>%
  mutate(lat = round(lat, 5), lon = round(lon, 5),
         latlon_key = paste(lat, lon, sep = "_"))

poblaciones_otu <- poblaciones_otu %>%
  mutate(lat = round(lat, 5), lon = round(lon, 5),
         latlon_key = paste(lat, lon, sep = "_"))

# 5. Add nucleotide diversity (π) per OTU × locality ------------------------
pts_env <- pts_env %>%
  left_join(poblaciones_otu %>% dplyr::select(OTU, latlon_key, pi),
            by = c("OTU", "latlon_key"))

# 6. Ensure ID formats match for edge join ----------------------------------
edges_df <- edges_df %>% mutate(from = tolower(from), to = tolower(to))
pts_env  <- pts_env  %>% mutate(UniqueID = tolower(UniqueID))

# 7. Remove geo coordinates from edge list (avoid name clash) ---------------
edges_clean <- edges_df %>% dplyr::select(-any_of(c("x", "y", "xend", "yend")))

# 8. Attach PCA coordinates to each edge end --------------------------------
edges_pca <- edges_clean %>%
  left_join(pts_env %>% dplyr::select(UniqueID, x = PC1, y = PC2),
            by = c("from" = "UniqueID")) %>%
  left_join(pts_env %>% dplyr::select(UniqueID, xend = PC1, yend = PC2),
            by = c("to" = "UniqueID"))

# 9. Plot network in PCA climate space --------------------------------------

ggplot() +
  geom_segment(data = edges_df_pca,
               aes(x = x, y = y, xend = xend, yend = yend,
                   color = distancia_genetica, linetype = group),
               alpha = 0.6, size = 0.8) +
  geom_point(data = puntos_con_env,
             aes(x = PC1, y = PC2),
             shape = 21, fill = "#332288", color = "black", size = 8,stroke = 1.5) +
  geom_point(
    data = puntos_con_env,
    aes(x = PC1, y = PC2, color = pi),
    size = 8
  ) +
  scale_color_gradientn(
    name = "Distancia genética",
    colors = c("#FFA500", "#FF7F50", "#FF69B4", "#BA55D3", "#800080")
  )+
  scale_linetype_manual(values = c("same" = "dotted", "diff" = "solid")) +
  theme_minimal()+ labs(  )+ guides(fill = "none", color = "none", linetype = "none")
