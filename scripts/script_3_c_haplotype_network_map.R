#!/usr/bin/env Rscript
# Haplotype networks, nucleotide diversity (π) and spatial patterns over Iberia
# ----------------------------------------------------------------------------
# Date   : 2025‑04‑29
#
# Description ----------------------------------------------------------------
# This script reproduces your original workflow **without altering the logic**.
# Only the comments, axis/legend titles and other user‑facing text have been
# translated to English, and required packages are loaded up‑front to ensure
# everything runs in a fresh R session.
#
# Inputs ---------------------------------------------------------------------
#   • `abundances_unique_Temperate`  – data frame with columns: OTU, UniqueID,
#       lat, lon, Biome2, Localities (and any others you use).
#   • `alignment_dnabin`             – DNAbin object whose sequence names match
#       the UniqueID column.
#
# Outputs --------------------------------------------------------------------
#   • Two data frames assembled on the fly: `edges_df` and `points_df`.
#   • Map visualisations printed to the active graphics device.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ape)               # haplotype(), haploNet(), dist.dna()
  library(pegas)             # haplotype/haploNet helpers
  library(dplyr)
  library(tidyr)             # unnest()
  library(sf)
  library(ggplot2)
  library(viridis)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(maps)              # world polygons for KDE
  library(MASS)              # kde2d()
})

# ---------------------------------------------------------------------------
# 1. Iberian basemap ---------------------------------------------------------
# ---------------------------------------------------------------------------
europe_map <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
iberia     <- europe_map %>% filter(admin %in% c("Spain", "Portugal"))

# ---------------------------------------------------------------------------
# 2. Build haplotype network for each OTU ------------------------------------
# ---------------------------------------------------------------------------
all_edges_combined  <- list()
all_points_combined <- list()

for (otu_target in unique(abundances_unique_Temperate$OTU)) {
  
  otu_data       <- abundances_unique_Temperate[abundances_unique_Temperate$OTU == otu_target, ]
  seq_ids        <- otu_data$UniqueID
  alignment_otu  <- alignment_dnabin[names(alignment_dnabin) %in% seq_ids]
  if (length(alignment_otu) < 2) next   # skip singletons
  
  # Haplotype network --------------------------------------------------------
  haps          <- haplotype(alignment_otu)
  net           <- haploNet(haps)
  hap_labels    <- attr(net, "labels")
  haplo_to_seq  <- lapply(attr(haps, "index"), function(idx) names(alignment_otu)[idx])
  names(haplo_to_seq) <- hap_labels
  
  # Edges between haplotypes -------------------------------------------------
  edges_matrix   <- as.matrix(net)
  edges_haplos_df <- data.frame(
    from = hap_labels[edges_matrix[, 1]],
    to   = hap_labels[edges_matrix[, 2]]
  )
  
  # Sequence–sequence edges among *different* haplotypes --------------------
  diff_haplo_edges <- do.call(rbind, apply(edges_haplos_df, 1, function(row) {
    hap1 <- as.character(row["from"])
    hap2 <- as.character(row["to"])
    seq1 <- haplo_to_seq[[hap1]]
    seq2 <- haplo_to_seq[[hap2]]
    if (length(seq1) > 0 && length(seq2) > 0) {
      expand.grid(from = seq1, to = seq2)
    } else {
      NULL
    }
  }))
  if (is.null(diff_haplo_edges)) next
  diff_haplo_edges$group <- "diff"
  
  # Sequence‑sequence edges *within* the same haplotype ----------------------
  same_haplo_edges <- do.call(rbind, lapply(haplo_to_seq, function(seq_list) {
    if (length(seq_list) > 1) {
      t(combn(seq_list, 2))
    } else {
      NULL
    }
  }))
  same_haplo_edges <- as.data.frame(same_haplo_edges)
  if (nrow(same_haplo_edges) > 0) {
    colnames(same_haplo_edges) <- c("from", "to")
    same_haplo_edges$group    <- "same"
  }
  
  # Combine intra‑ and inter‑haplotype edges --------------------------------
  all_edges <- rbind(same_haplo_edges, diff_haplo_edges)
  
  # Pairwise genetic distances (K80) ----------------------------------------
  dist_genetica_matrix <- as.matrix(dist.dna(alignment_otu, model = "K80"))
  get_dist <- function(from, to) {
    if (from %in% rownames(dist_genetica_matrix) && to %in% colnames(dist_genetica_matrix)) {
      dist_genetica_matrix[from, to]
    } else {
      NA_real_
    }
  }
  all_edges$distancia_genetica <- mapply(get_dist, all_edges$from, all_edges$to)
  
  # Extract coordinates ------------------------------------------------------
  coord_map <- otu_data[, c("UniqueID", "lat", "lon", "Biome2")]
  colnames(coord_map)[1] <- "ID"
  get_coords <- function(id) coord_map[coord_map$ID == id, c("lon", "lat")]
  
  all_edges <- all_edges %>%
    rowwise() %>%
    mutate(
      x    = list(get_coords(from)$lon),
      y    = list(get_coords(from)$lat),
      xend = list(get_coords(to)$lon),
      yend = list(get_coords(to)$lat)
    ) %>%
    unnest(c(x, y, xend, yend))
  
  # Store results for global plotting ---------------------------------------
  all_edges_combined[[as.character(otu_target)]]  <- all_edges
  otu_data$OTU_ID <- otu_target  # keep OTU for colouring if desired
  all_points_combined[[as.character(otu_target)]] <- otu_data
}

# Merge lists to data frames -------------------------------------------------
edges_df  <- bind_rows(all_edges_combined)
points_df <- bind_rows(all_points_combined)

# ---------------------------------------------------------------------------
# 3. Nucleotide diversity (π) per OTU × locality -----------------------------
# ---------------------------------------------------------------------------

calcular_pi <- function(dnabin_obj, model = "raw") {
  d <- dist.dna(dnabin_obj, model = model)
  mean(d)
}

poblaciones_otu <- abundances_unique_Temperate %>%
  group_by(OTU, lat, lon) %>%
  summarise(seq_ids = list(UniqueID), .groups = "drop")

poblaciones_otu$pi <- NA_real_

for (i in seq_len(nrow(poblaciones_otu))) {
  seq_ids   <- poblaciones_otu$seq_ids[[i]]
  sub_align <- alignment_dnabin[names(alignment_dnabin) %in% seq_ids]
  poblaciones_otu$pi[i] <- if (length(sub_align) <= 1) 0 else calcular_pi(sub_align, "raw")
}

# ---------------------------------------------------------------------------
# 3b. Keep only high‑diversity sites for KDE background ----------------------
# ---------------------------------------------------------------------------

poblaciones_filtradas <- poblaciones_otu %>% filter(pi >= 0.005)

# ---------------------------------------------------------------------------
# 4. Quick map of π per locality -------------------------------------------- Quick map of π per locality --------------------------------------------
# ---------------------------------------------------------------------------

world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
iberia <- world %>% filter(admin %in% c("Spain", "Portugal"))

p1 <- ggplot() +
  geom_sf(data = iberia, fill = "gray90", colour = "black") +
  geom_point(data = poblaciones_otu,
             aes(lon, lat, colour = pi), size = 3) +
  scale_colour_viridis_c(option = "viridis", name = expression(pi)) +
  coord_sf(xlim = c(-10, 5), ylim = c(35, 45), expand = FALSE) +
  theme_minimal() +
  labs(title = "Nucleotide diversity (π) by locality and OTU",
       x = "Longitude", y = "Latitude")
print(p1)

p2 <- ggplot(poblaciones_otu, aes(lon, lat, colour = pi)) +
  geom_sf(data = iberia, fill = "white", colour = "black", inherit.aes = FALSE) +
  geom_point(size = 2) +
  facet_wrap(~ OTU) +
  scale_colour_viridis_c(option = "viridis", name = expression(pi)) +
  coord_sf(xlim = c(-10, 5), ylim = c(35, 45), expand = FALSE) +
  theme_void() +
  theme(strip.text = element_text(size = 10),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        legend.position = "right")
# print(p2)

# ---------------------------------------------------------------------------
# 5. Spatial KDE & combined network plot ------------------------------------
# ---------------------------------------------------------------------------

# KDE for all localities -----------------------------------------------------
coords <- as.matrix(poblaciones_filtradas[, c("lon", "lat")])
lims   <- st_bbox(iberia)

kde <- kde2d(x = coords[, 1], y = coords[, 2],
             h = c(bandwidth.nrd(coords[, 1]), bandwidth.nrd(coords[, 2])),
             lims = c(lims$xmin, lims$xmax, lims$ymin, lims$ymax),
             n = 500)

kde_df <- expand.grid(lon = kde$x, lat = kde$y)
kde_df$density <- as.vector(kde$z)

kde_sf <- st_as_sf(kde_df, coords = c("lon", "lat"), crs = 4326)

kde_masked_df <- st_intersection(kde_sf, iberia) %>%
  mutate(lon = st_coordinates(.)[, 1],
         lat = st_coordinates(.)[, 2],
         density = as.numeric(density)) %>%
  st_drop_geometry()

kde_colors <- c("#e0f3db", "#a8ddb5", "#7bccc4", "#43a2ca", "#0868ac")

gg_network <- ggplot() +
  # 3.1. Iberian basemap
  geom_sf(data = iberia, fill = "gray90", color = "gray30", linewidth = 0.6) +
  
  # 3.2. KDE raster background
  geom_tile(
    data = kde_masked_df,
    aes(x = lon, y = lat, fill = density),
    alpha = 0.7    # add some transparency so the basemap is visible
  ) +
  
  # 3.3. Density contour lines
  geom_contour(
    data = kde_masked_df,
    aes(x = lon, y = lat, z = density),
    color = "black", size = 0.3
  ) +
  
  # 3.4. Color scale for the KDE layer
  scale_fill_gradientn(colors = kde_colors, name = "Locality\nDensity") +
  
  # 3.5. Haplotype network: edges
  geom_segment(
    data = edges_df,
    aes(x = x, y = y, xend = xend, yend = yend,
        color = distancia_genetica,
        linetype = group),
    alpha = 0.8
  ) +
  
  # 3.6. Haplotype network: nodes
  geom_point(
    data = points_df,
    aes(x = lon, y = lat),
    shape = 21,
    fill = "#332288",
    color = "black",
    size = 6,
    stroke = 2.2
  ) +
  
  # 3.7. Scales and labels
  scale_color_gradientn(
    name   = "Genetic\nDistance",
    colors = c("#FFA500", "#FF7F50", "#FF69B4", "#BA55D3", "#800080")
  ) +
  scale_linetype_manual(values = c("same" = "dotted", "diff" = "solid")) +
  geom_point(
    data = poblaciones_otu,
    aes(x = lon, y = lat, color = pi),
    size = 6
  ) +
  
  coord_sf(xlim = c(-10, 5), ylim = c(35, 45), expand = FALSE) +
  theme_minimal() +
  theme(panel.grid = element_blank()) +
  labs(
    title = "Locality KDE and Haplotype Network",
    x = "Longitude", y = "Latitude"
  )

print(gg_network)

# Guides‑free version --------------------------------------------------------

gg_network_blank <- gg_network + guides(fill = "none", colour = "none", linetype = "none")
# print(gg_network_blank)

# ---------------------------------------------------------------------------
message("Finished without altering the core logic – only comments and UI strings are now in English.")
