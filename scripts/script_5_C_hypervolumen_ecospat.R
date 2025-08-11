#!/usr/bin/env Rscript
# Climatic hyper-volume overlap among OTUs
# ---------------------------------------
# Date   : 2025-04-29
#
# Workflow
#   1. Merge environmental metadata (bio_* + elevation) with Mediterranean and
#      Temperate occurrence tables.
#   2. Run a PCA on the abiotic variables and append PC1-PC3 to every record.
#   3. Build a 3-D Gaussian hyper-volume for each OTU that has ≥ 5 records.
#   4. Compute pairwise hyper-volume overlap indices (Sorensen, Jaccard, and
#      unique fractions) for all OTU pairs and store the results in a data-frame.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)      # dplyr, tidyr, ggplot2, tibble
  library(hypervolume)    # hypervolume_gaussian(), hypervolume_set()
})

# ─────────────────────────────────────────────────────────────────────────────
# 1.  Merge metadata with abundances
# ─────────────────────────────────────────────────────────────────────────────
meta <- metadata %>%
  select(Localities = id_sample, starts_with("bio_"), elevation) %>%
  mutate(Localities = tolower(Localities))

abu_med  <- abundances_unique_mediterranean %>% mutate(Localities = tolower(Localities))
abu_temp <- abundances_unique_Temperate       %>% mutate(Localities = tolower(Localities))

med  <- left_join(abu_med,  meta, by = "Localities")
temp <- left_join(abu_temp, meta, by = "Localities")


niche_medit <- med %>%
  group_by(OTU) %>%
  summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE))

niche_temp <- temp %>%
  group_by(OTU) %>%
  summarise(across(c(starts_with("bio_"), elevation), mean, na.rm = TRUE))


niche_medit$region <- "Mediterranean"
niche_temp$region <- "Temperate"

niche_total <- bind_rows(niche_medit, niche_temp)


# ─────────────────────────────────────────────────────────────────────────────
# 2. PCA of abiotic variables (per locality)
# ─────────────────────────────────────────────────────────────────────────────
meta_no_na <- meta %>% drop_na()

pca_env <- prcomp(select(meta_no_na, -Localities), scale. = TRUE)

meta_scores <- meta_no_na %>%
  mutate(PC1 = pca_env$x[, 1],
         PC2 = pca_env$x[, 2],
         PC3 = pca_env$x[, 3]) %>%
  select(Localities, PC1, PC2, PC3)

# attach PCA scores to occurrences
occ_all <- bind_rows(med, temp) %>%
  mutate(Localities = tolower(Localities)) %>%
  left_join(meta_scores, by = "Localities") %>%
  drop_na(PC1, PC2, PC3)

# keep OTUs with ≥ 5 occurrences
occ_good <- occ_all %>%
  group_by(OTU) %>%
  filter(n() >= 5) %>%
  ungroup()

# ─────────────────────────────────────────────────────────────────────────────
# 3. Build Gaussian hyper-volumes
# ─────────────────────────────────────────────────────────────────────────────
hypervols <- list()

for (otu in unique(occ_good$OTU)) {
  df_otu <- occ_good %>% filter(OTU == otu) %>% select(PC1, PC2, PC3)
  
  message("→ OTU ", otu, " (n = ", nrow(df_otu), ")")
  
  hv <- tryCatch(
    hypervolume_gaussian(df_otu, name = paste0("OTU_", otu)),
    error = function(e) {
      message("  ✗ hyper-volume failed: ", e$message)
      NULL
    }
  )
  
  if (!is.null(hv)) {
    hypervols[[as.character(otu)]] <- hv
    message("  ✓ hyper-volume stored")
  }
}

# ─────────────────────────────────────────────────────────────────────────────
# 4. Pairwise overlap statistics
# ─────────────────────────────────────────────────────────────────────────────
otu_pairs <- combn(names(hypervols), 2, simplify = FALSE)

overlap_tbl <- tibble()

for (pair in otu_pairs) {
  hv1 <- hypervols[[pair[1]]]
  hv2 <- hypervols[[pair[2]]]
  
  message("↻ comparing ", pair[1], " vs ", pair[2])
  
  overlap_set <- tryCatch(
    hypervolume_set(hv1, hv2, check.memory = FALSE),
    error = function(e) NULL
  )
  
  if (is.null(overlap_set)) next
  
  stats <- hypervolume_overlap_statistics(overlap_set)
  
  overlap_tbl <- bind_rows(
    overlap_tbl,
    tibble(
      OTU1          = pair[1],
      OTU2          = pair[2],
      Sorensen      = stats["sorensen"],
      Jaccard       = stats["jaccard"],
      Unique_frac_1 = stats["frac_unique_1"],
      Unique_frac_2 = stats["frac_unique_2"]
    )
  )
}

print(str(overlap_tbl))
print(head(overlap_tbl))

# Build a symmetric overlap table (both upper- and lower-triangles)
symmetric_overlap <- overlap_tbl %>%
  dplyr::rename(OTU_A = OTU1, OTU_B = OTU2) %>%        # original orientation
  bind_rows(
    overlap_tbl %>%
      dplyr::rename(OTU_A = OTU2, OTU_B = OTU1)        # mirrored copy
  )

# Heat-map of Sorensen niche-overlap
ggplot(symmetric_overlap, aes(OTU_A, OTU_B, fill = Sorensen)) +
  geom_tile(colour = "white") +
  scale_fill_viridis_c(limits = c(0, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(
    title = "Niche-overlap matrix (Sorensen index)",
    x     = "OTU 1",
    y     = "OTU 2",
    fill  = "Overlap"
  )

#!/usr/bin/env Rscript
# Ecospat niche‑overlap tests (equivalency & similarity) for OTU pairs
# -------------------------------------------------------------------
# Author : <your-name>
# Date   : 2025-04-29
#
# Prerequisites ------------------------------------------------------
#   • Run `otu_niche_hypervolume.R` first so the following objects are
#     present in the workspace:
#       - hypervols   : named list of hypervolume objects (≥5 records each)
#       - occ_good    : occurrence table with OTU, PC1, PC2, PC3, region …
#       - otu_pairs   : list of OTU pairs (character vectors of length 2)
# -------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)  # dplyr, purrr, tibble
  library(ecospat)    # grid.clim.dyn, niche tests
})

# ---------------------------------------------------------------------------
# 1. Prepare inputs for ecospat ---------------------------------------------
# ---------------------------------------------------------------------------

pca_scores <- occ_good %>% select(OTU, PC1, PC2) %>% drop_na(PC1, PC2)

# Build a single background pool ( "glob" ) from all random points ----------
random_points <- map_dfr(hypervols, ~ as.data.frame(.x@RandomPoints)[, c("PC1", "PC2")])

# ---------------------------------------------------------------------------
# 2. Loop over OTU pairs and run equivalency & similarity tests --------------
# ---------------------------------------------------------------------------

equiv_results <- list()
sim_results   <- list()

for (pair in otu_pairs) {
  otu1 <- pair[1]; otu2 <- pair[2]
  message("↻ OTU ", otu1, " vs ", otu2)
  
  # Skip if any hypervolume missing ----------------------------------------
  if (!(otu1 %in% names(hypervols)) || !(otu2 %in% names(hypervols))) {
    message("  ⚠️  hypervolume missing – skipped")
    next
  }
  
  # Species occurrences
  occ1 <- filter(pca_scores, OTU == otu1) %>% select(PC1, PC2)
  occ2 <- filter(pca_scores, OTU == otu2) %>% select(PC1, PC2)
  
  # Species background (random points)
  bg1 <- as.data.frame(hypervols[[otu1]]@RandomPoints)[, c("PC1", "PC2")]
  bg2 <- as.data.frame(hypervols[[otu2]]@RandomPoints)[, c("PC1", "PC2")]
  
  # Basic sample‑size check -------------------------------------------------
  if (nrow(occ1) < 5 || nrow(occ2) < 5 || nrow(bg1) < 100 || nrow(bg2) < 100) {
    message("  ✗ not enough data – skipped")
    next
  }
  
  # Build ecological grids (100 × 100) -------------------------------------
  grid1 <- tryCatch(ecospat.grid.clim.dyn(random_points, glob1 = bg1, sp = occ1, R = 100), error = function(e) NULL)
  grid2 <- tryCatch(ecospat.grid.clim.dyn(random_points, glob1 = bg2, sp = occ2, R = 100), error = function(e) NULL)
  if (is.null(grid1) || is.null(grid2)) next
  
  # Equivalency test --------------------------------------------------------
  equiv <- tryCatch(ecospat.niche.equivalency.test(grid1, grid2, rep = 100), error = function(e) NULL)
  
  # Similarity test ---------------------------------------------------------
  sim   <- tryCatch(ecospat.niche.similarity.test(grid1, grid2, rep = 100),   error = function(e) NULL)
  
  if (!is.null(equiv)) equiv_results[[paste(pair, collapse = "_")]] <- equiv
  if (!is.null(sim))   sim_results[[paste(pair, collapse = "_")]]   <- sim
  
  message("  ✓ tests finished")
}

# ---------------------------------------------------------------------------
# 3. Collect equivalency p‑values into a table -------------------------------
# ---------------------------------------------------------------------------

equiv_df <- map_dfr(names(equiv_results), function(key) {
  pval <- equiv_results[[key]]$p.D
  tibble(OTU1 = strsplit(key, "_")[[1]][1],
         OTU2 = strsplit(key, "_")[[1]][2],
         p_equiv = pval)
})

print(head(equiv_df))

#####################################

otu_region <- niche_total %>% distinct(OTU, region)

region_cols <- c(Mediterranean = "#E69F00", Temperate = "#56B4E9")

otu_labels <- otu_region %>%
  mutate(html_label = paste0("<span style='color:", region_cols[region], "'>", OTU, "</span>"))

# ── 1  symmetrise Sorensen table ────────────────────────────────────────────
overlap_sym <- overlap_tbl %>%                 # <- tu objeto real
  mutate(across(c(Sorensen, Jaccard,
                  Unique_frac_1, Unique_frac_2), unname)) %>%  # quita nombres
  rename(OTU_A = OTU1, OTU_B = OTU2) %>%
  bind_rows(
    overlap_tbl %>%
      mutate(across(c(Sorensen, Jaccard,
                      Unique_frac_1, Unique_frac_2), unname)) %>%
      rename(OTU_A = OTU2, OTU_B = OTU1)
  )

# ── 2  join region-coloured labels y dibujar ────────────────────────────────
plot_df <- overlap_sym %>%
  left_join(otu_labels %>% rename(OTU_A = OTU, label_A = html_label), by = "OTU_A") %>%
  left_join(otu_labels %>% rename(OTU_B = OTU, label_B = html_label), by = "OTU_B") %>%
  mutate(
    label_A = factor(label_A, levels = otu_labels$html_label[match(otu_order, otu_labels$OTU)]),
    label_B = factor(label_B, levels = otu_labels$html_label[match(otu_order, otu_labels$OTU)])
  )

ggplot(plot_df, aes(label_A, label_B, fill = Sorensen)) +
  geom_tile(colour = "white") +
  scale_fill_viridis_c(limits = c(0, 1)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_markdown()) +
  labs(title = "Sorensen niche-overlap matrix",
       x = "OTU 1", y = "OTU 2", fill = "Overlap")
