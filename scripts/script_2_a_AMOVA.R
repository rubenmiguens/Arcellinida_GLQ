#!/usr/bin/env Rscript
# AMOVA: Partitioning molecular variance by region and site
# --------------------------------------------------------------
# Date   : 2025-04-29
#
# Description ---------------------------------------------------
#   • Combine per‑region abundance tables.
#   • For each OTU, extract the corresponding DNA alignment,
#     build a distance matrix (raw p‑distance), and run a two‑level
#     AMOVA (region / site) with 999 permutations.
#   • Summarise, for every OTU, the percentage of molecular
#     variance attributed to regions and its P‑value.
#   • Visualise OTUs (with ≥ 2 regions and ≥ 2 sites) as a bar plot
#     coloured by AMOVA significance.
#
# Input ---------------------------------------------------------
#   • Data frames present in workspace:
#       - abundances_unique_Temperate
#       - abundances_unique_mediterranean
#     Columns required: OTU | UniqueID | Biome2 | Localities
#   • A DNAbin alignment object “alignment_dnabin” whose
#     names match the column UniqueID.
#
# Output --------------------------------------------------------
#   • Data frame `amova_results` printed to console.
#   • Bar plot of % variance by region (object `amova_plot`).
#   • Optional: uncomment ggsave() to export the figure.
# --------------------------------------------------------------


  library(ape)      # dist.dna()
  library(pegas)    # amova()
  library(dplyr)    # data wrangling
  library(ggplot2)  # visualisation


# 1. Merge datasets ------------------------------------------------
message("[1/5]  Merging abundance tables and tagging regions…")

abund_total <- bind_rows(
  abundances_unique_Temperate   %>% mutate(region = "Temperate"),
  abundances_unique_mediterranean %>% mutate(region = "Mediterranean")
)

# 2. Loop over OTUs and run AMOVA ---------------------------------
otus_lista       <- unique(abund_total$OTU)
amova_resultados <- data.frame()

message("[2/5]  Running AMOVA per OTU…")

for (otu in otus_lista) {
  
  sub_df   <- abund_total[abund_total$OTU == otu, ]
  seq_ids  <- sub_df$UniqueID
  aln_otu  <- alignment_dnabin[names(alignment_dnabin) %in% seq_ids]
  
  # Skip OTUs with < 3 sequences ----------------------------------
  if (length(aln_otu) < 3) next
  
  # Ensure identical order ---------------------------------------
  sub_df <- sub_df[match(names(aln_otu), sub_df$UniqueID), ]
  
  grouping <- data.frame(
    region = as.factor(sub_df$Biome2),
    site   = as.factor(sub_df$Localities),
    row.names = sub_df$UniqueID
  )
  
  dist_matrix <- dist.dna(aln_otu, model = "raw")
  
  resultado <- tryCatch({
    amova_test <- amova(dist_matrix ~ region/site, data = grouping, nperm = 999)
    
    varcomp <- amova_test$varcomp  # Extract variance components
    
    data.frame(
      OTU        = otu,
      n          = nrow(sub_df),
      n_sites    = length(unique(sub_df$Localities)),
      n_regions  = length(unique(sub_df$Biome2)),
      perc_region = round(100 * varcomp$sigma2[1] / sum(varcomp$sigma2), 2),
      p_region    = varcomp$P.value[1]
    )
  }, error = function(e) NULL)
  
  if (!is.null(resultado)) amova_resultados <- rbind(amova_resultados, resultado)
}

# 3. Inspect significant structure --------------------------------
message("[3/5]  OTUs with significant regional structure (p < 0.05)…")
print(
  amova_resultados %>%
    filter(p_region < 0.05) %>%
    arrange(p_region)
)

cat("Total OTUs with p < 0.05:", sum(amova_resultados$p_region < 0.05), "\n")

# 4. Prepare data for plotting ------------------------------------
amova_plot <- amova_resultados %>%
  filter(n_regions > 1, n_sites > 1)

# 5. Plot ----------------------------------------------------------
message("[4/5]  Building bar plot…")

plot_regions <- ggplot(amova_plot,
                       aes(x = reorder(as.factor(OTU), -perc_region),
                           y = perc_region,
                           fill = p_region < 0.05)) +
  geom_col(colour = "black") +
  scale_fill_manual(
    values = c("TRUE" = "#D95F02", "FALSE" = "#1B9E77"),
    labels = c("Significant", "Not significant")) +
  labs(
    x = "OTU",
    y = "Variance explained among regions (%)",
    fill = "AMOVA significance",
    title = "Percent molecular variance explained by region (AMOVA)"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

print(plot_regions)

# ggsave("amova_variance_by_region.png", plot_regions, width = 10, height = 6, dpi = 300)
