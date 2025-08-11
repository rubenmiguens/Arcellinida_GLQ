# Set the working directory where the data files are located
setwd("XXXX")

# Load required libraries
library(Biostrings) # For working with biological sequences
library(dplyr) # For data manipulation
library(stringr) # For advanced string operations
library(tidyr) # For tidy data transformations
library(ggplot2) # For creating plots
library(tibble) # For rowname manipulation

# Load the ASV data from dada2
asv_data <- read.csv("XXXXX.csv", header = TRUE, sep = ";")

# Convert rownames (localities) into a separate column
asv_data <- asv_data %>%
  tibble::rownames_to_column(var = "locality")

# Load the sequences from the FASTA file from dada2
fasta_file <- readDNAStringSet("XXXX.fasta")

# Calculate the length of each sequence
sequence_lengths <- width(fasta_file)

# Create a data frame with sequence names and lengths
sequence_df <- data.frame(
  sequence_name = names(fasta_file),
  length = sequence_lengths,
  stringsAsFactors = FALSE
)

# Plot the distribution of sequence lengths
ggplot(sequence_df, aes(x = length)) +
  geom_histogram(bins = 50, fill = "blue", alpha = 0.7) +
  labs(
    title = "Distribution of Sequence Lengths",
    x = "Sequence Length (nucleotides)",
    y = "Frequency"
  ) +
  theme_minimal()

# Filter sequences greater than 325 nucleotides
sequences_to_keep <- fasta_file[sequence_lengths <= 325]
removed_sequences_325 <- names(fasta_file)[sequence_lengths > 325]

# Report number of sequences removed
cat("Number of sequences removed (>325 nucleotides):", length(removed_sequences_325), "\n")

# Remove sequences greater than 325 nucleotides from the CSV
csv_data_filtered <- asv_data %>%
  select(-all_of(removed_sequences_325)) # Remove columns corresponding to removed sequences

# Remove sequences smaller than 300 nucleotides
sequences_final <- sequences_to_keep[width(sequences_to_keep) >= 300]
removed_sequences_300 <- names(sequences_to_keep)[width(sequences_to_keep) < 300]

# Report number of sequences removed
cat("Number of sequences removed (<300 nucleotides):", length(removed_sequences_300), "\n")

# Update the CSV to remove sequences smaller than 300 nucleotides
csv_data_final <- csv_data_filtered %>%
  select(-all_of(removed_sequences_300)) # Remove columns corresponding to removed sequences

# Transform the filtered CSV to long format for proportional analysis
asv_long <- csv_data_final %>%
  pivot_longer(cols = -locality, names_to = "sequence", values_to = "reads") %>%
  filter(reads > 0)

# Recalculate total reads and ratios for each sequence
asv_long <- asv_long %>%
  group_by(sequence) %>%
  mutate(total_reads = sum(reads)) %>%
  ungroup() %>%
  mutate(ratio = reads / total_reads)


# Filter out rows where the ratio is exactly 1 for plotting purposes
asv_long_filtered <- asv_long %>%
  filter(ratio < 1)

# Plot the distribution of ratio values with a red line at the cutoff
ggplot(asv_long_filtered, aes(x = ratio)) +
  geom_histogram(bins = 50, fill = "blue", alpha = 0.7) + # Histogram
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", size = 1) + # Red dashed line for cutoff
  labs(
    title = "Distribution of Ratio Values (Excluding ratio=1)",
    x = "Ratio of Reads per Locality",
    y = "Frequency"
  ) +
  theme_minimal()


# Create a table with ratios less than or equal to 15%, grouped by ratio values
ratio_table <- asv_long %>%
  filter(ratio <= 0.15) %>%
  group_by(ratio) %>%
  summarise(
    count_sequences = n_distinct(sequence), # Number of unique sequences
    count_localities = n() # Total number of localities
  ) %>%
  arrange(desc(ratio)) # Sort ratios from highest to lowest

# Group ratios into integer percentages
ratio_table_grouped <- asv_long %>%
  filter(ratio <= 0.15) %>%
  mutate(percentage_group = floor(ratio * 100)) %>% # Convert to integer percentage
  group_by(percentage_group) %>%
  summarise(
    total_localities = n(), # Total number of localities affected
    total_sequences = n_distinct(sequence) # Total number of sequences affected
  ) %>%
  arrange(percentage_group) # Sort from lowest to highest percentage group

# Calculate cumulative totals for localities and sequences removed at each cutoff level
ratio_table_cutoff <- ratio_table_grouped %>%
  mutate(
    localities_removed = cumsum(total_localities), # Cumulative number of localities removed
    sequences_removed = cumsum(total_sequences) # Cumulative number of sequences removed
  )

# Save the cutoff analysis table to a CSV file
write.csv(ratio_table_cutoff, "ratio_table_cutoff_analysis.csv", row.names = FALSE)

# Apply a cutoff filter
cutoff <- 0.10
asv_long2 <- asv_long %>%
  mutate(reads = ifelse(ratio >= cutoff, reads, 0)) %>%
  select(-ratio, -total_reads)

# Count the total number of localities removed
localities_removed <- asv_long %>%
  filter(reads > 0, ratio < cutoff) %>%
  nrow()

cat("Total number of localities removed after cutoff processing:", localities_removed, "\n")

# Transform the data back to wide format
asv_filtered_wide <- asv_long2 %>%
  pivot_wider(names_from = sequence, values_from = reads, values_fill = 0)

# Update sequence names based on total reads after all filters
updated_totals <- asv_filtered_wide %>%
  pivot_longer(cols = -locality, names_to = "sequence", values_to = "reads") %>%
  group_by(sequence) %>%
  summarise(total_reads = sum(reads), .groups = "drop") %>%
  mutate(sequence_name = str_replace(sequence, "_.*", paste0("_", total_reads)))

# Update the sequence names in the FASTA file
names(sequences_final) <- updated_totals$sequence_name[match(names(sequences_final), updated_totals$sequence)]

# Save the filtered FASTA file with updated sequence names
if (file.exists("Filtered_Sequences2.fasta")) file.remove("Filtered_Sequences2.fasta")
writeXStringSet(sequences_final, "Filtered_Sequences2.fasta", format = "fasta", width = 80)

# Transform the CSV back to wide format with updated sequence names
csv_data_final <- asv_filtered_wide %>%
  rename_with(~updated_totals$sequence_name[match(.x, updated_totals$sequence)], .cols = -locality)

# Save the final CSV file
write.csv2(csv_data_final, "Final_Filtered_CSV.csv", row.names = TRUE)



########################

csv_data_transposed <- csv_data_final %>%
  column_to_rownames(var = "locality") %>%
  t() %>%
  as.data.frame()
# Add a column for nucleotide sequences
csv_data_transposed$sequence <- as.character(sequences_final[rownames(csv_data_transposed)])

# Save the transposed table with sequences
write.csv2(csv_data_transposed, "Transposed_with_Sequences.csv", row.names = TRUE)

# Open a connection to the FASTA file
# Open a connection to the FASTA file
fasta_file <- "Merged_Sequences_and_Localities.fasta"
fasta_connection <- file(fasta_file, "w")

# Loop through each sequence in the transposed table
for (sequence_name in rownames(csv_data_transposed)) {
  # Get the sequence and locality data for the current sequence
  sequence_data <- csv_data_transposed[sequence_name, ]
  
  # Build the locality information
  locality_info <- c()
  for (locality in names(sequence_data)) {
    if (locality != "sequence" && as.numeric(sequence_data[[locality]]) > 0) {
      locality_info <- c(locality_info, paste0("'", locality, "': ", as.numeric(sequence_data[[locality]])))
    }
  }
  
  # Construct the header for the FASTA entry
  header <- paste0(">", sequence_name, " merged_sample={", paste(locality_info, collapse = ", "), "}")
  
  # Write the header and sequence to the FASTA file
  writeLines(header, fasta_connection)
  writeLines(as.character(sequence_data["sequence"]), fasta_connection) # Ensure sequence is character
}

# Close the connection to the FASTA file
close(fasta_connection)

cat("FASTA file saved as:", fasta_file, "\n")
