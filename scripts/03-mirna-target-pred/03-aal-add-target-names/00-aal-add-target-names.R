# ~~~~~ ADD TARGET NAMES ~~~~~ #
# This script adds target names to the Aedes aegypti miRNA target prediction
# results from the miRanda algorithm.
# This script also filters the results to find the best mRNA target candidates
# according to a specific criteria (highest score, lowest energy (-14 kcal/mol
# cutoff)

# ===== Load libraries & files =====
library("dplyr")
# The goal of tidylog is to provide feedback about dplyr and tidyr operations. It provides simple wrapper functions for almost all dplyr and tidyr functions, such as filter, mutate, select, full_join, and group_by.
# url: https://github.com/elbersb/tidylog
library("tidylog", warn.conflicts = FALSE)
source("scripts/functions.R")

# ===== Importing data ===== #
# Add NA to all empty spaces
# Miranda
# This is the output of `01-divide-up-down.R` (targets of up-regulated miRNAs,
# already filtered by energy and score)
aal_miranda <- read.csv("results/01-target-prediction/01-divide-up-down/aal-miranda-up.csv")

# vectorbase aal transcripts Foshan strain
# This file are downloaded from VectorBase
aal_vectorbase <- read.csv("databases/02-target-prediction/aal-transcript-names-vectorbase.csv")

# ==== FIX DATA ==== #
# Eliminate all decimal parts without rounding
aal_miranda$mRNA <- sub("\\..*", "", aal_miranda$mRNA)

# Change variable name to match the other databases
colnames(aal_vectorbase) <- c("gene_id", "transcript_id", "organism", "gene_name", "transcript_product_descrip", "uniprot_id")

# Filter the columns we will add to the aae_miranda dataframes
aal_important_transcr <- aal_vectorbase %>% dplyr::select("transcript_id", "transcript_product_descrip", "uniprot_id")

# ==== MERGE DATABASES ====
# merge aal_miranda with aal_vectorbase matching transcript_ID
aal_miranda_tx_names <- merge(aal_miranda, aal_important_transcr, by.x = "mRNA", by.y = "transcript_id", all.x = TRUE)

# reorder columns so transcript product description and uniprot_id are
# between mRNA and miRNA columns.
aal_miranda_tx_names <- reorder_columns(aal_miranda_tx_names)

# ==== DATA SUMMARY ====
# Count the number of unique UNIPROT IDS in the dataset
length(unique(aal_miranda_tx_names$uniprot_id)) # 2437

# Count the number of unique transcripts (mRNA) in the dataset
length(unique(aal_miranda_tx_names$mRNA)) # 2473

# Count the number of unique miRNAs in the dataset
length(unique(aal_miranda_tx_names$microRNA)) # 24

# ==== FINDING THE BEST mRNA TARGET CANDIDATES ====
# https://genomebiology.biomedcentral.com/articles/10.1186/gb-2003-5-1-r1
# https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-11-292

# List of microRNAs to filter by
# Taken from the data, because the up-regulated miRNAs come from
# `01-divide-up-down.R`
microRNA_list_miranda <- unique(aal_miranda$microRNA)

# Filter the dataset for all microRNAs in one step
filtered_data_miranda <- aal_miranda_tx_names %>%
  dplyr::filter(microRNA %in% microRNA_list_miranda)

# Split the filtered data into a list of data frames, one for each microRNA
mirna_list_miranda <- split(filtered_data_miranda, filtered_data_miranda$microRNA)

# Apply additional filtering (e.g., highest score and lowest energy)
candidates_miranda <<- lapply(mirna_list_miranda, function(df) {
  df %>%
    arrange(desc(score), energy) %>% # Sort by highest score and lowest energy
    dplyr::filter(energy <= -20) %>% # Filter by energy <= -20 kcal/mol
    # old iteration had removed unspecified products
    dplyr::filter(!duplicated(uniprot_id)) # Remove duplicates based on uniprot_id
})

# Access each miRNA data frame by its name
View(candidates_miranda[["aal-miR-1767"]])
# View(candidates_miranda[["aae-miR-276-3p"]])

# Also filter and sort dataframe with all the up-regulated miRNAs
aal_miranda_tx_names_sorted <- aal_miranda_tx_names %>%
  arrange(desc(score), energy) %>% # Sort by highest score and lowest energy
  dplyr::filter(energy <= -20) %>% # Filter by energy <= -20 kcal/mol
  # old iteration had removed unspecified products
  dplyr::filter(!duplicated(uniprot_id)) # Remove duplicates based on uniprot_id

# ==== DATA SUMMARY ====
# Count the number of unique UNIPROT IDS in the dataset
length(unique(aal_miranda_tx_names_sorted$uniprot_id)) # 610

# Count the number of unique transcripts (mRNA) in the dataset
length(unique(aal_miranda_tx_names_sorted$mRNA)) # 610

# Count the number of unique miRNAs in the dataset
length(unique(aal_miranda_tx_names_sorted$microRNA)) # 24

# ==== DOWNLOAD DATABASE ====
# save dataframe with all upregulated miRNAs
write.csv(aal_miranda_tx_names_sorted, file = "results/01-target-prediction/00-miRNAconsTarget/aal_up/miranda-aal-uniprot-filtered.csv", row.names = FALSE)

# save filtered database
# Write each miRNA data frame to a separate CSV file
output_dir_mir <- "results/01-target-prediction/00-miRNAconsTarget/aal_up/mirna-individuales" # Directory to save the CSV files

lapply(names(candidates_miranda), function(miRNA_name) {
  df <- candidates_miranda[[miRNA_name]]
  # Construct the file name
  file_name <- paste0(output_dir_mir, "/", gsub("-", "_", miRNA_name), ".csv")
  # Write the data frame to a CSV file
  write.csv(df, file = file_name, row.names = FALSE)
  # Optional: Print a message to confirm the file was written
  cat("Wrote CSV file for:", miRNA_name, "\n")
})
