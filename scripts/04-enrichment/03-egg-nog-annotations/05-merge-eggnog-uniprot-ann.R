# ~~~~~ MERGE EGGNOG AND UNIPROT ANNOTATIONS ~~~~~
# This script joins the eggNOG annotation (`Description`, `Preferred_name`, `PFAMs`) to every dataset that
# 02-separate-df-by-species.R makes (full and immune subsets, "all" and per-miRNA, one df per species).
# The eggNOG results are per species, not per group, so each dataset gets the table of its species.
# How ids are matched (accession, UniParc id, current accession) is explained in 04-eggnog-statistics.R.
#
# Output: results/03-enrichment/07-tidying-results/01-uniprot-eggnog/<dataset>-merged.csv, with the new columns
# `description_eggnog`, `preferred_name_eggnog`, `pfams_eggnog`, `eggnog_match` and `eggnog_status` after
# `annotation_from_uniparc`. `matching_proteins_id_network` is renamed to `uniprot_id`
# and `cc_function`, `go_p` and `go_f` to `cc_function_uniprot`, `go_p_uniprot` and `go_f_uniprot`.

# ===== LIBRARIES =====
library(dplyr)
library(tidylog, warn.conflicts = FALSE)

# ===== LOAD DATA =====
# Gives annotated_by_species (the datasets, uniprot annotation included), eggnog_by_species (the stacked eggNOG
# tables), join_eggnog() and the statistics files
source("scripts/04-enrichment/03-egg-nog-annotations/04-eggnog-statistics.R")

merged_dir <- "results/03-enrichment/07-tidying-results/01-uniprot-eggnog"
dir.create(merged_dir, recursive = TRUE, showWarnings = FALSE)

# ===== MERGE =====
merged_by_dataset <- list()

for (dataset_name in names(annotated_by_species)) {
  species_code <- sub("_.*$", "", dataset_name)
  df <- annotated_by_species[[dataset_name]]

  if (nrow(df) == 0) {
    cat("No rows for ", dataset_name, ": file not written\n", sep = "")
    next
  }

  merged_by_dataset[[dataset_name]] <- df %>%
    join_eggnog(eggnog_by_species[[species_code]]) %>%
    # Sort by term_description
    arrange(term_description) %>%
    # The id of the protein in the STRING network (the accession, also for deleted ones) is called `uniprot_id`
    rename(uniprot_id = matching_proteins_id_network) %>%
    # Uniprot annotation columns (`protein_name_uniprot` already has the suffix)
    rename(
      cc_function_uniprot = cc_function,
      go_p_uniprot = go_p,
      go_f_uniprot = go_f
    ) %>%
    # Eggnog annotation columns after the uniprot annotation
    relocate(
      c(description_eggnog, preferred_name_eggnog, pfams_eggnog, eggnog_match, eggnog_status),
      .after = annotation_from_uniparc
    )
}

# ===== SAVE DFS =====
for (dataset_name in names(merged_by_dataset)) {
  write.csv(merged_by_dataset[[dataset_name]],
    file = file.path(merged_dir, paste0(gsub("_", "-", dataset_name), "-merged.csv")),
    row.names = FALSE
  )
}
