# ~~~~~ SEPARATE DF BY SPECIES ~~~~~
# This script prepares the data to be used in EGGNOG MAPPER for further annotation by separating these dataframes by species.
#
# Input: the four tables made by 03-annotation-uniprot.py and tidied by 01-clean-annotation.R
#   (full and immune subset, each as "all" and "per-mirna").
# Output:
#   1. one csv per species and table (aae_*, aal_*) in results/03-enrichment/05-eggnog-annotation/
#   2. statistics of the records WITHOUT annotation, printed in the console and saved in
#      results/03-enrichment/05-eggnog-annotation/statistics/ for documentation:
#        - unannotated-summary.csv: counts for each table and tier
#        - unannotated-ids.csv: the UniProt ids behind those counts
#
# Tiers (a record counts as "without annotation" when ALL the columns of the tier are NA):
#   tier_1: protein_name_uniprot, cc_function, go_p, go_f
#   tier_2: tier_1 + uniprot_keywords, cc_similarity
#   tier_3: tier_2 + interpro_uniprot, annotation_from_uniparc
#   name_only: only protein_name_uniprot is NA
# Counts are unique UniProt ids (matching_proteins_id_network), not rows. Placeholder rows without a UniProt id
# (export_status "no export": groups without significant enrichment) are not records and are left out of the counts.

# ===== Add libraries =====
library(dplyr)
library(tidylog, warn.conflicts = FALSE)

# ===== Settings =====
annotation_dir <- "results/03-enrichment/04-enrich-full-anotation/output_uniprot_annotation"
output_dir <- "results/03-enrichment/05-eggnog-annotation"
stats_dir <- file.path(output_dir, "statistics")

# TRUE also prints in the console every UniProt id without annotation (long). They are always saved in the csv
print_ids <- FALSE

# ===== Import data =====
inputs <- data.frame(
  input = c("full_expanded_all", "full_expanded_per_mirna", "immune_expanded_all", "immune_expanded_per_mirna"),
  file = c(
    "full-expanded-all-stringdb_annotated.csv",
    "full-expanded-per-mirna-stringdb_annotated.csv",
    "immune-expanded-all-stringdb_annotated.csv",
    "immune-expanded-per-mirna-stringdb_annotated.csv"
  ),
  kind = c("all", "per_mirna", "all", "per_mirna"),
  subset = c("full", "full", "immune", "immune"),
  stringsAsFactors = FALSE
)

annotated <- lapply(file.path(annotation_dir, inputs$file), read.csv)
names(annotated) <- inputs$input

# ==== Inspect species variables =====
# See the unique values of species column to see which dfs we need to separate
species_codes <- c("Aedes aegypti" = "aae", "Aedes albopictus" = "aal")

for (input in inputs$input) {
  species_found <- unique(annotated[[input]]$species)
  cat(input, ":", paste(species_found, collapse = " | "), "\n")
  # Stop if a species is not in species_codes, so no rows are dropped silently
  stopifnot(all(species_found %in% names(species_codes)))
}

# ==== Separate dfs by species =====
# Names: <species>_<all or per_mirna> for the full tables, and <species>_<all or per_mirna>_immune for the immune subset
annotated_by_species <- list()

for (i in seq_len(nrow(inputs))) {
  suffix <- if (inputs$subset[i] == "immune") "_immune" else ""
  for (species_name in names(species_codes)) {
    dataset_name <- paste0(species_codes[[species_name]], "_", inputs$kind[i], suffix)
    annotated_by_species[[dataset_name]] <- annotated[[inputs$input[i]]] %>%
      dplyr::filter(species == species_name)
  }
}

# Every row must end in exactly one species df
stopifnot(sum(vapply(annotated_by_species, nrow, integer(1))) == sum(vapply(annotated, nrow, integer(1))))

# ==== Remove unused dfs ====
rm(annotated)

# ==== Statistics =====
# Records without annotation: unique UniProt ids (matching_proteins_id_network) with all the columns of a tier as NA
tier_1 <- c("protein_name_uniprot", "cc_function", "go_p", "go_f")
tier_2 <- c(tier_1, "uniprot_keywords", "cc_similarity")
tier_3 <- c(tier_2, "interpro_uniprot", "annotation_from_uniparc")

na_tiers <- list(
  tier_1 = tier_1,
  tier_2 = tier_2,
  tier_3 = tier_3,
  name_only = "protein_name_uniprot"
)

# NA or empty text
is_empty <- function(x) is.na(x) | trimws(as.character(x)) == ""

# TRUE for the rows where all the columns are NA
rows_all_na <- function(df, columns) {
  Reduce(`&`, lapply(df[columns], is_empty))
}

summary_list <- list()
ids_list <- list()

for (dataset_name in names(annotated_by_species)) {
  df_all_rows <- annotated_by_species[[dataset_name]]
  # Stop if a column is missing, so a typo cannot be counted as "all NA"
  stopifnot(all(unique(unlist(na_tiers)) %in% names(df_all_rows)))
  # Keep only the rows that have a UniProt id
  df <- df_all_rows[!is_empty(df_all_rows$matching_proteins_id_network), ]

  all_ids <- unique(df$matching_proteins_id_network)
  ids_flags <- data.frame(dataset = rep(dataset_name, length(all_ids)), matching_proteins_id_network = all_ids)

  for (tier_name in names(na_tiers)) {
    na_rows <- rows_all_na(df, na_tiers[[tier_name]])
    na_ids <- unique(df$matching_proteins_id_network[na_rows])
    ids_flags[[tier_name]] <- all_ids %in% na_ids

    summary_list[[length(summary_list) + 1]] <- data.frame(
      dataset = dataset_name,
      species = if (nrow(df_all_rows) > 0) unique(df_all_rows$species) else NA_character_,
      tier = tier_name,
      columns_all_na = paste(na_tiers[[tier_name]], collapse = "; "),
      n_rows_without_id = nrow(df_all_rows) - nrow(df),
      n_rows = nrow(df),
      n_rows_all_na = sum(na_rows),
      n_ids = length(all_ids),
      n_ids_all_na = length(na_ids),
      pct_ids_all_na = if (length(all_ids) > 0) round(100 * length(na_ids) / length(all_ids), 1) else NA_real_
    )
  }
  # Keep only the ids that are without annotation in at least one tier
  ids_list[[dataset_name]] <- ids_flags[rowSums(ids_flags[names(na_tiers)]) > 0, ]
}

summary_df <- do.call(rbind, summary_list)
ids_df <- do.call(rbind, ids_list)
rownames(ids_df) <- NULL

# Console report
cat("\n=== Records without annotation (unique UniProt ids) ===\n")
cat("Placeholder rows without UniProt id (not counted):", paste0(
  unique(summary_df$dataset), "=", summary_df$n_rows_without_id[!duplicated(summary_df$dataset)],
  collapse = ", "
), "\n")
for (tier_name in names(na_tiers)) {
  cat("\n--", tier_name, ": all NA in", paste(na_tiers[[tier_name]], collapse = ", "), "\n")
  print(
    summary_df[summary_df$tier == tier_name, c("dataset", "n_ids", "n_ids_all_na", "pct_ids_all_na", "n_rows", "n_rows_all_na")],
    row.names = FALSE
  )
  if (print_ids) {
    for (dataset_name in names(annotated_by_species)) {
      ids_tier <- ids_df$matching_proteins_id_network[ids_df$dataset == dataset_name & ids_df[[tier_name]]]
      cat("\n", dataset_name, ": ", length(ids_tier), " ids\n", sep = "")
      if (length(ids_tier) > 0) print(ids_tier)
    }
  }
}

# Save statistics for documentation
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(summary_df, file = file.path(stats_dir, "unannotated-summary.csv"), row.names = FALSE)
write.csv(ids_df, file = file.path(stats_dir, "unannotated-ids.csv"), row.names = FALSE)

# ==== Save final df =====
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (dataset_name in names(annotated_by_species)) {
  df <- annotated_by_species[[dataset_name]]
  if (nrow(df) == 0) {
    message("No rows for ", dataset_name, ": file not written")
    next
  }
  write.csv(df, file = file.path(output_dir, paste0(dataset_name, "_annotated.csv")), row.names = FALSE)
}
