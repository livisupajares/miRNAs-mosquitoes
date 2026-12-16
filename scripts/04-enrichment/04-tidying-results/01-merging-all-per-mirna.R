# ~~~~~ MERGING ALL PER MIRNA ~~~~~
# This script is to see:
# - if some uniprot_id doesn't have any annotation or only one annotation
#   (printed in the console and saved as csv files in `statistics/`)
# - Merge the `per_mirna` datasets of both species (aae + aal)
# - Merge the `all` datasets of both species (aae + aal)
# - Merge the immune subsets of both species, written as their own files
# - Mantain sorting by `false_discovery_rate` and by `term_description`
#
# The up- and down-regulated rows are already inside each dataset (column
# `mirna_regulation`: up, down or both), and the common miRNAs are already
# flagged in `common_both_species` (see `01-fuse-enrichment-results.R`), so
# this script does not add them again.
# InterProScan annotations are not used for now (`04-interproscan-annotations`
# is skipped).

# ===== LIBRARIES =====
library(dplyr)
library(tidylog, warn.conflicts = FALSE)

# ===== LOAD FILES =====
# Load the tables merged by `05-merge-eggnog-uniprot-ann.R`
input_dir <- "results/03-enrichment/06-tidying-results/01-uniprot-eggnog"
output_dir <- "results/03-enrichment/06-tidying-results/02-final-enrichment/01-final-expanded-ann"
stats_dir <- file.path(output_dir, "statistics")

# `aae_per_mirna_immune` has no rows, so it has no file
dataset_names <- c(
  "aae_all", "aal_all",
  "aae_per_mirna", "aal_per_mirna",
  "aae_all_immune", "aal_all_immune",
  "aal_per_mirna_immune"
)

merged_clean <- lapply(setNames(dataset_names, dataset_names), function(name) {
  file <- file.path(input_dir, paste0(gsub("_", "-", name), "-merged.csv"))
  read.csv(file) %>%
    # Sort by `term_description` and then by lowest `false_discovery_rate`
    arrange(term_description) %>%
    arrange(false_discovery_rate)
})

# ==== REPLACE NON TRADITIONAL VALUES WITH NA =====
# Clean 'annotation_string' across all data frames in merged_clean:
#   - "Uncharacterized protein." (case-insensitive, optional period/whitespace)
#   - Full-string VectorBase-like IDs: e.g., AAEL012979-PA, AALF001234-PB, AALF010145-PC., etc.

for (name in names(merged_clean)) {
  df <- merged_clean[[name]]

  if ("annotation_string" %in% names(df)) {
    # Pattern 1: Uncharacterized protein (with optional period and spaces)
    is_uncharacterized <- grepl("^\\s*Uncharacterized protein\\.?\\s*$",
      df$annotation_string,
      ignore.case = TRUE
    )

    # Pattern 2: VectorBase-style ID as the ENTIRE string
    # Format: [letters][digits]-[two uppercase letters] + optional period at end
    is_vectorbase_id <- grepl(
      "^[A-Za-z]+[0-9]+-[A-Z]{2}\\.?\\s*$",
      df$annotation_string
    )

    # Replace if either pattern matches
    df$annotation_string[is_uncharacterized | is_vectorbase_id] <- NA_character_
  }

  merged_clean[[name]] <- df
}

# ==== STATISTICS =====
# Determine which `uniprot_id` has no anotations (NAs in `annotation_string`, `protein_name_uniprot`, `cc_function_uniprot`, `go_p_uniprot`, `go_f_uniprot`, `description_eggnog`, and `preferred_name_eggnog`)

# Lists to save the statistics as csv files (for documentation)
all_na_results <- list()
n_ids_per_dataset <- list()

cat("=== UniProt IDs with ALL columns as NA ===\n")
for (name in names(merged_clean)) {
  df <- merged_clean[[name]]
  # Rows without `uniprot_id` are the placeholder rows of the groups that have
  # no STRING export (`export_status` = "no export"), so they are not counted
  uniprot_na <- df %>%
    dplyr::filter(!is.na(uniprot_id) &
      is.na(annotation_string) &
      is.na(protein_name_uniprot) &
      is.na(cc_function_uniprot) &
      is.na(go_p_uniprot) &
      is.na(go_f_uniprot) &
      is.na(description_eggnog) &
      is.na(preferred_name_eggnog)) %>%
    pull(uniprot_id) %>%
    unique()
  all_na_results[[name]] <- data.frame(uniprot_id = uniprot_na)
  n_ids_per_dataset[[name]] <- n_distinct(df$uniprot_id, na.rm = TRUE)
  cat(name, "\n")
  cat(sprintf("Count: %d\n", length(uniprot_na)))
  if (length(uniprot_na) > 0) {
    cat("UniProt IDs:\n")
    print(uniprot_na)
  } else {
    cat("No UniProt IDs found with all columns as NA.\n")
  }
  cat("\n")
}

# Determine which `uniprot_id` has only ONE anotation (data in `annotation_string`, `protein_name_uniprot`, `cc_function_uniprot`, `go_p_uniprot`, `go_f_uniprot`, `description_eggnog`, and/or `preferred_name_eggnog`, except in one of those annotation columns)

# Define the annotation columns of interest
annotation_cols <- c(
  "annotation_string",
  "protein_name_uniprot",
  "cc_function_uniprot",
  "go_p_uniprot",
  "go_f_uniprot",
  "description_eggnog",
  "preferred_name_eggnog"
)

# Initialize a list to store results
single_annotation_results <- list()

cat("=== UniProt IDs with EXACTLY ONE non-NA annotation ===\n")
for (name in names(merged_clean)) {
  df <- merged_clean[[name]]

  # Count non-NA values per row across annotation columns
  non_na_counts <- rowSums(!is.na(df[annotation_cols]), na.rm = TRUE)

  # Identify rows with exactly one non-NA annotation
  one_annot <- df[non_na_counts == 1, , drop = FALSE]

  if (nrow(one_annot) == 0) {
    cat(name, "\n")
    cat("Count: 0\n")
    cat("No UniProt IDs found with exactly one annotation.\n\n")
    single_annotation_results[[name]] <- data.frame() # store empty df
    next
  }

  # Safely extract column name and value
  annotation_info <- t(sapply(1:nrow(one_annot), function(i) {
    row_vals <- one_annot[i, annotation_cols, drop = FALSE]
    idx <- which(!is.na(row_vals))
    if (length(idx) == 1) {
      col_name <- names(row_vals)[idx]
      value <- row_vals[[idx]]
      return(c(column = col_name, value = value))
    } else {
      return(c(column = NA_character_, value = NA_character_))
    }
  }))

  # Handle single-row edge case
  if (is.null(dim(annotation_info))) {
    annotation_info <- matrix(annotation_info, nrow = 1, dimnames = list(NULL, c("column", "value")))
  }

  result_df <- data.frame(
    uniprot_id = one_annot$uniprot_id,
    annotation_column = annotation_info[, "column"],
    annotation_value = annotation_info[, "value"],
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  # Save to list
  single_annotation_results[[name]] <- result_df

  # Print summary (optional, can remove if you only want silent storage)
  cat(name, "\n")
  unique_count <- length(unique(result_df$uniprot_id))
  cat(sprintf("Count (unique UniProt IDs): %d\n", unique_count))
  cat("Details stored in single_annotation_results[['", name, "']]\n\n", sep = "")
}

# ==== SAVE STATISTICS =====
# One row per dataset: unique `uniprot_id`s, how many have no annotation at all
# and how many have exactly one annotation
statistics_summary <- data.frame(
  dataset = names(merged_clean),
  n_ids = unlist(n_ids_per_dataset[names(merged_clean)]),
  n_ids_all_na = sapply(names(merged_clean), function(name) nrow(all_na_results[[name]])),
  n_ids_one_annotation = sapply(names(merged_clean), function(name) n_distinct(single_annotation_results[[name]]$uniprot_id)),
  row.names = NULL
)

# The ids behind those counts
ids_all_na <- bind_rows(all_na_results, .id = "dataset")
ids_one_annotation <- bind_rows(single_annotation_results, .id = "dataset") %>%
  distinct()

dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(statistics_summary, file = file.path(stats_dir, "annotation-summary.csv"), row.names = FALSE)
write.csv(ids_all_na, file = file.path(stats_dir, "annotation-all-na-ids.csv"), row.names = FALSE)
write.csv(ids_one_annotation, file = file.path(stats_dir, "annotation-one-annotation-ids.csv"), row.names = FALSE)

# ==== MERGE ALL AND PER MIRNA DATAFRAMES =====
# Merge the `per_mirna` dataframes of both species. The down-regulated and the
# common miRNAs are already inside (`mirna_regulation`, `common_both_species`)
df_per_mirna <- bind_rows(
  merged_clean$aae_per_mirna,
  merged_clean$aal_per_mirna
)

# Merge the `all` dataframes of both species
df_all <- bind_rows(
  merged_clean$aae_all,
  merged_clean$aal_all
)

# Merge the immune subsets (own files). `aae_per_mirna_immune` has no rows,
# so only aal is in the immune `per_mirna` file
df_all_immune <- bind_rows(
  merged_clean$aae_all_immune,
  merged_clean$aal_all_immune
)

df_per_mirna_immune <- merged_clean$aal_per_mirna_immune

# ==== SAVE MERGED DATAFRAMES =====
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(df_per_mirna, file = file.path(output_dir, "final_expanded_ann_per_mirna.csv"), row.names = FALSE)
write.csv(df_all, file = file.path(output_dir, "final_expanded_ann_all.csv"), row.names = FALSE)
write.csv(df_per_mirna_immune, file = file.path(output_dir, "final_expanded_ann_per_mirna_immune.csv"), row.names = FALSE)
write.csv(df_all_immune, file = file.path(output_dir, "final_expanded_ann_all_immune.csv"), row.names = FALSE)
