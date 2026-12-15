# ~~~~~ PROTEINS OF ENRICHED PROCESSES ~~~~~~
# This script takes the fused STRING enrichment tables from 01-fuse-enrichment-results.R
# and expands them to one row per protein of each enriched term.
# The protein ids are then matched to their names and descriptions with the STRING
# protein annotation files of the G1 runs (all targets of each species).
# Finally, the immune terms (is_immune_non_domain == "yes") are saved separately.
#
# Run from the project root. The fused tables already carry species, group, miRNA
# regulation and the immune flags, so nothing is added here except the protein columns.

# ==== LOAD LIBRARIES ====
library(dplyr)
library(readr)
library(tidyr)
library(stringr)

# ==== PATHS ====
fused_dir <- "results/03-enrichment/03-fused-enrichments-by-species"
annotation_dir <- "databases/03-enrichment/string-annotations"
output_dir <- "results/03-enrichment/04-enrich-full-anotation"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ==== IMPORT DATA ====
## Fused enrichment tables (all columns are read as text first, then numbers are converted;
## otherwise columns that start with NA, like common_both_species, are guessed as logical)
read_fused <- function(path) {
  read_csv(path, col_types = cols(.default = col_character())) |>
    mutate(across(
      c(
        observed_gene_count,
        background_gene_count,
        strength,
        signal,
        false_discovery_rate,
        taxon_id,
        merge_similarity
      ),
      as.numeric
    ))
}

# Per miRNA
per_mirna_stringdb <- read_fused(file.path(fused_dir, "per-mirna-stringdb.csv"))

# All
all_stringdb <- read_fused(file.path(fused_dir, "all-stringdb.csv"))

## STRING protein annotations: G1 (all targets) of each species.
## The header of these exports has "annotation" and "domain_summary_url" in the wrong order,
## so columns are named by position and checked below.
read_string_annotation <- function(path, species) {
  read_tsv(
    path,
    skip = 1,
    col_names = c(
      "node",
      "matching_proteins_id_network",
      "annotation",
      "domain_summary_url",
      "other_names_and_aliases"
    ),
    col_types = cols(.default = col_character()),
    quote = ""
  ) |>
    mutate(species = species) |>
    select(species, matching_proteins_id_network, annotation)
}

mapped_protein_ids_stringdb <- bind_rows(
  read_string_annotation(
    file.path(annotation_dir, "g1_aae-all_string-prot_ann.tsv"),
    "Aedes aegypti"
  ),
  read_string_annotation(
    file.path(annotation_dir, "g1_aal-all_string-prot_ann.tsv"),
    "Aedes albopictus"
  )
)

stopifnot(
  # annotation holds the description, not the SMART link
  !any(str_detect(mapped_protein_ids_stringdb$annotation, "^https?://"), na.rm = TRUE),
  # one annotation per protein and species
  !anyDuplicated(mapped_protein_ids_stringdb[, c(
    "species",
    "matching_proteins_id_network"
  )])
)

# ==== FUNCTION TO EXTRACT PROTEIN IDS FROM ENRICHED PROCESSES ====
# Each enriched term lists its proteins as comma-separated ids and labels.
# This function turns them into one row per protein.
# Placeholder rows ("no export") have no proteins and are kept as a single row.
expand_genes_to_rows_stringdb <- function(df) {
  n_ids <- str_count(df$matching_proteins_id_network, ",")
  n_labels <- str_count(df$matching_proteins_labels_network, ",")
  stopifnot(identical(n_ids, n_labels)) # ids and labels must line up one to one

  df |>
    separate_rows(
      matching_proteins_id_network,
      matching_proteins_labels_network,
      sep = ","
    )
}

expanded_per_mirna_stringdb <- expand_genes_to_rows_stringdb(per_mirna_stringdb)
expanded_all_stringdb <- expand_genes_to_rows_stringdb(all_stringdb)

# ==== FUNCTION TO MATCH PROTEIN IDS TO NAMES ====
# Adds the STRING annotation of each protein, matched by species and STRING id.
map_stringdb_annotations <- function(df, mapping_df = mapped_protein_ids_stringdb) {
  n_before <- nrow(df)

  out <- df |>
    left_join(
      mapping_df,
      by = c("species", "matching_proteins_id_network"),
      relationship = "many-to-one"
    ) |>
    mutate(across(where(is.character), ~ na_if(.x, ""))) |>
    relocate(annotation, .after = matching_proteins_labels_network)

  # Every real protein must have an annotation and no row may be gained or lost
  stopifnot(nrow(out) == n_before)
  missing_annotation <- out |>
    filter(export_status == "exported", is.na(annotation))
  stopifnot(nrow(missing_annotation) == 0)

  out
}

full_expanded_per_mirna_stringdb <- map_stringdb_annotations(
  expanded_per_mirna_stringdb
)
full_expanded_all_stringdb <- map_stringdb_annotations(expanded_all_stringdb)

# ==== STRIP TAX ID FROM UNIPROT IDs ====
# Remove the leading 7159. or 7160. from matching_proteins_id_network.
remove_tax_id <- function(df) {
  df |>
    mutate(
      matching_proteins_id_network = str_remove(
        matching_proteins_id_network,
        "^[0-9]+\\."
      )
    )
}

full_expanded_per_mirna_stringdb <- remove_tax_id(
  full_expanded_per_mirna_stringdb
)
full_expanded_all_stringdb <- remove_tax_id(full_expanded_all_stringdb)

# ==== SAVE FULL EXPANDED TABLES ====
write_csv(
  full_expanded_per_mirna_stringdb,
  file.path(output_dir, "full-expanded-per-mirna-stringdb.csv")
)
write_csv(
  full_expanded_all_stringdb,
  file.path(output_dir, "full-expanded-all-stringdb.csv")
)

# ==== FILTER IMMUNE PROCESSES ====
# Immune terms that do not come from the domain databases (InterPro, UniProt Keywords, Pfam, SMART)
immune_expanded_all_stringdb <- full_expanded_all_stringdb |>
  filter(is_immune_non_domain == "yes")

immune_expanded_per_mirna_stringdb <- full_expanded_per_mirna_stringdb |>
  filter(is_immune_non_domain == "yes")

# ==== SAVE FINAL IMMUNE TABLES ====
write_csv(
  immune_expanded_all_stringdb,
  file.path(output_dir, "immune-expanded-all-stringdb.csv")
)
write_csv(
  immune_expanded_per_mirna_stringdb,
  file.path(output_dir, "immune-expanded-per-mirna-stringdb.csv")
)
