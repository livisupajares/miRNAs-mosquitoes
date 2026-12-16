# ~~~~~ EGGNOG STATISTICS ~~~~~
# This script reads the eggNOG-mapper results, stacks the two runs of each species and counts how many of the
# ENRICHED proteins (the `matching_proteins_id_network` of each dataset) were and were not annotated with eggNOG.
#
# The eggNOG files (databases/04-eggnog-annotation/) are per species and not per group:
#   - g1_<aae|aal>_all_eggnog.xlsx:         run done ahead of time on ALL the targets of the species
#   - g1_<aae|aal>_all_eggnog_missing.xlsx: run done afterwards on the enriched ids that were missing from the first
# "Stacked" means the rows of both runs are put one below the other in one table per species. eggNOG annotates
# each protein, not each group, so that table is later joined (05-merge-eggnog-uniprot-ann.R) to every dataset
# (aae_all, aae_per_mirna, the immune subsets, ...) by protein id.
#
# How an enriched id is matched to an eggNOG row (`query` column; ">tr|ACC|NAME", ">sp|ACC|NAME" or ">UPI..."):
#   1. its accession (`matching_proteins_id_network`), 2. its UniParc id (`uniparc_id`, deleted accessions
#   were sent to eggNOG as UniParc entries), 3. its current accession (`uniprot_id_current`, renamed accessions).
# eggNOG does not list the queries it found no hit for, so an enriched id is "not annotated" when it has no
# row ("no_eggnog_hit") or its row has NA in `Description`, `Preferred_name` and `PFAMs` ("row_all_na").
#
# Output (results/03-enrichment/05-eggnog-annotation/):
#   - output_clean/<aae|aal>_all_eggnog.csv: the stacked and cleaned eggNOG table of the species
#   - statistics/eggnog-summary.csv: one row per dataset with the counts
#   - statistics/eggnog-ids.csv: one row per enriched id of each dataset with how it matched and its status

# ===== LOAD LIBRARIES =====
library(dplyr)
library(stringr)
library(readxl)
library(tidylog, warn.conflicts = FALSE)

# ===== Import the enriched datasets =====
# Gives annotated_by_species (a list with one df per species and table), output_dir and stats_dir
source("scripts/04-enrichment/03-egg-nog-annotations/02-separate-df-by-species.R")

# ===== SETTINGS =====
eggnog_dir <- "databases/04-eggnog-annotation"
clean_dir <- file.path(output_dir, "output_clean")
dir.create(clean_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(stats_dir, recursive = TRUE, showWarnings = FALSE)

# Columns kept from eggNOG
eggnog_columns <- c("Description", "Preferred_name", "PFAMs")

# ===== LOAD AND STACK THE EGGNOG RUNS =====
read_eggnog_species <- function(species_code) {
  runs <- c(
    all = paste0("g1_", species_code, "_all_eggnog.xlsx"),
    missing = paste0("g1_", species_code, "_all_eggnog_missing.xlsx")
  )

  stacked <- bind_rows(lapply(names(runs), function(run) {
    df <- read_excel(file.path(eggnog_dir, runs[[run]]), col_types = "text") # all columns as character
    df$eggnog_run <- run
    df
  }))

  # Change cells with "-" to NA
  stacked[] <- lapply(stacked, na_if, "-")

  # Extract the accession from `query` ("tr|ACC|NAME", "sp|ACC|NAME"). UniParc ids (UPI...) stay as they are
  stacked <- stacked %>%
    mutate(
      uniprot_id = if_else(
        str_detect(query, "^[a-z]{2}\\|[^|]+\\|"),
        str_extract(query, "^[a-z]{2}\\|([^|]+)\\|", group = 1),
        query
      ),
      .after = query
    ) %>%
    select(query, uniprot_id, eggnog_run, all_of(eggnog_columns))

  # An id that is in both runs is kept once (first run)
  n_both <- sum(duplicated(stacked$uniprot_id))
  cat(species_code, ": ", nrow(stacked), " rows (", paste(names(table(stacked$eggnog_run)), table(stacked$eggnog_run), collapse = ", "),
    "), ", n_both, " id(s) in both runs\n",
    sep = ""
  )
  stacked %>% distinct(uniprot_id, .keep_all = TRUE)
}

species_codes_eggnog <- c("aae", "aal")
eggnog_by_species <- setNames(lapply(species_codes_eggnog, read_eggnog_species), species_codes_eggnog)

# ===== SAVE THE CLEANED EGGNOG TABLES =====
for (species_code in species_codes_eggnog) {
  write.csv(eggnog_by_species[[species_code]],
    file = file.path(clean_dir, paste0(species_code, "_all_eggnog.csv")), row.names = FALSE
  )
}

# ===== JOIN FUNCTION (also used by 05-merge-eggnog-uniprot-ann.R) =====
# Adds to a dataset: `description_eggnog`, `preferred_name_eggnog`, `pfams_eggnog`, `eggnog_match` (how the id was
# found: accession, uniparc_id, uniprot_id_current or no_eggnog_row) and `eggnog_status` (annotated, row_all_na,
# no_eggnog_hit). Rows without an id (placeholder rows) get NA. The number of rows does not change.
join_eggnog <- function(df, eggnog_species) {
  known <- eggnog_species$uniprot_id
  n_rows <- nrow(df)

  df <- df %>%
    mutate(
      eggnog_match = case_when(
        is.na(matching_proteins_id_network) | matching_proteins_id_network == "" ~ NA_character_,
        matching_proteins_id_network %in% known ~ "accession",
        uniparc_id %in% known ~ "uniparc_id",
        uniprot_id_current %in% known ~ "uniprot_id_current",
        TRUE ~ "no_eggnog_row"
      ),
      eggnog_key = case_when(
        eggnog_match == "accession" ~ matching_proteins_id_network,
        eggnog_match == "uniparc_id" ~ uniparc_id,
        eggnog_match == "uniprot_id_current" ~ uniprot_id_current,
        TRUE ~ NA_character_
      )
    ) %>%
    left_join(
      eggnog_species %>%
        select(uniprot_id, description_eggnog = Description, preferred_name_eggnog = Preferred_name, pfams_eggnog = PFAMs),
      by = c("eggnog_key" = "uniprot_id"), na_matches = "never"
    ) %>%
    mutate(eggnog_status = case_when(
      is.na(eggnog_match) ~ NA_character_,
      eggnog_match == "no_eggnog_row" ~ "no_eggnog_hit",
      is.na(description_eggnog) & is.na(preferred_name_eggnog) & is.na(pfams_eggnog) ~ "row_all_na",
      TRUE ~ "annotated"
    )) %>%
    select(-eggnog_key)

  stopifnot(nrow(df) == n_rows)
  df
}

# ===== STATISTICS OF THE ENRICHED IDS =====
summary_list <- list()
ids_list <- list()

for (dataset_name in names(annotated_by_species)) {
  species_code <- sub("_.*$", "", dataset_name)
  df_all_rows <- annotated_by_species[[dataset_name]]

  # Placeholder rows ("no export") have no id: they are not records
  df <- df_all_rows[!is.na(df_all_rows$matching_proteins_id_network) & df_all_rows$matching_proteins_id_network != "", ]
  if (nrow(df) == 0) {
    cat("\nNo rows for", dataset_name, "\n")
    next
  }

  # One row per id (an id is in several rows, one per enriched term, and always gets the same result)
  per_id <- df %>%
    distinct(matching_proteins_id_network, .keep_all = TRUE) %>%
    join_eggnog(eggnog_by_species[[species_code]])

  n_ids <- nrow(per_id)
  n_status <- function(x) sum(per_id$eggnog_status == x)
  n_match <- function(x) sum(per_id$eggnog_match == x)

  summary_list[[dataset_name]] <- data.frame(
    dataset = dataset_name,
    species = species_code,
    n_ids = n_ids,
    matched_accession = n_match("accession"),
    matched_uniparc_id = n_match("uniparc_id"),
    matched_uniprot_id_current = n_match("uniprot_id_current"),
    n_annotated = n_status("annotated"),
    n_row_all_na = n_status("row_all_na"),
    n_no_eggnog_hit = n_status("no_eggnog_hit"),
    n_not_annotated = n_status("row_all_na") + n_status("no_eggnog_hit"),
    pct_not_annotated = round(100 * (n_status("row_all_na") + n_status("no_eggnog_hit")) / n_ids, 1),
    stringsAsFactors = FALSE
  )

  ids_list[[dataset_name]] <- data.frame(
    dataset = dataset_name,
    matching_proteins_id_network = per_id$matching_proteins_id_network,
    uniprot_status = as.character(per_id$uniprot_status),
    eggnog_match = per_id$eggnog_match,
    eggnog_status = per_id$eggnog_status,
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_list)
ids_df <- do.call(rbind, ids_list)

cat("\n=== Enriched ids annotated with eggNOG ===\n")
print(summary_df, row.names = FALSE)

write.csv(summary_df, file = file.path(stats_dir, "eggnog-summary.csv"), row.names = FALSE)
write.csv(ids_df, file = file.path(stats_dir, "eggnog-ids.csv"), row.names = FALSE)
