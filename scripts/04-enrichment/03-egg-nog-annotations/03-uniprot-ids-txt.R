# ~~~~~~ CONVERT UNIQUE UNIPROT IDS TO TXT FILES ~~~~~~
# This script converts the `matching_proteins_id_network` that are MISSING from the eggNOG input into text files, and then the fetch-uniprot-prot-seq.py script gets their sequences for subsequent EggNog mapping.
#
# Why only the missing ids: the eggNOG-mapper step was done ahead of time, to save time, using ALL the
# target proteins of each species and not only the enriched proteins. Some enriched ids are not in that
# input, so they were never annotated with eggNOG. This script finds them (full and immune tables), so
# their sequences are fetched again with fetch-uniprot-prot-seq.py and eggNOG is run only for them.
#
# How the eggNOG input is read: the fasta files that went into eggNOG-mapper
# (sequences/04-enrichment/00-stringdb-input/all/uniprot-<aae|aal>-miranda-all.fasta). Headers are
# ">tr|<accession>|..." for active entries and ">UPI... status=..." (UniParc) for deleted ones, so an enriched
# id counts as already run when its accession is in a header or its UniParc id (uniparc_id column) is.
#
# Output (results/03-enrichment/05-eggnog-annotation/uniprot_ids_txt/):
#   - aae_missing_eggnog.txt, aal_missing_eggnog.txt: one unique UniProt id per line
#   - missing_eggnog_ids.csv: the same ids with their UniProt status, UniParc id, the tables where they
#     appear and `reason`: not_in_target_list (never an input) or in_target_list_not_in_fasta (in the list
#     of target ids but no matching sequence in the fasta, e.g. a deleted id whose UniParc id differs)

# ===== Add libraries =====
library(dplyr)
library(tidylog, warn.conflicts = FALSE)

# ===== Import data =====
# Gives annotated_by_species (a list with one df per species and table) and output_dir
source("scripts/04-enrichment/03-egg-nog-annotations/02-separate-df-by-species.R")

# Fasta files used as eggNOG input, and the lists of target ids they were made from
fasta_dir <- "sequences/04-enrichment/00-stringdb-input/all"
raw_input_dir <- "results/03-enrichment/01-raw-input-output/input/all"
species_codes_eggnog <- c("aae", "aal")

read_ids <- function(file) {
  ids <- trimws(readLines(file))
  ids[ids != ""]
}

# Accessions (">tr|ACC|NAME", ">sp|ACC|NAME") and UniParc ids (">UPI... status=active") in the fasta headers
read_fasta_ids <- function(file) {
  headers <- sub("^>", "", grep("^>", readLines(file), value = TRUE))
  first_word <- sub("[[:space:]].*$", "", headers)
  list(
    accessions = unique(sapply(strsplit(first_word[grepl("\\|", first_word)], "|", fixed = TRUE), `[`, 2)),
    uniparc = unique(first_word[startsWith(first_word, "UPI")])
  )
}

# ===== Find ids missing from the eggNOG input =====
ids_dir <- file.path(output_dir, "uniprot_ids_txt")
dir.create(ids_dir, recursive = TRUE, showWarnings = FALSE)

missing_list <- list()

for (species_code in species_codes_eggnog) {
  fasta_ids <- read_fasta_ids(file.path(fasta_dir, paste0("uniprot-", species_code, "-miranda-all.fasta")))
  target_ids <- read_ids(file.path(raw_input_dir, paste0("uniprot-", species_code, "-miranda-all.txt")))

  # All the tables of this species (full and immune, "all" and per_mirna)
  datasets <- names(annotated_by_species)[startsWith(names(annotated_by_species), paste0(species_code, "_"))]

  ids_table <- do.call(rbind, lapply(datasets, function(dataset_name) {
    df <- annotated_by_species[[dataset_name]]
    # Placeholder rows ("no export") have no id
    df <- df[!is.na(df$matching_proteins_id_network) & df$matching_proteins_id_network != "", ]
    if (nrow(df) == 0) {
      return(NULL)
    }
    data.frame(
      dataset = dataset_name,
      id = df$matching_proteins_id_network,
      uniprot_status = as.character(df$uniprot_status),
      uniparc_id = as.character(df$uniparc_id),
      uniprot_id_current = as.character(df$uniprot_id_current),
      stringsAsFactors = FALSE
    )
  }))

  missing_list[[species_code]] <- ids_table %>%
    # Already run in eggNOG: accession or UniParc id found in the fasta headers
    dplyr::filter(!(id %in% fasta_ids$accessions | uniparc_id %in% fasta_ids$uniparc)) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(
      species = species_code,
      uniprot_status = dplyr::first(na.omit(uniprot_status)),
      uniparc_id = dplyr::first(na.omit(uniparc_id)),
      uniprot_id_current = dplyr::first(na.omit(uniprot_id_current)),
      datasets = paste(sort(unique(dataset)), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::mutate(reason = if_else(id %in% target_ids, "in_target_list_not_in_fasta", "not_in_target_list")) %>%
    dplyr::relocate(species)

  cat("\n", species_code, ": ", length(unique(ids_table$id)), " enriched ids, ",
    nrow(missing_list[[species_code]]), " missing from the eggNOG input\n",
    sep = ""
  )
  print(table(missing_list[[species_code]]$uniprot_status, missing_list[[species_code]]$reason, useNA = "ifany"))

  # Only unique ids
  writeLines(
    missing_list[[species_code]]$id,
    con = file.path(ids_dir, paste0(species_code, "_missing_eggnog.txt"))
  )
}

write.csv(do.call(rbind, missing_list), file = file.path(ids_dir, "missing_eggnog_ids.csv"), row.names = FALSE)
