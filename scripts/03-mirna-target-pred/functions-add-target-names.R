# ~~~~~ FUNCTIONS: ADD TARGET NAMES ~~~~~ #
# Shared by 02-aae-add-target-names.R and 00-aal-add-target-names.R. Each of
# those scripts builds the species lookup table (VectorBase transcript id ->
# UniProt/UniParc ids) and calls `add_target_names_species()`.
#
# Vocabulary used in all the outputs:
# - site:       one miRanda hit (miRNA x transcript x position)
# - transcript: one VectorBase transcript id (AAEL019426-RE). This is the
#               "target" id of miRanda
# - gene:       VectorBase gene id (AAEL019426). A gene can have several
#               transcripts (-RC, -RD, -RE)
# - id:         one UniProt or UniParc id. UniParc ids start with "UPI". One
#               transcript can map to SEVERAL ids; they all come from the same
#               VectorBase transcript id, so they are not independent targets.

library("dplyr")
library("tidyr")

# Columns that every divided csv (output of 01-divide-up-down.R) must have
required_target_cols <- c(
  "microRNA", "mRNA", "gene_id", "energy", "targetStart", "targetEnd",
  "score", "mirna_expression"
)

# ==== Classify ids ==== #
# UniParc ids are "UPI" + 10 hexadecimal characters (e.g. UPI000B77A70C). Any
# other id in the lookup tables is a UniProt accession.
classify_id <- function(id) {
  dplyr::case_when(
    is.na(id) ~ NA_character_,
    grepl("^UPI[0-9A-F]{10}$", id) ~ "uniparc",
    TRUE ~ "uniprot"
  )
}

# ==== Lookup table: one row per transcript-id pair ==== #
# `lookup` needs the columns transcript_id and uniprot_id (and optionally
# transcript_product_descrip). VectorBase (Ae. albopictus) stores several ids
# in one cell separated by commas, and uses "N/A" for no id.
split_ids <- function(lookup) {
  lookup %>%
    tidyr::separate_rows(uniprot_id, sep = ",") %>%
    dplyr::mutate(
      uniprot_id = trimws(uniprot_id),
      uniprot_id = dplyr::if_else(uniprot_id %in% c("", "N/A", "NA"), NA_character_, uniprot_id)
    ) %>%
    dplyr::distinct() %>%
    # A transcript that has ids does not also need an empty (NA) row
    dplyr::group_by(transcript_id) %>%
    dplyr::filter(!(is.na(uniprot_id) & any(!is.na(uniprot_id)))) %>%
    dplyr::ungroup()
}

# ==== Read the divided targets ==== #
read_divided_targets <- function(divide_dir, species, group) {
  path <- file.path(divide_dir, paste0(species, "-miranda-", group, ".csv"))
  stopifnot(file.exists(path))
  df <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(required_target_cols %in% colnames(df)))
  df
}

# One data frame per miRNA, read from the already divided individual files
read_divided_mirnas <- function(divide_dir, species, group) {
  dir <- file.path(divide_dir, "individual-mirnas", paste0(species, "-", group))
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  stopifnot(length(files) > 0)
  out <- lapply(files, read.csv, stringsAsFactors = FALSE)
  names(out) <- sub("\\.csv$", "", basename(files))
  for (mirna in names(out)) {
    stopifnot(all(required_target_cols %in% colnames(out[[mirna]])))
    # The file name must be the miRNA it contains
    stopifnot(all(out[[mirna]]$microRNA == mirna))
  }
  out
}

# ==== Add transcript/gene/id columns to the targets ==== #
# - mRNA is kept as it comes from miRanda (aal has a ".1" version suffix)
# - transcript_id is mRNA without the version suffix, to match the lookup
# - one row per site x id (a site is repeated when its transcript has several
#   ids); ids_per_transcript tells how many ids come from that transcript
add_target_names <- function(targets, lookup) {
  stopifnot(all(required_target_cols %in% colnames(targets)))
  out <- targets %>%
    dplyr::mutate(transcript_id = sub("\\.[0-9]+$", "", mRNA)) %>%
    dplyr::left_join(lookup, by = "transcript_id", relationship = "many-to-many") %>%
    dplyr::mutate(id_type = classify_id(uniprot_id)) %>%
    dplyr::group_by(transcript_id) %>%
    dplyr::mutate(ids_per_transcript = dplyr::n_distinct(uniprot_id, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::relocate(
      transcript_id, gene_id, dplyr::any_of("transcript_product_descrip"),
      uniprot_id, id_type, ids_per_transcript,
      .after = mRNA
    )
  # Every target transcript must exist in the lookup table
  stopifnot(all(out$transcript_id %in% lookup$transcript_id))
  out
}

# ==== One row per id: the best site of each id ==== #
# Sorted by highest score and lowest energy, then the first row of every id is
# kept. Rows without an id are removed.
best_site_per_id <- function(df) {
  df %>%
    dplyr::filter(!is.na(uniprot_id)) %>%
    dplyr::arrange(dplyr::desc(score), energy) %>%
    dplyr::distinct(uniprot_id, .keep_all = TRUE)
}

# ==== Statistics of one annotated table ==== #
# Only unique ids are counted. Counts that depend on several ids coming from
# the same VectorBase transcript are named explicitly.
summarise_ids <- function(df, species, group, level, mirna = "ALL") {
  n_transcripts <- dplyr::n_distinct(df$transcript_id)
  with_id <- df[!is.na(df$uniprot_id), ]
  pairs <- dplyr::distinct(with_id, transcript_id, uniprot_id, id_type)
  ids_per_tx <- dplyr::count(pairs, transcript_id, name = "n")
  tx_per_id <- dplyr::count(pairs, uniprot_id, name = "n")
  multi_tx <- ids_per_tx$transcript_id[ids_per_tx$n > 1]
  data.frame(
    species = species,
    group = group,
    level = level,
    microRNA = mirna,
    n_sites = nrow(dplyr::distinct(df, microRNA, mRNA, targetStart, targetEnd)),
    n_transcripts = n_transcripts,
    n_genes = dplyr::n_distinct(df$gene_id),
    n_transcripts_with_id = dplyr::n_distinct(with_id$transcript_id),
    n_transcripts_without_id = n_transcripts - dplyr::n_distinct(with_id$transcript_id),
    n_unique_ids = dplyr::n_distinct(pairs$uniprot_id),
    n_unique_uniprot = dplyr::n_distinct(pairs$uniprot_id[pairs$id_type == "uniprot"]),
    n_unique_uniparc = dplyr::n_distinct(pairs$uniprot_id[pairs$id_type == "uniparc"]),
    # Same VectorBase transcript id mapping to more than one id
    n_transcripts_with_multiple_ids_same_vectorbase_id = length(multi_tx),
    max_ids_per_transcript = if (nrow(ids_per_tx) > 0) max(ids_per_tx$n) else 0L,
    n_ids_from_transcripts_with_multiple_ids = dplyr::n_distinct(pairs$uniprot_id[pairs$transcript_id %in% multi_tx]),
    # Same id found in more than one VectorBase transcript
    n_ids_shared_by_multiple_transcripts = sum(tx_per_id$n > 1),
    n_transcript_id_pairs = nrow(pairs),
    stringsAsFactors = FALSE
  )
}

# ==== Transcripts that map to more than one id ==== #
list_multi_id_transcripts <- function(df, species, group) {
  df %>%
    dplyr::filter(!is.na(uniprot_id)) %>%
    dplyr::distinct(transcript_id, gene_id, uniprot_id, id_type) %>%
    dplyr::group_by(transcript_id, gene_id) %>%
    dplyr::summarise(
      n_ids = dplyr::n(),
      n_uniprot = sum(id_type == "uniprot"),
      n_uniparc = sum(id_type == "uniparc"),
      ids = paste(sort(uniprot_id), collapse = "; "),
      .groups = "drop"
    ) %>%
    dplyr::filter(n_ids > 1) %>%
    dplyr::arrange(dplyr::desc(n_ids), transcript_id) %>%
    dplyr::mutate(species = species, group = group, .before = 1)
}

# ==== Whole workflow for one species ==== #
# For each group (up, down, common):
# 1. annotates the group csv and the individual miRNA csvs that
#    01-divide-up-down.R already wrote
# 2. keeps the best site of every unique id
# 3. writes the annotated and unique-id tables to `output_dir`. The statistics
#    are returned in `summary` and saved by each species script
# Returns (invisibly) the data frames, so other scripts can source() the species
# script and use them.
add_target_names_species <- function(species, lookup, divide_dir, output_dir,
                                     groups = c("up", "down", "common"),
                                     energy_cutoff = -20) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  annotated <- list()
  unique_ids <- list()
  by_mirna <- list() # unique ids per miRNA (old `candidates_miranda`)
  summaries <- list()
  multi_id <- list()

  for (group in groups) {
    # --- whole group --- #
    targets <- read_divided_targets(divide_dir, species, group)
    # energy and score filters were applied in 01-divide-up-down.R
    stopifnot(all(targets$energy <= energy_cutoff))

    ann <- add_target_names(targets, lookup)
    uniq <- best_site_per_id(ann)

    group_summary <- summarise_ids(ann, species, group, level = "group")
    # No site may be lost or created by the merge
    stopifnot(group_summary$n_sites == nrow(targets))
    stopifnot(group_summary$n_unique_ids == nrow(uniq))

    annotated[[group]] <- ann
    unique_ids[[group]] <- uniq
    summaries[[length(summaries) + 1]] <- group_summary
    multi_id[[group]] <- list_multi_id_transcripts(ann, species, group)

    write.csv(ann, file.path(output_dir, paste0(species, "-", group, "-annotated.csv")), row.names = FALSE)
    write.csv(uniq, file.path(output_dir, paste0(species, "-", group, "-unique-ids.csv")), row.names = FALSE)

    # --- individual miRNAs (already divided) --- #
    mirna_targets <- read_divided_mirnas(divide_dir, species, group)
    stopifnot(setequal(names(mirna_targets), unique(targets$microRNA)))
    stopifnot(sum(vapply(mirna_targets, nrow, integer(1))) == nrow(targets))

    mirna_dir <- file.path(output_dir, "individual-mirnas", group)
    dir.create(file.path(mirna_dir, "annotated"), showWarnings = FALSE, recursive = TRUE)
    dir.create(file.path(mirna_dir, "unique-ids"), showWarnings = FALSE, recursive = TRUE)

    by_mirna[[group]] <- list()
    for (mirna in names(mirna_targets)) {
      mirna_ann <- add_target_names(mirna_targets[[mirna]], lookup)
      mirna_uniq <- best_site_per_id(mirna_ann)
      by_mirna[[group]][[mirna]] <- mirna_uniq
      summaries[[length(summaries) + 1]] <- summarise_ids(mirna_ann, species, group, level = "miRNA", mirna = mirna)
      write.csv(mirna_ann, file.path(mirna_dir, "annotated", paste0(mirna, ".csv")), row.names = FALSE)
      write.csv(mirna_uniq, file.path(mirna_dir, "unique-ids", paste0(mirna, ".csv")), row.names = FALSE)
    }
    cat("Done:", species, group, "-", length(mirna_targets), "miRNAs\n")
  }

  summary_ids <- dplyr::bind_rows(summaries)
  multi_id_transcripts <- dplyr::bind_rows(multi_id)
  write.csv(multi_id_transcripts, file.path(output_dir, paste0(species, "-transcripts-with-multiple-ids.csv")), row.names = FALSE)

  invisible(list(
    annotated = annotated,
    unique_ids = unique_ids,
    by_mirna = by_mirna,
    summary = summary_ids,
    multi_id_transcripts = multi_id_transcripts
  ))
}
