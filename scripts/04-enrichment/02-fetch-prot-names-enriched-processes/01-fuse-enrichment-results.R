# ~~~~~ FUSE ENRICHMENT RESULTS ~~~~~
# Reads the STRING enrichment exports (results/03-enrichment/02-enrichment-string/)
# and builds two tidy data frames that contain both species (Aedes aegypti and
# Aedes albopictus):
#   - per_mirna_stringdb: one row per enriched term per miRNA (groups G5a, G5b, G6, G7)
#   - all_stringdb:       one row per enriched term per pooled target set (groups G1 to G4b)
#
# File name convention of the exports:
#   <group>_<species>-<set>[_<similarity>].tsv          e.g. g1_aae-all_0.6.tsv, g6_aal-miR-87.tsv
#   <group>_<species>-<set>-imm[_<similarity>].tsv      same file, but only the immune-related terms
# where <similarity> (0.6 or 0.7) is the "Merge rows by term similarity" cutoff
# that was used in the STRING web server (it is NOT the network confidence score).
#
# This script does not depend on the old Google Sheets exports.
# Run it from the root of the project.

# ==== Load libraries ====
library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tibble)

# ==== SETTINGS ====
input_dir <- "results/03-enrichment/02-enrichment-string"
output_dir <- "results/03-enrichment/03-fused-enrichments-by-species"

# STRING version used for ALL the enrichments (the old exports said v12.0)
string_version <- "STRINGv12.5"

# Datasets (enrichment categories) that describe protein domains/keywords rather
# than biological processes. Used to flag immune terms that are NOT from these
domain_datasets <- c("InterPro", "UniProt Keywords", "Pfam", "SMART")

# Names used by the STRING web server -> names used in the previous analysis
dataset_names <- c(
  "GO Process"      = "GO Biological Process",
  "GO Component"    = "GO Cellular Component",
  "GO Function"     = "GO Molecular Function",
  "COMPARTMENTS"    = "Subcellular Location",
  "STRING clusters" = "Local Network Cluster String"
  # InterPro, UniProt Keywords, SMART, Pfam, KEGG and Reactome keep their name
)

# Species metadata (constant per species)
species_info <- tribble(
  ~species_code, ~species,           ~taxon_id, ~assembly_name,          ~stringdb_id,
  "aae",         "Aedes aegypti",     7159,      "yellow fever mosquito", "STRING.7159.Aedes",
  "aal",         "Aedes albopictus",  7160,      "asian tiger mosquito",  "STRING.7160.Aedes"
)

# Group definitions (G1 to G7)
# mirna_regulation:    regulation of the miRNAs whose targets are in the group
#                      ("up", "down" or "both" when the group pools up- and down-regulated miRNAs)
# common_both_species: whether the miRNAs are common to both species ("yes" or "no").
#                      NA when the group definition does not say so (G1 to G3)
group_info <- tribble(
  ~group, ~group_name,                        ~group_description,                                                                                 ~mirna_regulation, ~common_both_species,
  "G1",   "All targets",                      "Targets of up- and down-regulated miRNAs pooled, shared targets counted once",                      "both",            NA,
  "G2",   "Up-regulated miRNAs",              "Targets of up-regulated miRNAs",                                                                    "up",              NA,
  "G3",   "Down-regulated miRNAs",            "Targets of down-regulated miRNAs",                                                                  "down",            NA,
  "G4",   "Common miRNAs",                    "Targets of the miRNAs paired between species (top 5, 0 mismatches in the seed region)",             "both",            "yes",
  "G4a",  "Common up-regulated miRNAs",       "Targets of the common miRNAs that are up-regulated in the species",                                 "up",              "yes",
  "G4b",  "Common down-regulated miRNAs",     "Targets of the common miRNAs that are down-regulated in the species",                               "down",            "yes",
  "G5a",  "Per-miRNA, common up-regulated",   "One enrichment analysis per up-regulated miRNA that is common to both species",                              "up",              "yes",
  "G5b",  "Per-miRNA, common down-regulated", "One enrichment analysis per down-regulated miRNA that is common to both species",                            "down",            "yes",
  "G6",   "Per-miRNA, up-regulated",          "One enrichment analysis per up-regulated miRNA that is not common (excludes G5a miRNAs)",                    "up",              "no",
  "G7",   "Per-miRNA, down-regulated",        "One enrichment analysis per down-regulated miRNA that is not common (excludes G5b miRNAs)",                  "down",            "no"
) |>
  # group_definition = name + description, written once; the pieces are not kept
  mutate(group_definition = paste0(group_name, ": ", group_description)) |>
  select(-group_description)

per_mirna_groups <- c("G5a", "G5b", "G6", "G7")

# ==== LIST THE FILES AND PARSE THEIR NAMES ====
files <- tibble(path = list.files(input_dir, pattern = "\\.tsv$", full.names = TRUE)) |>
  mutate(
    file = basename(path),
    is_imm = str_detect(file, "-imm"),
    # Stem without extension and without "-imm": the complete file and its
    # immune subset share the same stem, so we can match them
    stem = str_remove(str_remove(file, "\\.tsv$"), "-imm"),
    # "g4b" -> "G4b" (capital G, lower-case letter), as in the group table
    group = paste0("G", str_remove(str_extract(stem, "^g[0-9]+[ab]?"), "^g")),
    species_code = str_extract(stem, "(?<=_)(aae|aal)(?=-)"),
    # Everything after "<species>-" and before an optional _<similarity> suffix
    set_name = str_match(stem, "_(?:aae|aal)-(.+?)(?:_[0-9.]+)?$")[, 2],
    merge_similarity = as.numeric(str_match(stem, "_([0-9]\\.[0-9]+)$")[, 2])
  )

# Make sure every file name was understood
stopifnot(!anyNA(files$group), !anyNA(files$species_code), !anyNA(files$set_name))
stopifnot(all(files$group %in% group_info$group))

cat("Files found:", nrow(files), "(", sum(!files$is_imm), "complete,", sum(files$is_imm), "immune subsets )\n")

# ==== READ THE FILES ====
# STRING exports have a "#category" header (or "#color" + "category" when the
# colours were exported too). We rename the columns by name, not by position.
col_names <- c(
  dataset = "category",
  term_ID = "term ID",
  term_description = "term description",
  observed_gene_count = "observed gene count",
  background_gene_count = "background gene count",
  strength = "strength",
  signal = "signal",
  false_discovery_rate = "false discovery rate",
  matching_proteins_id_network = "matching proteins in your network (IDs)",
  matching_proteins_labels_network = "matching proteins in your network (labels)"
)

read_string_export <- function(path) {
  read_tsv(path, col_types = cols(.default = col_character()), quote = "", progress = FALSE) |>
    rename_with(~ str_remove(.x, "^#")) |>
    select(all_of(col_names)) |>
    mutate(
      across(c(observed_gene_count, background_gene_count), as.integer),
      across(c(strength, signal, false_discovery_rate), as.numeric)
    )
}

complete_files <- filter(files, !is_imm)
imm_files <- filter(files, is_imm)

complete_results <- complete_files |>
  mutate(data = map(path, read_string_export)) |>
  select(stem, group, species_code, set_name, merge_similarity, data) |>
  tidyr::unnest(data)

immune_terms <- imm_files |>
  mutate(data = map(path, read_string_export)) |>
  select(stem, data) |>
  tidyr::unnest(data) |>
  distinct(stem, term_ID) |>
  mutate(is_immune = "yes")

# The immune subsets must be contained in their complete file
orphans <- anti_join(immune_terms, complete_results, by = c("stem", "term_ID"))
if (nrow(orphans) > 0) {
  warning(nrow(orphans), " immune term(s) are not in the complete results:")
  print(orphans)
}
orphan_stems <- setdiff(imm_files$stem, complete_files$stem)
if (length(orphan_stems) > 0) {
  warning("Immune subset(s) without a complete file: ", paste(orphan_stems, collapse = ", "))
}

# ==== ADD THE EXTRA COLUMNS ====
all_results <- complete_results |>
  # is_immune: "yes" if the term is in the immune subset of that same file
  left_join(immune_terms, by = c("stem", "term_ID")) |>
  mutate(
    is_immune = coalesce(is_immune, "no"),
    # Harmonise the dataset names with the previous analysis
    dataset = recode(dataset, !!!dataset_names)
  ) |>
  # Species metadata
  left_join(species_info, by = "species_code") |>
  # Group metadata
  left_join(group_info, by = "group") |>
  mutate(
    # Immune terms that do not come from a domain/keyword database
    is_immune_non_domain = if_else(
      is_immune == "yes" & !(dataset %in% domain_datasets), "yes", "no"
    ),
    export_status = "exported",
    export_note = NA_character_,
    enrichment_method = "stringdb",
    protein_db = string_version,
    mirna = if_else(group %in% per_mirna_groups, paste0(species_code, "-", set_name), NA_character_)
  )

# ==== SPLIT BY SPECIES AND BY TYPE OF ANALYSIS ====
common_cols_tail <- c(
  "term_ID", "term_description", "observed_gene_count", "background_gene_count",
  "strength", "signal", "false_discovery_rate",
  "matching_proteins_id_network", "matching_proteins_labels_network",
  "dataset", "is_immune", "is_immune_non_domain",
  "enrichment_method", "protein_db", "taxon_id", "assembly_name", "stringdb_id",
  "merge_similarity"
)

# Per miRNA
per_mirna_cols <- c(
  "species", "mirna", "mirna_regulation", "common_both_species",
  "group", "group_definition", "export_status", "export_note", common_cols_tail
)
aae_per_mirna_stringdb <- all_results |>
  filter(group %in% per_mirna_groups, species_code == "aae") |>
  select(all_of(per_mirna_cols))
aal_per_mirna_stringdb <- all_results |>
  filter(group %in% per_mirna_groups, species_code == "aal") |>
  select(all_of(per_mirna_cols))

# All (pooled targets)
all_cols <- c(
  "species", "mirna_regulation", "common_both_species",
  "group", "group_definition", "export_status", "export_note", common_cols_tail
)
aae_all_stringdb <- all_results |>
  filter(!group %in% per_mirna_groups, species_code == "aae") |>
  select(all_of(all_cols))
aal_all_stringdb <- all_results |>
  filter(!group %in% per_mirna_groups, species_code == "aal") |>
  select(all_of(all_cols))

# ==== FUSE DATA ====
per_mirna_stringdb <- bind_rows(aae_per_mirna_stringdb, aal_per_mirna_stringdb)
all_stringdb <- bind_rows(aae_all_stringdb, aal_all_stringdb)

# ==== VERIFY INTEGRITY OF DATA ====
cat("\nRows: per-mirna =", nrow(per_mirna_stringdb), "| all =", nrow(all_stringdb), "\n")
stopifnot(nrow(per_mirna_stringdb) + nrow(all_stringdb) == nrow(complete_results))

cat("\nDataset levels (per-mirna):\n")
print(sort(unique(per_mirna_stringdb$dataset)))
cat("\nDataset levels (all):\n")
print(sort(unique(all_stringdb$dataset)))

cat("\nRows per group, species and immune flag (per-mirna):\n")
print(count(per_mirna_stringdb, group, species, is_immune))
cat("\nRows per group, species and immune flag (all):\n")
print(count(all_stringdb, group, species, is_immune))

# Every immune term of the subsets should be flagged in the final tables
n_flagged <- sum(per_mirna_stringdb$is_immune == "yes") + sum(all_stringdb$is_immune == "yes")
cat("\nImmune rows flagged:", n_flagged, "| immune terms in the subsets:", nrow(immune_terms), "\n")
stopifnot(n_flagged == nrow(immune_terms) - nrow(orphans))

# No duplicated term inside the same group/species/miRNA
stopifnot(!anyDuplicated(per_mirna_stringdb[, c("species", "mirna", "group", "term_ID")]))
stopifnot(!anyDuplicated(all_stringdb[, c("species", "group", "term_ID")]))

# ==== ADD PLACEHOLDER ROWS FOR POOLED GROUPS WITHOUT AN EXPORT ====
# Some pooled groups/species have no STRING export (for example G4a in both
# species). They get one row with export_status = "no export" so a reader can
# see that the group was considered and where it went. Term columns are NA.
# Only terms with FDR <= 0.01 were exported, so a group without a file had no
# significant enrichment (or, for G4a in aae, no miRNAs at all).
no_export_notes <- tribble(
  ~group, ~species_code, ~export_note,
  "G4a",  "aae",         "No common up-regulated miRNAs in aae (all five common miRNAs are down-regulated)",
  "G4a",  "aal",         "No significant enrichment (FDR <= 0.01), so no export",
  "G4",   "aal",         "No significant enrichment (FDR <= 0.01), so no export",
  "G4b",  "aal",         "No significant enrichment (FDR <= 0.01), so no export"
)

pooled_groups <- setdiff(group_info$group, per_mirna_groups)
expected_pooled <- tidyr::crossing(group = pooled_groups, species_code = species_info$species_code)
found_pooled <- distinct(all_results, group, species_code)
missing_pooled <- anti_join(expected_pooled, found_pooled, by = c("group", "species_code"))

# Every missing combination must have a note, so nothing is silently skipped
undocumented <- anti_join(missing_pooled, no_export_notes, by = c("group", "species_code"))
if (nrow(undocumented) > 0) {
  warning("Pooled group(s) without an export and without a note:")
  print(undocumented)
}

placeholder_rows <- missing_pooled |>
  left_join(no_export_notes, by = c("group", "species_code")) |>
  mutate(export_note = coalesce(export_note, "No STRING export file for this group")) |>
  left_join(species_info, by = "species_code") |>
  left_join(group_info, by = "group") |>
  mutate(
    export_status = "no export",
    enrichment_method = "stringdb",
    protein_db = string_version
  ) |>
  select(any_of(names(all_stringdb)))

cat("\nPlaceholder rows added (pooled groups without an export):\n")
print(placeholder_rows |> select(species, group, export_note))

all_stringdb <- bind_rows(all_stringdb, placeholder_rows) |>
  arrange(species, group)

# ==== SAVE RESULTS TO CSV ====
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(per_mirna_stringdb, file.path(output_dir, "per-mirna-stringdb.csv"))
write_csv(all_stringdb, file.path(output_dir, "all-stringdb.csv"))
