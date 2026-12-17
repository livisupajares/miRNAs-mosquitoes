# ~~~~ miRNA / enrichment network for Cytoscape (immune) ~~~~~
# Makes the input tables for Cytoscape, in the format of this article:
# https://medium.com/@snippetsbio/how-to-use-cytoscape-for-making-interaction-networks-6-simple-steps-176a1e147020
# Two files per network:
#   *_matching.csv : one row per arrow (protein <-> enriched term, and protein <-> miRNA in per-miRNA networks)
#   *_names.csv    : one row per node (name, type)
#
# Input: the immune tables (prot_final_exp_ann_all_immune.csv and prot_final_exp_ann_per_mirna_immune.csv),
# which already have is_immune and is_immune_non_domain == yes.
# Which groups are used: the ones of the sub-tab "Significant immune enrichments" of the STRINGdb parameters doc
# (G2, G3 and G4 of aae, G2 and G3 of aal, and the per-miRNA networks of aal), taken from the tables (see IMMUNE GROUPS).
# G1 is not used because the same enrichments appear in G2 and G3 (note this in the manuscript).
# "immune" here includes immune-adjacent terms and possible / putative retrotransposon and mobile-element terms
# (possible regulation of viral RNA). Mention it in the manuscript.
# aal-miR-193-5p is not used (it is not in the immune table).
#
# Node name = protein_name. If a protein_name repeats inside the same enriched term, only the first row is kept.

# ==== LIBRARIES ====
library(dplyr)
library(purrr)
library(readr)
library(stringr)
library(tidyr)
library(tidylog, warn.conflicts = FALSE)

# ==== PATHS ====
path_final <- "results/03-enrichment/06-tidying-results/02-final-enrichment/02-prot-final-exp-ann"
path_out <- "results/04-target-networks/"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ==== IMPORT DATA ====
cols_needed <- c(
  "species", "mirna", "mirna_regulation", "common_both_species", "group",
  "term_ID", "term_description", "uniprot_id", "protein_name",
  "matching_proteins_labels_network", "preferred_name_eggnog",
  "gene_name_or_symbol_vb", "uniprot_status"
)

# all (pooled targets), immune
final_ann_all <- read_csv(
  file.path(path_final, "prot_final_exp_ann_all_immune.csv"),
  col_select = any_of(cols_needed), col_types = cols(.default = "c"), na = c("NA", "")
)

# per-miRNA, immune
final_ann_per_mirna <- read_csv(
  file.path(path_final, "prot_final_exp_ann_per_mirna_immune.csv"),
  col_select = any_of(cols_needed), col_types = cols(.default = "c"), na = c("NA", "")
)

# ==== IMMUNE GROUPS ====
# Everything comes from the immune tables. Groups used (as in the sub-tab "Significant immune enrichments"
# of the STRINGdb parameters doc): all groups except
#   - G1: the same enrichments appear in G2 and G3 (up / down), so G2 and G3 are used (note this in the manuscript)
#   - G4b: it is the same set as G4 (checked below)
# direction (file names) = mirna_regulation of the table; common (file names) = common_both_species of the table
# (yes -> "common", no -> "not-common", NA -> no label: pooled groups such as G2 and G3)

# Check: G4 and G4b of aae have the same enriched terms and proteins
g4_set <- function(df, g) {
  df %>%
    filter(group == g) %>%
    distinct(species, term_ID, uniprot_id) %>%
    arrange(species, term_ID, uniprot_id)
}
stopifnot(
  nrow(g4_set(final_ann_all, "G4")) > 0,
  identical(g4_set(final_ann_all, "G4"), g4_set(final_ann_all, "G4b"))
)

immune_all <- final_ann_all %>%
  filter(!group %in% c("G1", "G4b")) %>%
  mutate(
    direction = mirna_regulation,
    common = recode(common_both_species, "yes" = "common", "no" = "not-common")
  ) %>%
  # G4 is labelled "both" (up + down pooled) in the table, but it is changed to "down" here:
  # at FDR <= 0.01 (the STRING export cutoff) only aae has enrichments for the common miRNAs
  # (aal G4, G4a and G4b have no significant enrichment, so no export), and all the common miRNAs of aae
  # are down-regulated, so G4 is exactly the same as G4b.
  mutate(direction = if_else(group == "G4", "down", direction))

immune_per_mirna <- final_ann_per_mirna %>%
  mutate(
    direction = mirna_regulation,
    common = recode(common_both_species, "yes" = "common", "no" = "not-common")
  )

# ==== WEAK ENRICHMENTS (kept for the supplementary figures) ====
# NOTE: aal-miR-998 (GO:0002775, Antimicrobial peptide production) and aal-miR-970-3p
# (CL:7185, Attenuation phase, and Cdc37) pass FDR <= 0.01 but are weak: each rests on very few nodes
# that are near-identical gene copies in the Ae. albopictus annotation (>98% amino-acid identity):
#   - aal-miR-998: 2 STRING proteins (RP20_CCG011501, RP20_CCG015621), both named AKAP10, 99.1% identical;
#     the term has only 3 genes in the aal background, so 2 hits are "significant" by chance.
#   - aal-miR-970-3p: 3 STRING proteins but only 2 independent genes: RP20_CCG003480 is two HSP90 copies
#     joined end to end (1375 aa) and RP20_CCG025714 is 99.7% identical to one of them; plus PPP5C.
# They are low-confidence (supplementary figure / table only, not used to support conclusions).
# So they are NOT collapsed by the repeated-node rule below: both nodes are kept, and the STRINGdb
# name (RP20_*, matching_proteins_labels_network) is added in parentheses next to protein_name,
# e.g. "AKAP10 (RP20_CCG011501)". This is done ONLY for these two miRNAs (each has a single term).
weak_mirnas <- c("aal-miR-998", "aal-miR-970-3p")

stopifnot(
  all(weak_mirnas %in% immune_per_mirna$mirna),
  !anyNA(immune_per_mirna$matching_proteins_labels_network[immune_per_mirna$mirna %in% weak_mirnas])
)

immune_per_mirna <- immune_per_mirna %>%
  mutate(protein_name = if_else(
    mirna %in% weak_mirnas,
    paste0(protein_name, " (", matching_proteins_labels_network, ")"),
    protein_name
  ))

# ==== REMOVE REPEATED NODES ====
# Same protein_name in the same enriched term (and the same network): keep the first one only.
# Only the protein_name column is compared. The removed rows are saved in dropped_repeated_nodes_immune.csv
# NOTE: the two weak miRNAs above (aal-miR-998, aal-miR-970-3p) are not dropped for the supplementary
# figures: their protein_name now carries the STRINGdb name, so their two near-identical copies stay as
# two nodes (e.g. "HSP90AB1 (RP20_CCG003480)" and "HSP90AB1 (RP20_CCG025714)").
flag_repeated <- function(df, keys) {
  df %>%
    group_by(across(all_of(keys))) %>%
    mutate(
      kept_uniprot_id = dplyr::first(uniprot_id),
      dropped = row_number() > 1
    ) %>%
    ungroup()
}

immune_all <- flag_repeated(immune_all, c("species", "group", "term_ID", "protein_name"))
immune_per_mirna <- flag_repeated(immune_per_mirna, c("mirna", "group", "term_ID", "protein_name"))

dropped_nodes <- bind_rows(immune_all, immune_per_mirna) %>%
  filter(dropped) %>%
  select(
    species, group, mirna, direction, common, term_ID, term_description,
    protein_name,
    uniprot_id_dropped = uniprot_id, uniprot_id_kept = kept_uniprot_id,
    matching_proteins_labels_network, preferred_name_eggnog, gene_name_or_symbol_vb, uniprot_status
  )
write_csv(dropped_nodes, file.path(path_out, "dropped_repeated_nodes_immune.csv"))

# ==== STATISTICS: rows before and after removing repeated nodes ====
# One row per enriched term in each group (and per miRNA in the per-miRNA networks):
# n_before = rows of the term in the immune table, n_dropped = repeated protein_name removed, n_after = rows kept
stats_dropped <- bind_rows(immune_all, immune_per_mirna) %>%
  group_by(species, group, mirna, direction, common, term_ID, term_description) %>%
  summarise(
    n_before = n(),
    n_dropped = sum(dropped),
    n_after = n_before - n_dropped,
    .groups = "drop"
  ) %>%
  arrange(species, group, mirna, term_ID)
write_csv(stats_dropped, file.path(path_out, "statistics_dropped_nodes_immune.csv"))

immune_all <- immune_all %>%
  filter(!dropped) %>%
  select(-dropped, -kept_uniprot_id)
immune_per_mirna <- immune_per_mirna %>%
  filter(!dropped) %>%
  select(-dropped, -kept_uniprot_id)

# ==== FUNCTIONS ====
# Clean enriched terms: remove "Mixed, incl.", commas and parentheses, extra spaces
clean_term <- function(x) {
  x %>%
    str_replace("^Mixed,\\s*incl\\.?\\s*", "") %>%
    str_remove_all("[(),]") %>%
    str_squish()
}

# matching file: all (protein <-> enriched term)
make_matching_all <- function(df) {
  df %>%
    transmute(
      protein_name,
      enriched_term = clean_term(term_description)
    ) %>%
    filter(!is.na(enriched_term) & enriched_term != "") %>%
    distinct()
}

# matching file: per-miRNA (protein <-> miRNA, and protein <-> enriched term)
make_matching_per_mirna <- function(df) {
  df %>%
    pivot_longer(
      cols = c(mirna, term_description),
      names_to = "source",
      values_to = "mirna/enriched_term"
    ) %>%
    select(protein_name, `mirna/enriched_term`) %>%
    filter(!is.na(`mirna/enriched_term`) & `mirna/enriched_term` != "") %>%
    mutate(`mirna/enriched_term` = if_else(
      str_detect(`mirna/enriched_term`, "\\s"), # has space -> enriched term
      clean_term(`mirna/enriched_term`),
      `mirna/enriched_term` # miRNA unchanged
    )) %>%
    distinct()
}

# name file: one row per node (name, type)
make_names <- function(matching) {
  matching %>%
    pivot_longer(
      cols = everything(),
      names_to = "original_col",
      values_to = "name"
    ) %>%
    mutate(type = case_when(
      original_col == "protein_name" ~ "protein",
      str_detect(name, regex("^[a-z]{3}-mir", ignore_case = TRUE)) ~ "miRNA",
      TRUE ~ "enriched term"
    )) %>%
    distinct(name, type)
}

# file name: species_group[_mirna]_direction[_common]_immune_<type>.csv
make_file_name <- function(species, group, mirna = NA, direction, common = NA, type) {
  sp <- if_else(species == "Aedes aegypti", "aae", "aal")
  parts <- c(
    sp, tolower(group),
    if (!is.na(mirna)) str_remove(mirna, "^[a-z]{3}-"),
    direction,
    if (!is.na(common)) common,
    "immune", type
  )
  paste0(paste(parts, collapse = "_"), ".csv")
}

save_network <- function(matching, species, group, mirna = NA, direction, common = NA) {
  nodes <- make_names(matching)
  write_csv(matching, file.path(path_out, make_file_name(species, group, mirna, direction, common, "matching")))
  write_csv(nodes, file.path(path_out, make_file_name(species, group, mirna, direction, common, "names")))
}

# ==== SAVE FILES: ALL ====
immune_all %>%
  group_by(species, group, direction, common) %>%
  group_walk(~ save_network(
    make_matching_all(.x),
    species = .y$species, group = .y$group, direction = .y$direction, common = .y$common
  ))

# ==== SAVE FILES: PER-MIRNA (one network per miRNA) ====
immune_per_mirna %>%
  group_by(species, group, mirna, direction, common) %>%
  group_walk(~ save_network(
    make_matching_per_mirna(mutate(.x, mirna = .y$mirna)),
    species = .y$species, group = .y$group, mirna = .y$mirna,
    direction = .y$direction, common = .y$common
  ))
