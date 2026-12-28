# ~~~~ CYTOSCAPE PPI IMPORT ~~~~~
# This script prepares the STRINGDB export data of the networks (G1-G7) and formats it for Cytoscape by adding the mapped protein names of the nodes for better visualization.
# NOTE (don't remove it or else 👹): download mapping file from stringdb, and copy and paste stringid into cytoscape to import it just like the old import to cytoscape button with the stringApp (according to the String IT support, I swear I'm so tired). In this case, since we will keep the stringid for the filtered nodes, we will copy and paste into cytoscape stringApp
# For every   network folder (results/06-ppi-network/g1_* to g7_*) the script takes the node list exported by STRINGDB (string_coordinates_<N>_nodes.tsv) and adds the following columns:
# - string_id: STRINGDB identifier (taxonID.uniprotID)
# - original_id: node name exported by STRINGDB (preferred name)
# - uniprot_id: uniprot ID (string_id without the taxon ID)
# - protein_name: eggnog mapper name, taken from the final annotation tables (02-prot-final-exp-ann).
#   If a node has no name in those tables, the uniprot ID is used as name (fallback).
#
# The tables are saved as tab-separated files without quotes (.tsv) because Cytoscape keeps the quote characters of CSV files and then matches 0 nodes. The node table is saved in the output folder of each network and is imported as a node table in cytoscape after importing the network (see the guide for the cytoscape steps).
# A second table has the same columns but only one node per protein name. When several stringIds share a protein name, the kept stringId is chosen by:
# - <network>_node_table_dedup_bitscore.tsv: the highest bitscore in string_mapping.tsv (ties: first stringId in alphabetical order)
# The older networks (2025: aae-all, aae-common-all, aae-mir-2945-3p, aal-all and the v2legacy folders) are not processed.

# ==== IMPORT LIBRARIES ====
library(dplyr)
library(tidyr)
library(stringr)
library(tidylog, warn.conflicts = FALSE)

# ==== SETTINGS ====
path_ppi <- file.path("results", "06-ppi-network")
path_ann <- file.path(
  "results", "03-enrichment", "06-tidying-results",
  "02-final-enrichment", "02-prot-final-exp-ann"
)

# ==== IMPORT PROTEIN NAMES ====
## protein names + uniprot ids
## Both tables have both species. Only the columns that are needed are read because the files are big.
read_names <- function(file) {
  header <- names(read.csv(file, nrows = 1, check.names = FALSE))
  keep <- c("species", "uniprot_id", "protein_name")
  col_classes <- ifelse(header %in% keep, "character", "NULL")
  read.csv(file, colClasses = col_classes, check.names = FALSE)
}

prot_names_all <- read_names(file.path(path_ann, "prot_final_exp_ann_all.csv"))
prot_names_per_mirna <- read_names(file.path(path_ann, "prot_final_exp_ann_per_mirna.csv"))

# The annotation tables have one row per enriched term and protein, so they are reduced to one row per protein and species.
# The all and per-miRNA tables are combined because the networks G5b-G7 are per-miRNA networks and G1-G4 are not.
prot_names <- bind_rows(prot_names_all, prot_names_per_mirna) %>%
  distinct(species, uniprot_id, protein_name) %>%
  filter(!is.na(protein_name))

# Every protein must have one protein name per species, otherwise the join below would duplicate nodes.
stopifnot(!any(duplicated(prot_names[, c("species", "uniprot_id")])))

# ==== MATCH NAMES TO THE NODES OF EVERY NETWORK ====
# Networks: folders that start with g1 to g7 (the folder name has the species: aae or aal)
network_dirs <- list.dirs(path_ppi, recursive = FALSE, full.names = TRUE)
network_dirs <- network_dirs[str_detect(basename(network_dirs), "^g[1-7]")]

node_tables <- list()
node_tables_dedup_bitscore <- list()

for (dir in network_dirs) {
  network <- basename(dir)
  species <- if (str_detect(network, "_aae-")) {
    "Aedes aegypti"
  } else if (str_detect(network, "_aal-")) {
    "Aedes albopictus"
  } else {
    stop("Species not found in the folder name: ", network)
  }

  # Node list exported by STRINGDB
  node_file <- list.files(dir, pattern = "^string_coordinates_.*_nodes\\.tsv$", full.names = TRUE)
  stopifnot(length(node_file) == 1)
  nodes <- read.delim(node_file, check.names = FALSE, quote = "")

  node_table <- nodes %>%
    select(string_id = identifier, original_id = `#node`) %>%
    mutate(uniprot_id = str_remove(string_id, "^[0-9]+\\.")) %>%
    left_join(
      prot_names %>% filter(species == !!species) %>% select(uniprot_id, protein_name),
      by = "uniprot_id"
    ) %>%
    # Nodes without a name in the annotation tables get the uniprot ID as name
    mutate(
      name_source = if_else(is.na(protein_name), "uniprot_id", "annotation"),
      protein_name = if_else(is.na(protein_name), uniprot_id, protein_name)
    ) %>%
    select(string_id, original_id, uniprot_id, protein_name, name_source) %>%
    arrange(string_id)

  # Each STRINGDB node must appear once
  stopifnot(!any(duplicated(node_table$string_id)))
  stopifnot(nrow(node_table) == nrow(nodes))

  # ==== REMOVE NODES WITH THE SAME PROTEIN NAME ====
  # Several stringIds can have the same protein name (eggnog mapper). Only one stringId is kept per protein name:
  # the one with the highest bitscore in the STRINGDB mapping file (string_mapping.tsv).
  # A stringId can have several queries in that file, so its best (highest) bitscore is used.
  # Ties are solved by keeping the first stringId in alphabetical order.
  mapping_file <- list.files(dir, pattern = "^string_mapping\\.tsv$", full.names = TRUE)
  stopifnot(length(mapping_file) == 1)
  mapping <- read.delim(mapping_file, check.names = FALSE, quote = "")

  best_bitscore <- mapping %>%
    group_by(string_id = stringId) %>%
    summarise(best_bitscore = max(bitscore), .groups = "drop")

  # Every node must have a bitscore
  stopifnot(all(node_table$string_id %in% best_bitscore$string_id))

  node_table_dedup_bitscore <- node_table %>%
    left_join(best_bitscore, by = "string_id") %>%
    arrange(protein_name, desc(best_bitscore), string_id) %>%
    distinct(protein_name, .keep_all = TRUE) %>%
    select(string_id, original_id, uniprot_id, protein_name, name_source) %>%
    arrange(string_id)

  # Each protein name and each STRINGDB node must appear once
  stopifnot(!any(duplicated(node_table_dedup_bitscore$protein_name)))
  stopifnot(!any(duplicated(node_table_dedup_bitscore$string_id)))

  message(
    network, ": ", nrow(node_table), " nodes, ",
    sum(node_table$name_source == "annotation"), " with annotation name, ",
    sum(node_table$name_source == "uniprot_id"), " named with uniprot ID; ",
    nrow(node_table_dedup_bitscore), " nodes after removing repeated protein names (bitscore)"
  )

  # ==== SAVE FINAL DATA ====
  path_output <- file.path(dir, "output")
  dir.create(path_output, showWarnings = FALSE, recursive = TRUE)
  # Tab-separated without quotes: Cytoscape keeps the quote characters of write.csv() (header and values), so no key would match the node names and 0 rows would be imported.
  # Values must not contain a tab, quote or line break, which would break the unquoted format.
  write_tsv_cytoscape <- function(tab, file) {
    stopifnot(!any(grepl("[\t\"\r\n]", unlist(tab))))
    write.table(tab, file, sep = "\t", quote = FALSE, row.names = FALSE)
  }
  write_tsv_cytoscape(node_table, file.path(path_output, paste0(network, "_node_table.tsv")))
  write_tsv_cytoscape(node_table_dedup_bitscore, file.path(path_output, paste0(network, "_node_table_dedup_bitscore.tsv")))

  node_tables[[network]] <- node_table
  node_tables_dedup_bitscore[[network]] <- node_table_dedup_bitscore
}
