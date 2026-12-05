# ~~~~~ SAVE UNIPROT/UNIPARC IDS TO TXT FILES: Aedes albopictus ~~~~~ #
# Saves the ids of the targets of Aedes albopictus as .txt files, one id per line, with
# no commas or punctuation. They are the input of 01-fetch-sequences-stringdb/
# 01-fetch-uniprot-prot-seq.py, which downloads the sequences for STRING.
#
# The ids come from the unique-ids tables of 00-aal-add-target-names.R (one row per unique
# UniProt/UniParc id, the best site of each id).
#
# miRNA DENV-2 groups (one directory each, because the Python script reads the
# .txt files of ONE directory at a time). Directories are inside
# results/02-enrichment/01-raw-input-output/input/ :
#   i)    all/                                 all targets, up- or down-regulated miRNAs
#                                              uniprot-aal-miranda-all.txt
#   ii)   up/                                  targets of up-regulated miRNAs
#                                              uniprot-aal-miranda-up.txt
#   iii)  down/                                targets of down-regulated miRNAs
#                                              uniprot-aal-miranda-down.txt
#   iv)   common/                              targets of the common miRNAs (top 5,
#                                              identical seed)
#                                              uniprot-aal-miranda-common.txt
#   v)    common-up/                           targets of the common miRNAs that are
#                                              up-regulated in aal
#                                              uniprot-aal-miranda-common-up.txt
#         common-down/                         targets of the common miRNAs that are
#                                              down-regulated in aal
#                                              uniprot-aal-miranda-common-down.txt
#                                              (a species with no common miRNA of a
#                                              regulation has no file there)
#   vi)   per-mirna/aal-common-up-per-mirna/    one file per up-regulated common miRNA
#         per-mirna/aal-common-down-per-mirna/  one file per down-regulated common miRNA
#   vii)  per-mirna/aal-up-per-mirna/           one file per up-regulated miRNA that is
#                                              not common
#         per-mirna/aal-down-per-mirna/         one file per down-regulated miRNA that
#                                              is not common
#                                              <miRNA>-uniprot-aal-miranda.txt
# Both species share the directories of i) to v) (all/ has the aae and the aal
# file). The manifest (aal-ids-manifest.csv) lists every file with its group,
# regulation and miRNA, and aal-ids-summary.csv has the number of files and ids
# of each group.
#
# 01-fetch-uniprot-prot-seq.py reads these directories; the sequences of the
# groups of v) and vi) can also be built from the FASTA files of the up and down
# folders with 04-split-common-fasta-by-regulation.py (no new download).
#
# Run from the repository root.

# ===== Load libraries & files =====
library("dplyr")

# ===== Parameters ===== #
species <- "aal"
# Output of 00-aal-add-target-names.R
targets_dir <- "results/01-target-prediction/02-add-target-names/aal"
# Input of the enrichment analysis
input_dir <- "results/02-enrichment/01-raw-input-output/input"
per_mirna_dir <- file.path(input_dir, "per-mirna")
groups <- c("up", "down", "common")

# ===== Functions ===== #
# Reads the ids of one unique-ids table and checks them
read_ids <- function(path) {
  stopifnot(file.exists(path))
  df <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(c("uniprot_id", "id_type") %in% colnames(df)))
  stopifnot(nrow(df) > 0)
  stopifnot(!anyNA(df$uniprot_id))
  # One row per id
  stopifnot(!anyDuplicated(df$uniprot_id))
  # Only capital letters and digits: no commas, spaces or other punctuation
  stopifnot(all(grepl("^[A-Z0-9]+$", df$uniprot_id)))
  df[, c("uniprot_id", "id_type")]
}

# Writes one id per line and returns the manifest row of the file
save_ids <- function(tbl, file, group, mirna, regulation, is_common) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  writeLines(tbl$uniprot_id, con = file)
  data.frame(
    species = species,
    group = group,
    microRNA = mirna,
    regulation = regulation,
    is_common = is_common,
    n_ids = nrow(tbl),
    n_uniprot = sum(tbl$id_type == "uniprot"),
    n_uniparc = sum(tbl$id_type == "uniparc"),
    file = file,
    stringsAsFactors = FALSE
  )
}

manifest <- list()

# ===== GROUP FILES: up, down and common ===== #
summary_groups <- read.csv(file.path(targets_dir, paste0(species, "-uniprot-summary-groups.csv")))
group_tables <- list()

for (group in groups) {
  tbl <- read_ids(file.path(targets_dir, paste0(species, "-", group, "-unique-ids.csv")))
  # The number of ids must agree with the statistics of the previous script
  n_expected <- summary_groups$n_unique_ids[summary_groups$group == group]
  stopifnot(length(n_expected) == 1, nrow(tbl) == n_expected)

  file <- file.path(input_dir, group, paste0("uniprot-", species, "-miranda-", group, ".txt"))
  manifest[[length(manifest) + 1]] <- save_ids(tbl, file, group, "ALL", group, NA)
  group_tables[[group]] <- tbl
}

# ===== ALL TARGETS: up- or down-regulated miRNAs ===== #
# An id can be a target of an up- and of a down-regulated miRNA, so it is
# counted once
tbl_all <- dplyr::distinct(dplyr::bind_rows(group_tables$up, group_tables$down))
stopifnot(!anyDuplicated(tbl_all$uniprot_id))
file_all <- file.path(input_dir, "all", paste0("uniprot-", species, "-miranda-all.txt"))
manifest[[length(manifest) + 1]] <- save_ids(tbl_all, file_all, "all", "ALL", "up+down", NA)
n_up_down_shared <- length(intersect(group_tables$up$uniprot_id, group_tables$down$uniprot_id))

# ===== PER-miRNA FILES: up and down folders ===== #
# Up- and down-regulated miRNAs in separate directories, without the common miRNAs
summary_mirna <- read.csv(file.path(targets_dir, paste0(species, "-uniprot-summary-by-mirna.csv")))
common_files <- list.files(
  file.path(targets_dir, "individual-mirnas", "common", "unique-ids"),
  pattern = "\\.csv$"
)
common_mirnas <- sub("\\.csv$", "", common_files)

mirna_tables <- list()
mirna_regulation <- c()

for (group in c("up", "down")) {
  files <- list.files(
    file.path(targets_dir, "individual-mirnas", group, "unique-ids"),
    pattern = "\\.csv$", full.names = TRUE
  )
  stopifnot(length(files) > 0)
  for (path in files) {
    mirna <- sub("\\.csv$", "", basename(path))
    # A miRNA cannot be up- and down-regulated
    stopifnot(!(mirna %in% names(mirna_tables)))
    tbl <- read_ids(path)
    n_expected <- summary_mirna$n_unique_ids[summary_mirna$group == group & summary_mirna$microRNA == mirna]
    stopifnot(length(n_expected) == 1, nrow(tbl) == n_expected)

    # The common miRNAs are saved only in the common-up / common-down per-miRNA
    # folders (next section), so they are not repeated in the up / down folders
    if (!(mirna %in% common_mirnas)) {
      file <- file.path(
        per_mirna_dir, paste0(species, "-", group, "-per-mirna"),
        paste0(mirna, "-uniprot-", species, "-miranda.txt")
      )
      manifest[[length(manifest) + 1]] <- save_ids(
        tbl, file, paste0("per-mirna-", group), mirna, group, FALSE
      )
    }
    mirna_tables[[mirna]] <- tbl
    mirna_regulation[mirna] <- group
  }
}

# ===== PER-miRNA FILES: common miRNAs, divided by regulation ===== #
# One file per common miRNA (top 5, identical seed), in the folder of its
# regulation (common-up or common-down). These miRNAs are not saved again in the
# up or down per-miRNA folders (their ids are checked against the up / down
# tables). The ids of the common miRNAs of one regulation are also saved
# together as one pooled file per regulation
ids_common <- c()
common_tables <- list(up = list(), down = list())
for (mirna in common_mirnas) {
  stopifnot(mirna %in% names(mirna_tables))
  tbl_common <- read_ids(file.path(targets_dir, "individual-mirnas", "common", "unique-ids", paste0(mirna, ".csv")))
  stopifnot(setequal(tbl_common$uniprot_id, mirna_tables[[mirna]]$uniprot_id))
  ids_common <- union(ids_common, tbl_common$uniprot_id)
  regulation <- mirna_regulation[[mirna]]
  common_tables[[regulation]][[mirna]] <- tbl_common

  file <- file.path(
    per_mirna_dir, paste0(species, "-common-", regulation, "-per-mirna"),
    paste0(mirna, "-uniprot-", species, "-miranda.txt")
  )
  manifest[[length(manifest) + 1]] <- save_ids(
    tbl_common, file, paste0("per-mirna-common-", regulation), mirna, regulation, TRUE
  )
}

# ===== POOLED FILES: common miRNAs, up- and down-regulated ===== #
# All the targets of the common miRNAs of one regulation, each id once
ids_common_group <- list()
for (regulation in c("up", "down")) {
  group <- paste0("common-", regulation)
  tbls <- common_tables[[regulation]]
  if (length(tbls) == 0) {
    message("No common miRNA is ", regulation, "-regulated in ", species, ": no ", group, " file")
    ids_common_group[[regulation]] <- character(0)
    next
  }
  tbl_group <- dplyr::distinct(dplyr::bind_rows(tbls))
  stopifnot(!anyDuplicated(tbl_group$uniprot_id))
  file <- file.path(input_dir, group, paste0("uniprot-", species, "-miranda-", group, ".txt"))
  manifest[[length(manifest) + 1]] <- save_ids(tbl_group, file, group, "ALL", regulation, NA)
  ids_common_group[[regulation]] <- tbl_group$uniprot_id
}
# Ids that are targets of common miRNAs of both regulations
n_common_up_down_shared <- length(intersect(ids_common_group$up, ids_common_group$down))

# ===== CHECKS ===== #
# The per-miRNA tables of a regulation (common miRNAs included) have the ids of its group file
for (group in c("up", "down")) {
  ids_mirnas <- unique(unlist(lapply(mirna_tables[mirna_regulation == group], function(t) t$uniprot_id)))
  stopifnot(setequal(ids_mirnas, group_tables[[group]]$uniprot_id))
}
# All per-miRNA files together have the ids of the all file
stopifnot(setequal(unique(unlist(lapply(mirna_tables, function(t) t$uniprot_id))), tbl_all$uniprot_id))
# The common miRNAs together have the ids of the common group file
stopifnot(setequal(ids_common, group_tables$common$uniprot_id))
# The common-up and common-down files together have the ids of the common group file
stopifnot(setequal(union(ids_common_group$up, ids_common_group$down), group_tables$common$uniprot_id))

manifest <- dplyr::bind_rows(manifest)

# Old files in the output directories would also be read by the Python script
for (dir in unique(dirname(manifest$file))) {
  written <- basename(manifest$file[dirname(manifest$file) == dir])
  old_files <- setdiff(list.files(dir, pattern = "\\.txt$"), written)
  # Files of the other species in a shared directory are expected
  old_files <- old_files[grepl(paste0("(^|-)", species, "-"), old_files)]
  if (length(old_files) > 0) {
    warning("Old txt files in ", dir, ": ", paste(old_files, collapse = ", "))
  }
}
# Directories of the previous version of the pipeline are not updated
old_dirs <- file.path(input_dir, paste0(species, c("-common-all", "-common-per-mirna")))
old_dirs <- c(old_dirs, file.path(per_mirna_dir, paste0(species, "-miranda-per-mirna")))
# per-miRNA common files used to be in one folder, now they are divided by regulation
old_dirs <- c(old_dirs, file.path(per_mirna_dir, paste0(species, "-common-per-mirna")))
for (dir in old_dirs[dir.exists(old_dirs)]) {
  message("Old directory, not updated by this script: ", dir)
}

# ===== MANIFEST ===== #
write.csv(manifest, file.path(input_dir, paste0(species, "-ids-manifest.csv")), row.names = FALSE)

# ==== DATA SUMMARY ====
# Files written per group and ids per group file. The per-miRNA groups have
# one file per miRNA, so only their number of files is reported (ids of
# different files overlap and cannot be added)
summary_ids <- dplyr::left_join(
  dplyr::count(manifest, group, name = "n_files"),
  manifest[!grepl("^per-mirna", manifest$group), c("group", "n_ids", "n_uniprot", "n_uniparc")],
  by = "group"
)
# A group without a file (no common miRNA of that regulation) is reported with 0
no_file <- setdiff(
  c("common-up", "common-down", "per-mirna-common-up", "per-mirna-common-down"),
  summary_ids$group
)
if (length(no_file) > 0) {
  summary_ids <- dplyr::bind_rows(
    summary_ids,
    data.frame(
      group = no_file, n_files = 0L,
      n_ids = ifelse(grepl("^per-mirna", no_file), NA, 0L),
      n_uniprot = ifelse(grepl("^per-mirna", no_file), NA, 0L),
      n_uniparc = ifelse(grepl("^per-mirna", no_file), NA, 0L)
    )
  )
}
# Groups in the order of the analysis
group_order <- c(
  "all", "up", "down", "common", "common-up", "common-down",
  "per-mirna-up", "per-mirna-down", "per-mirna-common-up", "per-mirna-common-down"
)
summary_ids <- summary_ids[order(match(summary_ids$group, group_order)), ]
# Ids that are targets of both up- and down-regulated miRNAs, and of the common
# miRNAs of both regulations
summary_ids <- dplyr::bind_rows(
  summary_ids,
  data.frame(
    group = c("shared-up-and-down", "shared-common-up-and-down"),
    n_files = NA_integer_,
    n_ids = c(n_up_down_shared, n_common_up_down_shared)
  )
)
summary_ids <- dplyr::bind_cols(species = species, summary_ids)
print(summary_ids)

# Saved for future reference
write.csv(summary_ids, file.path(input_dir, paste0(species, "-ids-summary.csv")), row.names = FALSE)
