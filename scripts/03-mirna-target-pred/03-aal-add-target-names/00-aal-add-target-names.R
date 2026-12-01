# ~~~~~ ADD TARGET NAMES: Aedes albopictus ~~~~~ #
# Adds UniProt ids to the miRanda targets of Aedes albopictus, using the
# targets that 01-divide-up-down.R already divided:
# - up:     targets of up-regulated miRNAs
# - down:   targets of down-regulated miRNAs
# - common: targets of the miRNAs shared with Aedes aegypti (identical seed)
# Each group is processed as a whole and miRNA by miRNA (using the individual
# files of 01-divide-up-down.R).
#
# VectorBase stores several UniProt ids in one cell (comma separated). They are
# split into one row per id. They all come from the same VectorBase transcript
# id, so the statistics (aal-uniprot-summary.csv) say how many ids come from
# transcripts with more than one id.
#
# Outputs, in results/01-target-prediction/02-add-target-names/aal/:
# - aal-<group>-annotated.csv: every site x id
# - aal-<group>-unique-ids.csv: the best site (highest score, lowest energy) of
#   every unique id. Input of the enrichment analysis
# - individual-mirnas/<group>/{annotated,unique-ids}/<miRNA>.csv
# - aal-uniprot-summary-groups.csv: statistics per group (up, down, common)
# - aal-uniprot-summary-by-mirna.csv: statistics per miRNA
# - aal-transcripts-with-multiple-ids.csv: transcripts with more than one id
#
# Run from the repository root.

# ===== Load libraries & files =====
library("dplyr")
# The goal of tidylog is to provide feedback about dplyr and tidyr operations.
# url: https://github.com/elbersb/tidylog
library("tidylog", warn.conflicts = FALSE)
source("scripts/03-mirna-target-pred/functions-add-target-names.R")

# ===== Parameters ===== #
divide_dir <- "results/01-target-prediction/01-divide-up-down"
output_dir <- "results/01-target-prediction/02-add-target-names/aal"
energy_cutoff <- -20 # already applied in 01-divide-up-down.R, checked here

# ===== Importing data ===== #
# vectorbase aal transcripts Foshan strain
# This file are downloaded from VectorBase
aal_vectorbase <- read.csv("databases/02-target-prediction/aal-transcript-names-vectorbase.csv", check.names = FALSE)
stopifnot(identical(
  colnames(aal_vectorbase),
  c("Gene ID", "source_id", "Organism", "Gene Name or Symbol", "Transcript Product Description", "UniProt ID(s)")
))

# ==== FIX DATA ==== #
# Change variable names to match the targets. The gene id is already in the
# divided targets (gene_id), so it is not needed here.
# miRanda transcript ids have a version suffix (AALF011532-RA.1); the lookup
# does not. add_target_names() removes the suffix to match them.
aal_lookup <- aal_vectorbase %>%
  dplyr::select(
    transcript_id = source_id,
    transcript_product_descrip = `Transcript Product Description`,
    uniprot_id = `UniProt ID(s)`
  ) %>%
  split_ids()

# ==== ADD TARGET NAMES, FIND THE BEST SITE OF EACH ID AND SAVE ====
aal_results <- add_target_names_species(
  species = "aal",
  lookup = aal_lookup,
  divide_dir = divide_dir,
  output_dir = output_dir,
  energy_cutoff = energy_cutoff
)

# ==== DATA SUMMARY ====
# Statistics per group and per miRNA (unique ids only)
aal_summary_groups <- dplyr::filter(aal_results$summary, level == "group")
aal_summary_mirna <- dplyr::filter(aal_results$summary, level == "miRNA")
print(aal_summary_groups)

# ==== DOWNLOAD DATABASE ====
# Save the statistics for future reference
write.csv(aal_summary_groups, file.path(output_dir, "aal-uniprot-summary-groups.csv"), row.names = FALSE)
write.csv(aal_summary_mirna, file.path(output_dir, "aal-uniprot-summary-by-mirna.csv"), row.names = FALSE)

# Access the tables
# aal_results$annotated$up              all sites x ids of the up-regulated miRNAs
# aal_results$unique_ids$common         best site of each id, common miRNAs
# aal_results$by_mirna$up[["aal-miR-1767"]]   best site of each id of one miRNA
