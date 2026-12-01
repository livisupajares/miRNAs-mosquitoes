# ~~~~~ ADD TARGET NAMES: Aedes aegypti ~~~~~ #
# Adds UniProt/UniParc ids to the miRanda targets of Aedes aegypti, using the
# targets that 01-divide-up-down.R already divided:
# - up:     targets of up-regulated miRNAs
# - down:   targets of down-regulated miRNAs
# - common: targets of the miRNAs shared with Aedes albopictus (identical seed)
# Each group is processed as a whole and miRNA by miRNA (using the individual
# files of 01-divide-up-down.R).
#
# NOTE: We were supposed to merge VectorBase info into predicted targets by
# transcript id, but for some reason it fails to merge using the same command as
# in Aedes albopictus. So we use the biomart info instead.
#
# One transcript (e.g. AAEL019426-RE) can map to several UniProt/UniParc ids.
# The rows of the annotated tables are one per site x id, and the statistics
# (aae-uniprot-summary.csv) count unique ids and say how many come from the
# same VectorBase transcript id.
#
# Outputs, in results/01-target-prediction/02-add-target-names/aae/:
# - aae-<group>-annotated.csv: every site x id
# - aae-<group>-unique-ids.csv: the best site (highest score, lowest energy) of
#   every unique id. Input of the enrichment analysis
# - individual-mirnas/<group>/{annotated,unique-ids}/<miRNA>.csv
# - aae-uniprot-summary-groups.csv: statistics per group (up, down, common)
# - aae-uniprot-summary-by-mirna.csv: statistics per miRNA
# - aae-transcripts-with-multiple-ids.csv: transcripts with more than one id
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
output_dir <- "results/01-target-prediction/02-add-target-names/aae"
energy_cutoff <- -20 # already applied in 01-divide-up-down.R, checked here

# ===== Importing data ===== #
# Aedes aegypti biomart metadata with uniprots for transcripts.
# This is the direct output from the previous script: `01-fetch-aae-uniprot.R`
aae_biomart <- read.csv("results/01-target-prediction/01-ensembl-metazoa-biomart/uniprots_aae_biomart.csv")
stopifnot(identical(
  colnames(aae_biomart),
  c("ensembl_gene_id", "ensembl_transcript_id", "uniprotsptrembl")
))

# ==== FIX DATA ==== #
# Change variable names to match the targets. The gene id is already in the
# divided targets (gene_id), so it is not needed here
aae_lookup <- aae_biomart %>%
  dplyr::select(transcript_id = ensembl_transcript_id, uniprot_id = uniprotsptrembl) %>%
  split_ids()

# ==== ADD TARGET NAMES, FIND THE BEST SITE OF EACH ID AND SAVE ====
aae_results <- add_target_names_species(
  species = "aae",
  lookup = aae_lookup,
  divide_dir = divide_dir,
  output_dir = output_dir,
  energy_cutoff = energy_cutoff
)

# ==== DATA SUMMARY ====
# Statistics per group and per miRNA (unique ids only)
aae_summary_groups <- dplyr::filter(aae_results$summary, level == "group")
aae_summary_mirna <- dplyr::filter(aae_results$summary, level == "miRNA")
print(aae_summary_groups)

# ==== DOWNLOAD DATABASE ====
# Save the statistics for future reference
write.csv(aae_summary_groups, file.path(output_dir, "aae-uniprot-summary-groups.csv"), row.names = FALSE)
write.csv(aae_summary_mirna, file.path(output_dir, "aae-uniprot-summary-by-mirna.csv"), row.names = FALSE)

# Access the tables
# aae_results$annotated$up              all sites x ids of the up-regulated miRNAs
# aae_results$unique_ids$common         best site of each id, common miRNAs
# aae_results$by_mirna$up[["aae-miR-34-5p"]]   best site of each id of one miRNA
