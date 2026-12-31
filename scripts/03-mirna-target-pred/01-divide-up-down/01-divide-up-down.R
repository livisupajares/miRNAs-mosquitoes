# ~~~~~ FILTER TARGET PREDICTIONS BY DIFFERENTIAL EXPRESSION ~~~~~
# This script divides the miRanda target predictions (miRNAconsTarget, run once
# per species on the combined up and down-regulated miRNAs) into three groups
# for each species:
# - up: targets of miRNAs up-regulated during DENV-2 infection
# - down: targets of miRNAs down-regulated during DENV-2 infection
# - common: targets of the miRNAs shared between Aedes aegypti and Aedes
#   albopictus. "Shared" comes from the global pairwise alignment
#   (scripts/02-similarities-mirna-aedes/02-pairwise-alignment-global.R): percent
#   identity (PID4) >= 80% and no internal gaps. Only the pairs with an identical
#   seed (nt 2-8, seed_mm == 0; the top 5 used in the main figure) are kept. A
#   common miRNA is also up or down-regulated in its species, so the common
#   group overlaps with up/down.
#
# Each group is also divided by individual miRNA (one csv per miRNA).
#
# VectorBase mRNA ids are transcript ids (e.g. AAEL019426-RE, -RD, -RC). They
# all belong to the same gene (AAEL019426). The transcripts are NOT collapsed
# (every row is kept), but a `gene_id` column is added and the summaries count
# unique genes, so a gene with three transcripts is not counted three times.
#
# The miRNAconsTarget output was not limited by energy even though -20 kcal/mol
# was requested (the raw header reports an energy threshold of 1.0), so the
# energy and score cutoffs are applied here. The next scripts
# (02-aae-add-target-names.R, 03-aae-down-add-target-names.R and
# 00-aal-add-target-names.R) repeat the energy filter, which is harmless.
#
# Run from the repository root.

# ===== Load libraries & files =====
library("dplyr")
# The goal of tidylog is to provide feedback about dplyr and tidyr operations.
# url: https://github.com/elbersb/tidylog
library("tidylog", warn.conflicts = FALSE)

# ===== Parameters ===== #
energy_cutoff <- -20 # keep targets with energy <= -20 kcal/mol (more negative = stronger)
score_cutoff <- 140 # keep targets with miRanda score >= 140
output_dir <- "results/02-target-prediction/01-divide-up-down"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ===== Importing data ===== #
# miRanda output of the combined up and down-regulated miRNAs (tab separated)
aae_miranda <- read.delim("databases/02-target-prediction/00-miRNAconsTarget/aae-up-down/aae-miranda.txt", stringsAsFactors = FALSE)
aal_miranda <- read.delim("databases/02-target-prediction/00-miRNAconsTarget/aal-up-down/aal-miranda.txt", stringsAsFactors = FALSE)

# miRNA names by expression direction
# (output of scripts/01-isolating-mature-sequences)
aae_up_names <- read.csv("results/00-isolating-mature-sequences/aae_mat_denv_up_seq.csv")$mirna_name
aae_down_names <- read.csv("results/00-isolating-mature-sequences/aae_mat_denv_down_seq.csv")$mirna_name
aal_up_names <- read.csv("results/00-isolating-mature-sequences/aal_mat_denv_up_seq.csv")$mirna_name
aal_down_names <- read.csv("results/00-isolating-mature-sequences/aal_mat_denv_down_seq.csv")$mirna_name

# Shared miRNA pairs from the global pairwise alignment
mirna_pairs <- read.csv("results/01-similarities-mirna-aedes/top_pairs_results.csv")
shared_pairs <- mirna_pairs %>%
  dplyr::filter(shared, seed_mm == 0)
stopifnot(nrow(shared_pairs) > 0)

# ===== Common miRNAs per species ===== #
# One row per miRNA with its partner(s) in the other species. Only shared pairs
# with an identical seed (nt 2-8) are used, so every common miRNA has
# seed_identical == "yes". A miRNA can be in several pairs.
aae_common <- shared_pairs %>%
  dplyr::group_by(microRNA = aegypti_name) %>%
  dplyr::summarise(
    partner_mirna = paste(sort(unique(albo_name)), collapse = "; "),
    seed_identical = ifelse(any(seed_match), "yes", "no"),
    .groups = "drop"
  )

aal_common <- shared_pairs %>%
  dplyr::group_by(microRNA = albo_name) %>%
  dplyr::summarise(
    partner_mirna = paste(sort(unique(aegypti_name)), collapse = "; "),
    seed_identical = ifelse(any(seed_match), "yes", "no"),
    .groups = "drop"
  )

# ===== Divide targets ===== #
# Filters by energy and score, labels the expression of each miRNA and returns
# the up, down and common groups
divide_targets <- function(miranda, up_names, down_names, common) {
  # A miRNA cannot be in both lists, and every predicted miRNA must be in one
  stopifnot(length(intersect(up_names, down_names)) == 0)
  stopifnot(all(miranda$microRNA %in% c(up_names, down_names)))

  filtered <- miranda %>%
    dplyr::filter(energy <= energy_cutoff, score >= score_cutoff) %>%
    dplyr::mutate(
      # Transcript id -> gene id (drops -RA, -RB... and the .1 version)
      gene_id = sub("-R[A-Z]+(\\.[0-9]+)?$", "", mRNA),
      mirna_expression = dplyr::case_when(
        microRNA %in% up_names ~ "up-regulated",
        microRNA %in% down_names ~ "down-regulated"
      )
    ) %>%
    dplyr::relocate(gene_id, .after = mRNA)

  # Every common miRNA must keep targets after filtering
  stopifnot(all(common$microRNA %in% filtered$microRNA))

  list(
    up = dplyr::filter(filtered, mirna_expression == "up-regulated"),
    down = dplyr::filter(filtered, mirna_expression == "down-regulated"),
    common = dplyr::inner_join(filtered, common, by = "microRNA")
  )
}

aae_groups <- divide_targets(aae_miranda, aae_up_names, aae_down_names, aae_common)
aal_groups <- divide_targets(aal_miranda, aal_up_names, aal_down_names, aal_common)

aae_miranda_up <- aae_groups$up
aae_miranda_down <- aae_groups$down
aae_miranda_common <- aae_groups$common

aal_miranda_up <- aal_groups$up
aal_miranda_down <- aal_groups$down
aal_miranda_common <- aal_groups$common

# ===== DATA SUMMARY ===== #
# Rows are miRNA-transcript sites. A transcript can have several sites and a
# gene can have several transcripts, so sites, transcripts and genes are
# counted separately.
summarise_group <- function(df, species, group) {
  data.frame(
    species = species,
    group = group,
    n_mirnas = dplyr::n_distinct(df$microRNA),
    n_sites = nrow(df),
    n_transcripts = dplyr::n_distinct(df$mRNA),
    n_genes = dplyr::n_distinct(df$gene_id)
  )
}

# Same counts for each individual miRNA
summarise_by_mirna <- function(df, species, group) {
  df %>%
    dplyr::group_by(microRNA) %>%
    dplyr::summarise(
      n_sites = dplyr::n(),
      n_transcripts = dplyr::n_distinct(mRNA),
      n_genes = dplyr::n_distinct(gene_id),
      .groups = "drop"
    ) %>%
    dplyr::mutate(species = species, group = group, .before = 1)
}

summary_groups <- dplyr::bind_rows(
  summarise_group(aae_miranda_up, "Aedes aegypti", "up"),
  summarise_group(aae_miranda_down, "Aedes aegypti", "down"),
  summarise_group(aae_miranda_common, "Aedes aegypti", "common"),
  summarise_group(aal_miranda_up, "Aedes albopictus", "up"),
  summarise_group(aal_miranda_down, "Aedes albopictus", "down"),
  summarise_group(aal_miranda_common, "Aedes albopictus", "common")
)
print(summary_groups)

summary_by_mirna <- dplyr::bind_rows(
  summarise_by_mirna(aae_miranda_up, "Aedes aegypti", "up"),
  summarise_by_mirna(aae_miranda_down, "Aedes aegypti", "down"),
  summarise_by_mirna(aae_miranda_common, "Aedes aegypti", "common"),
  summarise_by_mirna(aal_miranda_up, "Aedes albopictus", "up"),
  summarise_by_mirna(aal_miranda_down, "Aedes albopictus", "down"),
  summarise_by_mirna(aal_miranda_common, "Aedes albopictus", "common")
)

# Expected with energy <= -20 and score >= 140 (sites):
# aae common: 1048 sites | 945 transcripts | 315 genes (5 miRNAs)
# aal common: 235 sites | 191 transcripts | 191 genes (5 miRNAs)

# ==== DOWNLOAD DATABASE ==== #
write.csv(aae_miranda_up, file.path(output_dir, "aae-miranda-up.csv"), row.names = FALSE)
write.csv(aae_miranda_down, file.path(output_dir, "aae-miranda-down.csv"), row.names = FALSE)
write.csv(aae_miranda_common, file.path(output_dir, "aae-miranda-common.csv"), row.names = FALSE)

write.csv(aal_miranda_up, file.path(output_dir, "aal-miranda-up.csv"), row.names = FALSE)
write.csv(aal_miranda_down, file.path(output_dir, "aal-miranda-down.csv"), row.names = FALSE)
write.csv(aal_miranda_common, file.path(output_dir, "aal-miranda-common.csv"), row.names = FALSE)

write.csv(summary_groups, file.path(output_dir, "summary-divide-up-down.csv"), row.names = FALSE)
write.csv(summary_by_mirna, file.path(output_dir, "summary-by-mirna.csv"), row.names = FALSE)

# One csv per miRNA: <output_dir>/individual-mirnas/<species>-<group>/<miRNA>.csv
write_by_mirna <- function(df, species, group) {
  group_dir <- file.path(output_dir, "individual-mirnas", paste0(species, "-", group))
  dir.create(group_dir, showWarnings = FALSE, recursive = TRUE)
  for (mirna in unique(df$microRNA)) {
    write.csv(
      dplyr::filter(df, microRNA == mirna),
      file.path(group_dir, paste0(mirna, ".csv")),
      row.names = FALSE
    )
  }
}

write_by_mirna(aae_miranda_up, "aae", "up")
write_by_mirna(aae_miranda_down, "aae", "down")
write_by_mirna(aae_miranda_common, "aae", "common")
write_by_mirna(aal_miranda_up, "aal", "up")
write_by_mirna(aal_miranda_down, "aal", "down")
write_by_mirna(aal_miranda_common, "aal", "common")
