# ~~~~ Pairwise alignment global of miRNAs (match by sequence) ~~~~
# This script has the purpose to align the mature sequences of miRNAs infected with DENV-2 from up and down-regulated Aedes aegypti and up-and down regulated Aedes albopictus. This script also creates publication ready figures of the top 10 shared alignments.

# ==== Load libraries ====
# Instala Biostrings si no lo tienes
# if (!requireNamespace("BiocManager", quietly = TRUE)) {
#   install.packages("BiocManager")
# }
# BiocManager::install("Biostrings")
# BiocManager::install("pwalign")

# Load libraries
library(Biostrings)
library(pwalign)
library(ggmsa)
library(ggplot2)

# Custom functions (df_2_fasta). Run this script from the repo root.
source("scripts/functions.R")

# ==== Load fasta files into RNAStringSet objects ====
# up-regulated Aedes albopictus
albopictus <- readRNAStringSet("sequences/01-isolating-mature-sequences/aal_mat_denv_up_down.fasta")

# up and down-regulated Aedes aegypti
aegypti <- readRNAStringSet("sequences/01-isolating-mature-sequences/aae_mat_denv_up_down.fasta")

# ==== Convert fasta to list to prepare the pairwise alignment ====
# Obtain names and IDs
names_albo <- names(albopictus)
names_aegypti <- names(aegypti)

# Create an empty list and an empty matrix (with aal miRNAs in rows and aae miRNAs in the columns) to save alignments and score alignments
alignment_list <- list() # The alignments will be saved here
score_matrix <- matrix(NA,
  nrow = length(albopictus), ncol = length(aegypti),
  dimnames = list(names_albo, names_aegypti)
)
# Same layout for the percent identity of each pair
pid_matrix <- score_matrix

# ==== Alignment parameters ====
# Mature miRNAs are short (~18-24 nt) RNA sequences, so the parameters below are
# chosen for that case. They are a reasonable starting point, not a universal
# optimum: check them against known pairs (e.g. miR-276) before relying on them.
# - Substitution matrix: simple match/mismatch scores for RNA (A, C, G, U).
#   match = 1 and mismatch = -1 make the score reflect identity directly.
# - Gap penalties: a gap of n bases costs about gap_open + n * gap_ext (inferred
#   from the pwalign docs). With 5 and 2, a 1-nt gap costs 7, much more than a
#   mismatch (2), so alignments prefer mismatches over gaps. This is what we want
#   for isomiRs that differ by one or two bases.
# - Percent identity: PID4 = identical positions / average length of the two
#   sequences. Unlike PID1/PID2, it is lowered by length differences, so an
#   isomiR with an extra end base is not reported as 100% identical.
match_score <- 1
mismatch_score <- -1
sub_mat <- nucleotideSubstitutionMatrix(
  match = match_score, mismatch = mismatch_score, baseOnly = TRUE, type = "RNA"
)
stopifnot(all(c("A", "C", "G", "U") %in% rownames(sub_mat))) # the matrix must include U
gap_open <- 5
gap_ext <- 2
pid_type <- "PID4"
pid_threshold <- 80 # minimum percent identity to call two miRNAs "shared"
max_internal_gaps <- 0 # "shared" also requires no gaps between the first and last aligned base
top_n_figures <- 10 # number of shared pairs that get a publication figure

# ==== Seed comparison ====
# The seed (nucleotides 2-8 from the 5' end) drives target recognition, and
# 5'-isomiRs with a shifted seed have different targets. Percent identity does
# not capture this, so we also count seed mismatches. The seeds are taken from
# the original sequences (not from the alignment), so a 5' shift or extension
# shows up as seed mismatches, while 3' end differences do not.
seed_start <- 2
seed_end <- 8
seed_mismatches <- function(seq_a, seq_b) {
  seed_a <- strsplit(as.character(subseq(seq_a, seed_start, seed_end)), "")[[1]]
  seed_b <- strsplit(as.character(subseq(seq_b, seed_start, seed_end)), "")[[1]]
  sum(seed_a != seed_b)
}

# ==== Internal gaps ====
# Global alignment penalizes end gaps, so a low score can come from a length
# difference alone. An internal gap is a gap column between the first and the
# last column where both sequences have a base. End gaps are not counted.
count_internal_gaps <- function(aln) {
  p <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
  s <- strsplit(as.character(alignedSubject(aln)), "")[[1]]
  both <- which(p != "-" & s != "-")
  if (length(both) == 0) {
    return(NA_integer_)
  }
  span <- both[1]:both[length(both)]
  sum(p[span] == "-" | s[span] == "-")
}

# ==== Global Pairwise Alignment ====
# Align each combination and save the score and alignment
# Be patient, it's going to take some time. Time for our coffee break ☕
for (i in seq_along(albopictus)) {
  for (j in seq_along(aegypti)) {
    alignment <- pwalign::pairwiseAlignment(
      pattern = albopictus[[i]],
      subject = aegypti[[j]],
      type = "global",
      substitutionMatrix = sub_mat,
      gapOpening = gap_open,
      gapExtension = gap_ext
    )

    score_matrix[i, j] <- score(alignment)
    pid_matrix[i, j] <- pwalign::pid(alignment, type = pid_type) # percent identity
    alignment_list[[paste(names_albo[i], names_aegypti[j], sep = "_vs_")]] <- alignment
  }
}

# ==== Best alignment ====
# Find the best matches and show aligned sequences
# For each aal miRNA, the best aae match is the one with the highest percent
# identity. Ties are broken by the alignment score. A pair is "shared" when its
# percent identity reaches pid_threshold and it has at most max_internal_gaps
# internal gaps.

# collect all best matches with their scores
best_matches <- data.frame(
  albo_name = character(),
  aegypti_name = character(),
  pct_id = numeric(),
  score = numeric(),
  shared = logical(),
  seed_mm = integer(),
  seed_match = logical(),
  n_internal_gaps = integer(),
  key = character(),
  stringsAsFactors = FALSE
)

for (i in seq_along(albopictus)) {
  # Find best matches
  best_j <- order(-pid_matrix[i, ], -score_matrix[i, ])[1]
  best_name <- names_aegypti[best_j]
  best_pid <- pid_matrix[i, best_j]
  best_score <- score_matrix[i, best_j]
  best_seed_mm <- seed_mismatches(albopictus[[i]], aegypti[[best_j]])
  key <- paste(names_albo[i], best_name, sep = "_vs_")
  best_gaps <- count_internal_gaps(alignment_list[[key]])

  # Add to data frame
  best_matches <- rbind(best_matches, data.frame(
    albo_name = names_albo[i],
    aegypti_name = best_name,
    pct_id = best_pid,
    score = best_score,
    shared = best_pid >= pid_threshold && !is.na(best_gaps) && best_gaps <= max_internal_gaps,
    seed_mm = best_seed_mm,
    seed_match = best_seed_mm == 0,
    n_internal_gaps = best_gaps,
    key = key,
    stringsAsFactors = FALSE
  ))
}

# Sort shared pairs first, then by percent identity, then by score (highest first)
best_matches <- best_matches[order(-best_matches$shared, -best_matches$pct_id, -best_matches$score), ]
best_matches <- best_matches[1:min(20, nrow(best_matches)), ] # Show only the top 20

# Print results sorted by percent identity
cat(" Best alignments (shared first, then percent identity, then score):\n\n")
for (i in 1:nrow(best_matches)) {
  row <- best_matches[i, ]
  best_alignment <- alignment_list[[row$key]]

  # Print results with score
  cat(paste0(
    "▶ Rank ", i, " - ", pid_type, ": ", round(row$pct_id, 1), "% - Score: ",
    row$score, " - Shared (>= ", pid_threshold, "%, internal gaps <= ", max_internal_gaps, "): ", row$shared,
    " - Internal gaps: ", row$n_internal_gaps,
    " - Seed mismatches (nt ", seed_start, "-", seed_end, "): ", row$seed_mm, "\n"
  ))
  cat(paste0("   ", row$albo_name, " vs ", row$aegypti_name, "\n"))
  print(best_alignment)
  cat("\n")
}

# ==== Create publication ready figures ====
# Two sets of figures, both made from shared pairs (>= pid_threshold, no internal gaps):
# - Supplementary: the top top_n_figures shared pairs, named pairwise_alignment_rank_<rank>.
# - Main: only the shared pairs with an identical seed (seed_mm == 0), named
#   main_figure_alignment_<n>, numbered 1..n in rank order. The seed drives target
#   recognition, so these are the pairs most likely to share targets.
# Shared pairs are sorted first, so the rank i is the row of best_matches.
# Note these paths are hard-coded because I didn't want to make this repo too big in size and then cause problems down the line.
fig_dir <- "/Users/skinofmyeden/Documents/01-livs/20-work/upch-asistente-investigacion/miRNA-targets-fa5/figures-manuscript/"

save_alignment_figure <- function(i, file_prefix) {
  row <- best_matches[i, ]
  best_alignment <- alignment_list[[row$key]]

  # Use alignedPattern() and alignedSubject() to get sequences WITH gaps
  pattern_seq <- as.character(alignedPattern(best_alignment))
  subject_seq <- as.character(alignedSubject(best_alignment))

  # Check the sequences have gaps
  cat(paste0("\n=== Rank ", i, " (", file_prefix, ") ===\n"))
  cat("Pattern: ", pattern_seq, "\n")
  cat("Subject: ", subject_seq, "\n")

  # Create RNA StringSet with proper names
  aligned_seqs <- RNAStringSet(c(pattern_seq, subject_seq))
  names(aligned_seqs) <- c(row$albo_name, row$aegypti_name)

  # Write to temporary fasta file
  temp_file <- paste0("temp_alignment_", file_prefix, ".fasta")
  writeXStringSet(aligned_seqs, filepath = temp_file)

  # Create the plot
  p <- ggmsa(temp_file,
    start = 1,
    end = nchar(pattern_seq),
    color = "Chemistry_NT",
    char_width = 0.5,
    seq_name = TRUE
  ) +
    ggtitle(paste0("Rank ", i, ": ", row$albo_name, " vs ", row$aegypti_name),
      subtitle = paste0(
        "Percent identity (", pid_type, "): ", round(row$pct_id, 1),
        "% | Alignment score: ", round(row$score, 1),
        " | Seed (nt ", seed_start, "-", seed_end, ") mismatches: ", row$seed_mm,
        " | Internal gaps: ", row$n_internal_gaps
      )
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 12),
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 9)
    ) +
    scale_size_manual(values = 3)

  print(p)

  # Save high-resolution figure
  ggsave(paste0(fig_dir, file_prefix, ".png"),
    p,
    width = 12, height = 3, dpi = 300, bg = "white"
  )
  ggsave(paste0(fig_dir, file_prefix, ".pdf"),
    p,
    width = 12, height = 3
  )

  # Clean up temp file
  file.remove(temp_file)
}

# Supplementary set: top shared pairs
supp_rows <- head(which(best_matches$shared), top_n_figures)
for (i in supp_rows) {
  save_alignment_figure(i, paste0("pairwise_alignment_rank_", i))
}

# Main set: shared pairs with an identical seed (within the top_n_figures)
main_rows <- supp_rows[best_matches$seed_mm[supp_rows] == 0]
cat("\n Main figure pairs (shared, seed_mm == 0): ", length(main_rows), "\n", sep = "")
for (k in seq_along(main_rows)) {
  save_alignment_figure(main_rows[k], paste0("main_figure_alignment_", k))
}

# ==== Results table and FASTA files of the top shared pairs ====
# One row per pair of best_matches (rank order), with the expression direction of
# each miRNA in its species (from the isolating step) and two flags:
# - rank / in_top10: ranking by shared, percent identity and score (supplementary figures).
# - seed_rank / main_figure_n: ranking by shared, seed mismatches, then percent
#   identity (main figures use the pairs with seed_mm == 0).
tables_out_dir <- "results/01-similarities-mirna-aedes"
fasta_out_dir <- "sequences/02-similarities-mirna-aedes"
dir.create(tables_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fasta_out_dir, showWarnings = FALSE, recursive = TRUE)

read_names <- function(path) read.csv(path, stringsAsFactors = FALSE)$mirna_name
iso_dir <- "results/00-isolating-mature-sequences/"
aal_up <- read_names(paste0(iso_dir, "aal_mat_denv_up_seq.csv"))
aal_down <- read_names(paste0(iso_dir, "aal_mat_denv_down_seq.csv"))
aae_up <- read_names(paste0(iso_dir, "aae_mat_denv_up_seq.csv"))
aae_down <- read_names(paste0(iso_dir, "aae_mat_denv_down_seq.csv"))

regulation <- function(name, up, down) {
  ifelse(name %in% up & name %in% down, "up and down",
    ifelse(name %in% up, "up",
      ifelse(name %in% down, "down", NA_character_)
    )
  )
}

results_table <- data.frame(
  rank = seq_len(nrow(best_matches)),
  albo_name = best_matches$albo_name,
  aegypti_name = best_matches$aegypti_name,
  albo_regulation = regulation(best_matches$albo_name, aal_up, aal_down),
  aegypti_regulation = regulation(best_matches$aegypti_name, aae_up, aae_down),
  pct_id = round(best_matches$pct_id, 1),
  score = best_matches$score,
  n_internal_gaps = best_matches$n_internal_gaps,
  shared = best_matches$shared,
  seed_mm = best_matches$seed_mm,
  seed_match = best_matches$seed_match,
  stringsAsFactors = FALSE
)
results_table$in_top10 <- results_table$rank %in% supp_rows

# Seed-based ranking, only for shared pairs
results_table$seed_rank <- NA_integer_
seed_order <- order(
  !results_table$shared, results_table$seed_mm,
  -best_matches$pct_id, -best_matches$score
)
seed_order <- seed_order[results_table$shared[seed_order]]
results_table$seed_rank[seed_order] <- seq_along(seed_order)

# Number of the main figure (main_figure_alignment_<n>)
results_table$main_figure_n <- NA_integer_
results_table$main_figure_n[main_rows] <- seq_along(main_rows)

results_table$albo_seq <- unname(as.character(albopictus[match(results_table$albo_name, names_albo)]))
results_table$aegypti_seq <- unname(as.character(aegypti[match(results_table$aegypti_name, names_aegypti)]))

write.csv(results_table, file.path(tables_out_dir, "top_pairs_results.csv"), row.names = FALSE)
cat("\n Results table:\n\n")
print(results_table[, setdiff(names(results_table), c("albo_seq", "aegypti_seq"))], row.names = FALSE)

# FASTA files with both sequences of each pair (original sequences, no gaps).
# Headers are <miRNA name>_rank<rank>, because an aae miRNA can pair with several aal miRNAs.
pairs_to_fasta_df <- function(rows) {
  do.call(rbind, lapply(rows, function(i) {
    data.frame(
      name = paste0(c(results_table$albo_name[i], results_table$aegypti_name[i]), "_rank", i),
      seq = c(results_table$albo_seq[i], results_table$aegypti_seq[i]),
      stringsAsFactors = FALSE
    )
  }))
}
if (length(supp_rows) > 0) {
  df_2_fasta(pairs_to_fasta_df(supp_rows), file.path(fasta_out_dir, "top10_shared_pairs.fasta"))
}
if (length(main_rows) > 0) {
  df_2_fasta(pairs_to_fasta_df(main_rows), file.path(fasta_out_dir, "main_figure_seed_pairs.fasta"))
}

# ==== Sensitivity analysis of the alignment parameters ====
# The mismatch score and the gap penalties are not taken from a reference for
# miRNAs, so check that the conclusions do not depend on them. We repeat the
# alignment for a grid of parameters and report, for each aal miRNA, whether its
# best aae partner and its "shared" status stay the same. Pairs that are shared
# under every combination are robust to the parameter choice.
# This repeats all alignments once per combination (18 with the default grid),
# so set run_sensitivity <- FALSE to skip it.
run_sensitivity <- TRUE
sens_out_dir <- "results/01-similarities-mirna-aedes" # change if you keep results elsewhere

if (run_sensitivity) {
  dir.create(sens_out_dir, showWarnings = FALSE, recursive = TRUE)

  param_grid <- expand.grid(
    gap_open = c(2, 5, 10),
    gap_ext = c(1, 2, 4),
    mismatch = c(-1, -2)
  )

  # Best aae partner of every aal miRNA (highest percent identity, then score)
  best_partner_table <- function(pid_m, score_m) {
    best_j <- vapply(
      seq_len(nrow(pid_m)),
      function(i) order(-pid_m[i, ], -score_m[i, ])[1],
      integer(1)
    )
    data.frame(
      albo_name = rownames(pid_m),
      aegypti_name = colnames(pid_m)[best_j],
      pct_id = pid_m[cbind(seq_len(nrow(pid_m)), best_j)],
      stringsAsFactors = FALSE
    )
  }

  sens_results <- vector("list", nrow(param_grid))
  for (k in seq_len(nrow(param_grid))) {
    prm <- param_grid[k, ]
    mat_k <- nucleotideSubstitutionMatrix(
      match = match_score, mismatch = prm$mismatch, baseOnly = TRUE, type = "RNA"
    )
    pid_k <- pid_matrix
    pid_k[] <- NA_real_
    score_k <- pid_k

    for (i in seq_along(albopictus)) {
      for (j in seq_along(aegypti)) {
        aln <- pwalign::pairwiseAlignment(
          pattern = albopictus[[i]],
          subject = aegypti[[j]],
          type = "global",
          substitutionMatrix = mat_k,
          gapOpening = prm$gap_open,
          gapExtension = prm$gap_ext
        )
        score_k[i, j] <- score(aln)
        pid_k[i, j] <- pwalign::pid(aln, type = pid_type)
      }
    }

    res <- best_partner_table(pid_k, score_k)
    # Internal gaps of each best pair, re-aligned with this combination's parameters
    res$n_internal_gaps <- vapply(seq_len(nrow(res)), function(r) {
      j <- match(res$aegypti_name[r], names_aegypti)
      count_internal_gaps(pwalign::pairwiseAlignment(
        pattern = albopictus[[r]],
        subject = aegypti[[j]],
        type = "global",
        substitutionMatrix = mat_k,
        gapOpening = prm$gap_open,
        gapExtension = prm$gap_ext
      ))
    }, integer(1))
    res$shared <- res$pct_id >= pid_threshold &
      !is.na(res$n_internal_gaps) & res$n_internal_gaps <= max_internal_gaps
    res$gap_open <- prm$gap_open
    res$gap_ext <- prm$gap_ext
    res$mismatch <- prm$mismatch
    sens_results[[k]] <- res
  }
  sens_long <- do.call(rbind, sens_results)

  # Baseline = the parameters used above
  in_combo <- function(df, prm) {
    df$gap_open == prm$gap_open & df$gap_ext == prm$gap_ext &
      df$mismatch == prm$mismatch
  }
  baseline_prm <- data.frame(
    gap_open = gap_open, gap_ext = gap_ext, mismatch = mismatch_score
  )
  baseline <- sens_long[in_combo(sens_long, baseline_prm), ]
  stopifnot(nrow(baseline) == length(albopictus)) # baseline must be part of the grid

  # One row per parameter combination
  sens_summary <- do.call(rbind, lapply(seq_len(nrow(param_grid)), function(k) {
    prm <- param_grid[k, ]
    cur <- sens_long[in_combo(sens_long, prm), ]
    base_partner <- baseline$aegypti_name[match(cur$albo_name, baseline$albo_name)]
    data.frame(
      prm,
      n_mirnas = nrow(cur),
      n_shared = sum(cur$shared),
      n_same_best_partner = sum(cur$aegypti_name == base_partner)
    )
  }))

  cat("\n Sensitivity analysis: one row per parameter combination\n")
  cat(" (n_same_best_partner = aal miRNAs with the same best aae partner as the baseline)\n\n")
  print(sens_summary, row.names = FALSE)

  # Stability of each shared pair
  shared_long <- sens_long[sens_long$shared, ]
  if (nrow(shared_long) > 0) {
    pair_key <- paste(shared_long$albo_name, shared_long$aegypti_name, sep = "_vs_")
    pair_stability <- as.data.frame(table(pair = pair_key), responseName = "n_combos_shared")
    pair_stability$prop_combos_shared <- pair_stability$n_combos_shared / nrow(param_grid)
    pair_stability <- pair_stability[order(-pair_stability$n_combos_shared), ]

    cat("\n Pairs shared (>= ", pid_threshold, "% ", pid_type, ", no internal gaps) in at least one combination:\n\n", sep = "")
    print(pair_stability, row.names = FALSE)
    write.csv(pair_stability, file.path(sens_out_dir, "sensitivity_pair_stability.csv"), row.names = FALSE)
  } else {
    cat("\n No pair reaches ", pid_threshold, "% ", pid_type, " under any combination.\n", sep = "")
  }

  write.csv(sens_summary, file.path(sens_out_dir, "sensitivity_summary.csv"), row.names = FALSE)
  write.csv(sens_long, file.path(sens_out_dir, "sensitivity_best_partners.csv"), row.names = FALSE)
}
