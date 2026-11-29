# ~~~~~ COPY OF TABLE S1 (Aedes aegypti) WITH THE miRNAs MISSING FROM IT ~~~~~
# Goal: a new copy of Table S1's "Aedes aegypti" sheet that keeps every
# existing row as it is and adds, at the bottom, every Aedes aegypti miRNA that
# a paper reports as differentially expressed (denv, zika, chikv, wolbachia)
# but that Table S1 does not have yet for that study.
#
#   * One row per miRNA per study. When a paper reports the same miRNA in
#     several conditions (days post infection, tissues, tables), the
#     conditions are combined into one row and listed.
#   * Name: miRBase v23.1 name when the paper's sequence matches v23 (exact or
#     isomiR), or when the paper's name with its arm is a v23 name. Otherwise
#     the name the paper used.
#   * Sequence: the one the paper reported. Only when the paper gave none and
#     its name is an exact v23 name is the v23 sequence used, written
#     "start - SEQ - end" like the rest of Table S1.
#   * Added columns, after the Table S1 columns:
#       is_new                 "yes" for added rows, "no" for Table S1's rows
#       needs_manual_revision  "yes"/"no" for added rows
#       revision_reason        why a row needs a human look
#       citation               first author's last name and year, e.g. "Campbell 2014"
#       ... plus the paper's own name, conditions and the page/figure locator.
#   * Table S1 itself is not modified. Aedes aegypti only.
#
# Inputs:
#   databases/00-mirbase-scrapping/table-s1-sheet-export-2026-11-29.xlsx
#     (export of the live Google Sheet TableS1; its Aedes aegypti tab is
#     identical to table-s1.xlsx, which script 05 matched against)
#   results/00-mirbase-v23/literature-all-vs-v23-vs-s1.csv   (script 05)
#   databases/00-mirbase-scrapping/literature/study-evidence.tsv
# Output:
#   results/00-mirbase-v23/s1-aae-copy-new-rows.csv   (all rows, as text)
#   results/00-mirbase-v23/TableS1-aae-with-new-literature.xlsx
#     (written by 10b-write-s1-copy-xlsx.py from the csv, so Table S1's own
#     formatting and cell notes are kept)
#
# Run from the project root (after 05-):
#   Rscript scripts/00-mirbase-scrapping/10-build-s1-copy-aae-literature.R
#   python3 scripts/00-mirbase-scrapping/10b-write-s1-copy-xlsx.py

library(dplyr)
library(stringr)
library(tidyr)
library(readxl)
source("scripts/00-mirbase-scrapping/mirbase-helpers.R")

in_dir <- "databases/00-mirbase-scrapping"
out_dir <- "results/00-mirbase-v23"
source("scripts/00-mirbase-scrapping/literature-helpers.R")

s1_export <- file.path(in_dir, "table-s1-sheet-export-2026-11-29.xlsx")

# ==== Table S1, Aedes aegypti sheet, as it is ====
s1_aae <- read_excel(s1_export, sheet = "Aedes aegypti", col_types = "text", na = c("", "NA")) |>
  filter(if_any(everything(), ~ !is.na(.x))) |>
  # below the table the sheet has a COUNTUNIQUE(mirna_name) cell, exported
  # as its value "115": not a record
  filter(!(is.na(acc_mirb) & str_detect(coalesce(mirna_name, ""), "^[0-9.]*$") &
             is.na(citation_exp))) |>
  mutate(across(everything(), ~ str_replace(.x, "^(-?[0-9]+)\\.0$", "\\1")))
stopifnot(identical(names(s1_aae), s1_cols))

# ==== v23.1 mature miRNAs by name, for papers that gave a name with its arm ====
v23 <- mirbase_long(file.path(in_dir, "aae-v23.csv")) |>
  separate_longer_delim(mat_name, "; ")
# (named pre_v23: literature-helpers.R already uses `pre` for pre_for_acc())
pre_v23 <- read.csv(file.path(in_dir, "aae-v23.csv"), na.strings = c("", "NA")) |>
  transmute(pre_name = pre_mirna_name, pre_seq = clean_seq(pre_seq))
seq_with_pos <- function(mat_seq, precursors) {
  p <- pre_v23$pre_seq[match(str_split_i(precursors, "; ", 1), pre_v23$pre_name)]
  start <- str_locate(p, fixed(mat_seq))[, 1]
  if_else(is.na(start), mat_seq,
          paste0(start, " - ", mat_seq, " - ", start + nchar(mat_seq) - 1))
}
# A v23 name is usable only when it names exactly one mature product
v23_by_name <- v23 |>
  mutate(short = strip_species(mat_name)) |>
  group_by(short) |>
  filter(n() == 1) |>
  ungroup() |>
  transmute(short, name_acc = mat_acc, name_seq_pos = seq_with_pos(mat_seq, precursors))

paper_name <- function(x) {
  x |> str_remove("\\*$") |> str_replace("^(aae-)?mir-", "miR-") |> strip_species()
}

# ==== Aedes aegypti paper findings that Table S1 does not have ====
lit <- read.csv(file.path(out_dir, "literature-all-vs-v23-vs-s1.csv"),
                na.strings = c("", "NA"), colClasses = "character")
evidence <- read.delim(file.path(in_dir, "literature", "study-evidence.tsv"),
                       quote = "", na.strings = c("", "NA"), check.names = FALSE)

missing <- lit |>
  filter(species == "aae", !in_s1 %in% c("yes", "only in Removed studies")) |>
  mutate(
    p_num = suppressWarnings(as.numeric(p)),
    seq_match = v23_match %in% c("exact", "isomiR"),
    v23_one = str_split_i(v23_name, " \\| ", 1),
    v23_ambiguous = str_detect(coalesce(v23_name, ""), " \\| "),
    pname = paper_name(mirna_reported)
  ) |>
  left_join(v23_by_name, by = c("pname" = "short")) |>
  mutate(
    by_name = !seq_match & !is.na(name_acc),
    name_final = case_when(
      seq_match ~ strip_species(v23_one),
      by_name ~ pname,
      TRUE ~ pname
    )
  )

# Significant findings only; the others are listed at the end of the run
not_significant <- missing |> filter(!is.na(p_num), p_num > 0.05)
missing <- missing |> filter(is.na(p_num) | p_num <= 0.05)

# ==== One row per miRNA per study ====
collapse_txt <- function(x) {
  x <- unique(na.omit(x))
  if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
}
condition_of <- function(comparison) str_remove(comparison, "^.* vs [^,]*,?\\s*")

pairs <- missing |>
  group_by(study, infection, name_final) |>
  summarise(
    species = first(species),
    system = first(system),
    n_conditions = n(),
    directions = collapse_txt(direction),
    conditions = collapse_txt(paste0(direction, if_else(is.na(logFC), "", paste0(" (logFC ", logFC, ")")),
                                     " [", comparison, "]")),
    logFC = if (n() == 1) first(logFC) else collapse_txt(paste0(logFC, " (", condition_of(comparison), ")")[!is.na(logFC)]),
    p = collapse_txt(p),
    comparison = collapse_txt(comparison),
    locator = collapse_txt(locator),
    mirna_reported = collapse_txt(mirna_reported),
    seq_reported = collapse_txt(seq_reported),
    n_seqs = n_distinct(na.omit(seq_reported)),
    seq_source = collapse_txt(seq_source),
    v23_match = collapse_txt(v23_match),
    v23_relation = collapse_txt(v23_relation),
    v23_name = first(na.omit(c(v23_one[seq_match], NA))),
    v23_acc = first(na.omit(c(str_split_i(v23_acc, " \\| ", 1)[seq_match], name_acc[by_name], NA))),
    v23_seq_pos = first(na.omit(c(v23_seq_pos[v23_match == "exact"], NA))),
    name_seq_pos = first(na.omit(c(name_seq_pos[by_name], NA))),
    any_seq_match = any(seq_match),
    any_by_name = any(by_name),
    any_isomir = any(v23_match == "isomiR"),
    any_ambiguous = any(v23_ambiguous),
    name_candidates = collapse_txt(name_candidates),
    in_s1 = collapse_txt(in_s1),
    s1_names = collapse_txt(s1_names),
    .groups = "drop"
  ) |>
  left_join(evidence |> select(study, support), by = "study") |>
  mutate(
    direction = if_else(str_detect(directions, ";"), "up/down (differs between conditions)", directions),
    # what add_row_keys()/build_s1_rows() expect
    v23_match_build = case_when(
      !is.na(v23_seq_pos) ~ "exact",
      TRUE ~ "other"
    ),
    curation_status = "ADD",
    revision_reason = mapply(
      function(in_s1, s1_names, seqm, byname, isomir, ambig, dirs, seqr, nseq,
               seqsrc, support, cands, name) {
        r <- c(
          if (str_detect(in_s1, "yes, but")) paste0("Table S1 already has a similar name for this study: ", s1_names),
          if (!seqm && !byname && !is.na(cands) && is.na(get_arm(name)))
            paste0("paper gives no arm and no sequence; v23 arms at this locus: ", cands),
          if (!seqm && !byname && !is.na(cands) && !is.na(get_arm(name)))
            paste0("this name is not a miRBase v23 name; v23 names at this locus: ", cands),
          if (!seqm && !byname && is.na(cands)) "name not found in miRBase v23 aae (novel or paper-specific name)",
          if (!is.na(seqr) && !seqm) "paper sequence does not match any aae v23 mature sequence",
          if (isomir) "paper sequence is an isomiR of the v23 sequence",
          if (ambig) "paper sequence matches more than one v23 mature miRNA",
          if (str_detect(dirs, ";")) "direction differs between conditions",
          if (nseq > 1) "paper gives different sequences in different conditions",
          if (!is.na(seqsrc) && str_detect(seqsrc, "GUESS")) "sequence is a guess from another paper",
          if (!is.na(support) && support != "supported") paste0("study support: ", support)
        )
        if (length(r) == 0) "" else paste(r, collapse = " | ")
      },
      in_s1, s1_names, any_seq_match, any_by_name, any_isomir, any_ambiguous,
      directions, seq_reported, n_seqs, seq_source, support, name_candidates,
      name_final, USE.NAMES = FALSE
    ),
    needs_manual_revision = if_else(revision_reason == "", "no", "yes")
  )

# Build the rows in the Table S1 layout (study-level columns copied from an
# existing Table S1 row of the same study, as in script 06)
build_in <- pairs |>
  transmute(study, infection, species, system, comparison, locator,
            mirna_reported, seq_reported, seq_source, direction, logFC,
            v23_match = v23_match_build, v23_name, v23_acc, v23_seq_pos,
            v23_relation, new_arms = NA_character_, curation_status) |>
  add_row_keys() |>
  mutate(v23_short = if_else(is.na(v23_name), pairs$name_final, v23_short))

new_rows <- bind_rows(build_s1_rows(build_in)) |>
  mutate(
    # direction cell: "up/down (differs...)" is kept verbatim, not "-regulated"
    across(any_of(c("exp_DENV", "exp_CHIKV", "exp_ZIKA", "exp_wolbachia")),
           ~ str_replace(.x, "^up/down \\(differs between conditions\\)-regulated$",
                         "up/down (differs between conditions)")),
    mat_seq = case_when(
      !is.na(mat_seq) ~ mat_seq,
      !is.na(pairs$name_seq_pos) ~ pairs$name_seq_pos,
      TRUE ~ NA_character_
    ),
    # pre_seq for a name-only match: precursor of the v23 accession
    pre_seq = coalesce(pre_seq, pre_for_acc(pairs$v23_acc))
  ) |>
  select(all_of(s1_cols)) |>
  mutate(
    is_new = "yes",
    needs_manual_revision = pairs$needs_manual_revision,
    revision_reason = pairs$revision_reason,
    mirna_name_paper = pairs$mirna_reported,
    sequence_source = case_when(
      !is.na(pairs$seq_reported) ~ "paper",
      !is.na(pairs$name_seq_pos) ~ "miRBase v23 (paper gave no sequence)",
      TRUE ~ "none"
    ),
    conditions = pairs$conditions,
    evidence_locator = pairs$locator
  )

# ==== Table S1 rows first, unchanged, then the new rows ====
cite_short <- function(x) {
  first_author <- str_extract(x, "^[^,&]+?(?= et al\\.|,| &| and)") |> str_trim()
  year <- str_extract(x, "(19|20)[0-9]{2}")
  if_else(is.na(first_author) | is.na(year), NA_character_, paste(first_author, year))
}

out <- bind_rows(
  s1_aae |> mutate(is_new = "no", needs_manual_revision = NA_character_),
  new_rows
) |>
  mutate(citation = cite_short(citation_exp), .after = needs_manual_revision) |>
  mutate(across(everything(), ~ coalesce(as.character(.x), "NA")))

write.csv(out, file.path(out_dir, "s1-aae-copy-new-rows.csv"), row.names = FALSE)

# ==== Summary ====
cat("Table S1 Aedes aegypti rows:", nrow(s1_aae), "\n")
cat("New rows (miRNA x study):", nrow(new_rows), "\n")
print(count(new_rows, citation_exp, needs_manual_revision))
cat("\nNew rows that need no revision:\n")
print(new_rows |> filter(needs_manual_revision == "no") |>
        select(citation_exp, mirna_name, infection, mat_seq) |> as.data.frame())
cat("\nLeft out as not significant in the paper (p > 0.05):\n")
print(not_significant |> select(study, mirna_reported, comparison, p) |> as.data.frame())
cat("\nLeft out because they are only on Table S1's 'Removed studies' sheet:\n")
print(lit |> filter(species == "aae", in_s1 == "only in Removed studies") |>
        select(study, mirna_reported, s1_names) |> as.data.frame())
