# ~~~~~ HELPER FUNCTIONS FOR miRBase / TABLE S1 COMPARISONS ~~~~~
# Sourced by 02-compare-mirbase-v22-v23.R, 03-reconcile-s1-v23.R and
# 10-reconcile-aae-mirna-v23.R
library(dplyr)
library(stringr)
library(tidyr)

# Keep only nucleotides; convert DNA to RNA.
# "48 - UGGAAUG... - 69" -> "UGGAAUG..."; "TGGACG" -> "UGGACG"
clean_seq <- function(x) {
  x <- toupper(as.character(x))
  x <- str_replace_all(x, "T", "U")
  x <- str_remove_all(x, "[^ACGU]")
  if_else(is.na(x) | x == "", NA_character_, x)
}

# "aae-miR-276-3p" -> "miR-276-3p"; "aal-let-7" -> "let-7".
# Only strips a 3-letter prefix that is followed by a miRNA name, so an
# unprefixed "let-7" is left alone (it is not species "let").
strip_species <- function(x) str_remove(x, "^[a-z]{3}-(?=(miR|mir|let|bantam|lin))")
get_arm <- function(x) str_extract(x, "(?<=-)[35]p$")
get_base <- function(x) str_remove(strip_species(x), "-[35]p$")

# Seed = nucleotides 2-8. A change here changes miRanda target predictions.
seed <- function(x) substr(x, 2, 8)

# Describe how sequence b (new) relates to sequence a (old)
seq_relation <- function(a, b) {
  case_when(
    is.na(a) | is.na(b) ~ NA_character_,
    a == b ~ "identical",
    startsWith(b, a) ~ "3' end extended",
    startsWith(a, b) ~ "3' end trimmed",
    str_detect(b, fixed(a)) | str_detect(a, fixed(b)) ~ "5' end changed",
    TRUE ~ "different sequence"
  )
}

# Turn the wide miRBase scrape (one row per precursor, 2 arms) into one row per
# mature product, collapsing precursors that share the same accession+sequence.
mirbase_long <- function(path) {
  read.csv(path, na.strings = c("", "NA")) |>
    select(
      pre_name = pre_mirna_name, pre_acc = acc_mirb,
      acc_1 = mat_acc_mirb1, name_1 = mat_name_1, seq_1 = mat_seq_1,
      acc_2 = mat_acc_mirb2, name_2 = mat_name_2, seq_2 = mat_seq_2
    ) |>
    pivot_longer(
      cols = acc_1:seq_2,
      names_to = c(".value", "slot"), names_sep = "_"
    ) |>
    filter(!is.na(acc)) |>
    mutate(seq = clean_seq(seq)) |>
    group_by(mat_acc = acc, mat_seq = seq) |>
    summarise(
      mat_name = paste(unique(name), collapse = "; "),
      precursors = paste(unique(pre_name), collapse = "; "),
      .groups = "drop"
    )
}

# Mature sequence as written in a curated table -> clean RNA, or NA.
# Accepts "SEQ" or the miRBase "start - SEQ - end" format. Anything else
# (e.g. the note "NO HAY SECUENCIA") becomes NA instead of being stripped down
# to the letters A/C/G/U it happens to contain ("NO HAY SECUENCIA" -> "ACUCA").
parse_mat_seq <- function(x) {
  core <- str_match(
    as.character(x),
    "^\\s*(?:\\d+\\s*-\\s*)?([ACGUTacgut]+)(?:\\s*-\\s*\\d+)?\\s*$"
  )[, 2]
  clean_seq(core)
}

# For one curated sequence s, find its v23.1 mature product(s):
# exact sequence first, then containment (isomiR). Returns one row per hit.
match_v23 <- function(s, v23, label = "S1") {
  if (is.na(s)) {
    return(tibble(match_type = paste("no sequence in", label)))
  }
  exact <- v23 |> filter(mat_seq == s)
  if (nrow(exact) > 0) {
    return(exact |> transmute(
      match_type = "exact sequence",
      v23_acc = mat_acc, v23_name = mat_name, v23_seq = mat_seq
    ))
  }
  part <- v23 |> filter(str_detect(mat_seq, fixed(s)) | str_detect(s, fixed(mat_seq)))
  if (nrow(part) > 0) {
    return(part |> transmute(
      match_type = paste0("isomiR: ", seq_relation(s, mat_seq)),
      v23_acc = mat_acc, v23_name = mat_name, v23_seq = mat_seq
    ))
  }
  tibble(match_type = "no sequence match")
}

# Map distinct curated entries (columns acc_in, name_in, seq_in) to v23.1 and
# give each match a status to act on. Used by 10-reconcile-aae-mirna-v23.R
# (same rules as the inline code in 03-reconcile-s1-v23.R).
# `label` names the curated table in the status text ("S1", "aae-mirna").
classify_vs_v23 <- function(entries, v22, v23, label = "S1") {
  L <- label
  entries |>
    mutate(m = lapply(seq_in, match_v23, v23 = v23, label = L)) |>
    unnest(m) |>
    # Fall back to the curated accession when the sequence found nothing
    left_join(
      v23 |> select(acc_in = mat_acc, acc_v23_name = mat_name, acc_v23_seq = mat_seq),
      by = "acc_in", relationship = "many-to-many"
    ) |>
    mutate(
      seq_in_v22 = seq_in %in% v22$mat_seq,
      acc_is_precursor = str_detect(coalesce(acc_in, ""), "^MI\\d"),
      acc_agrees = !is.na(v23_acc) & coalesce(acc_in, "") == v23_acc,
      name_agrees = !is.na(v23_name) & strip_species(v23_name) == name_in,
      seed_same = is.na(v23_seq) | seed(seq_in) == seed(v23_seq),
      status = case_when(
        match_type == "exact sequence" & acc_agrees & name_agrees ~ "OK: unchanged",
        match_type == "exact sequence" & acc_agrees ~ "OK: rename only",
        match_type == "exact sequence" & !v23_acc %in% v22$mat_acc ~
          "NEW: now in miRBase (accession new in v23)",
        match_type == "exact sequence" & acc_is_precursor ~
          paste("FIX:", L, "has precursor (MI) accession, use mature"),
        match_type == "exact sequence" & is.na(acc_in) ~ paste("FIX:", L, "accession missing"),
        match_type == "exact sequence" ~ "CHECK: sequence matches a different accession",
        # The table copied the v22 sequence and miRBase has since changed it
        str_starts(match_type, "isomiR") & acc_agrees & seq_in_v22 & seed_same ~
          paste0("UPDATE: v23 changed sequence (", L, " has v22 seq), same seed"),
        str_starts(match_type, "isomiR") & acc_agrees & seq_in_v22 ~
          paste0("UPDATE: v23 changed sequence (", L, " has v22 seq), SEED DIFFERS"),
        str_starts(match_type, "isomiR") & seed_same ~ "CHECK: isomiR, same seed",
        str_starts(match_type, "isomiR") ~ "CHECK: isomiR, SEED DIFFERS",
        !is.na(acc_v23_seq) ~ "CHECK: accession exists but sequence differs",
        TRUE ~ "NOT IN miRBase v23"
      )
    ) |>
    # Only keep the accession fallback columns when they were needed
    mutate(across(c(acc_v23_name, acc_v23_seq), ~ if_else(is.na(v23_acc), .x, NA_character_))) |>
    distinct()
}
