# ~~~~~ RECONCILE THE aae miRNA TABLE (v3 sheet) WITH miRBase v23.1 ~~~~~
# Same reconciliation as 03-reconcile-s1-v23.R, but the curated input is the
# Aedes aegypti tab of the Google Sheet
#   "miRNA vectores papers_eliminados_denv_downloaded v3"
#   (id 1MlVXECdXpFMAEipqTM-JMifRbilrACwhlK0oh1BKwlA)
# instead of Table S1. The other tabs of that sheet are ignored.
#
# Which file is the input, and why:
#   - INPUT: databases/01-isolating-mature-sequences/aae-mirna.csv
#     It is the committed copy of that tab (292 rows, same order), it is what
#     scripts/01-isolating-mature-sequences/cleaning-data-aae.R feeds into
#     target prediction, and it does not change when someone edits the sheet,
#     so the results can be reproduced from the repository alone.
#   - CHECK: databases/00-mirbase-scrapping/mirna-vectores-v3-sheet-export-2026-11-29.xlsx
#     An export of the live sheet. Part 1 compares it cell by cell with the
#     csv and writes every difference to a file, so a later edit to the sheet
#     (or to the csv) shows up instead of silently changing the input.
#     To re-check against a newer sheet, export it as .xlsx and point
#     `sheet_export` at the new file.
#
# Matching rules are the same as script 03 (shared in mirbase-helpers.R):
#   1. A mature miRNA is (accession, sequence); sequence is the primary key,
#      exact match first, then containment (isomiR).
#   2. Accession and normalised name only explain a match or flag a
#      disagreement for manual review.
#   3. The table keeps the paper-reported sequence; v23 gives the name.
#   4. The input tables are only read. Results go to results/00-mirbase-v23/.
#
# Two differences from Table S1 that the script handles explicitly:
#   - Many accessions in this table end in invisible trailing spaces
#     ("MIMAT0014219   "), which would make every accession comparison fail.
#     Accessions and names are trimmed; the rows affected are printed.
#   - The table writes notes such as "NO HAY SECUENCIA" where a paper gave no
#     sequence. parse_mat_seq() turns any non-sequence text in mat_seq into
#     NA; clean_seq() alone would keep its letters ("ACUCA") and produce false
#     isomiR matches.
#
# Run from the project root:
#   Rscript scripts/00-mirbase-scrapping/10-reconcile-aae-mirna-v23.R

# ==== IMPORT LIBRARIES =====
library(dplyr)
library(stringr)
library(tidyr)
library(readxl)

# ==== PATHS ====
in_dir <- "databases/00-mirbase-scrapping"
aae_csv <- "databases/01-isolating-mature-sequences/aae-mirna.csv"
sheet_export <- file.path(in_dir, "mirna-vectores-v3-sheet-export-2026-11-29.xlsx")
out_dir <- "results/00-mirbase-v23"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("scripts/00-mirbase-scrapping/mirbase-helpers.R")

# ==== IMPORT DATA ====
v22 <- mirbase_long(file.path(in_dir, "aae-v22.csv"))
v23 <- mirbase_long(file.path(in_dir, "aae-v23.csv"))

# Everything as text so the check below compares what is written, not what R
# guesses the type to be. Blank cells and the text "NA" both mean missing.
aae_raw <- read.csv(aae_csv,
  colClasses = "character", na.strings = c("", "NA"),
  check.names = FALSE, encoding = "UTF-8"
)

# ==== PART 1: CHECK THE csv AGAINST THE SHEET EXPORT ====
sheet_raw <- read_excel(sheet_export,
  sheet = "Aedes aegypti", col_types = "text", na = c("", "NA")
)

# Rows of the sheet with no accession, sequence or species are not records
# (the export has an empty row and a stray "123" below the table)
sheet_tail <- which(is.na(sheet_raw$acc_mirb) & is.na(sheet_raw$mat_seq) &
  is.na(sheet_raw$species))
sheet <- sheet_raw |> filter(!row_number() %in% sheet_tail)

# Same text, ignoring formatting only: surrounding whitespace, and Excel
# writing whole numbers as "24.0"
norm_cell <- function(x) str_remove(str_trim(x), "(?<=\\d)\\.0$")

stopifnot(
  "csv and sheet have different columns" = identical(names(aae_raw), names(sheet)),
  "csv and sheet have a different number of records" = nrow(aae_raw) == nrow(sheet)
)

check <- lapply(names(aae_raw), function(col) {
  a <- norm_cell(aae_raw[[col]])
  b <- norm_cell(sheet[[col]])
  differs <- !((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
  tibble(
    excel_row = which(differs) + 1, column = col,
    mirna_name = aae_raw$mirna_name[differs], citation_exp = aae_raw$citation_exp[differs],
    csv_value = aae_raw[[col]][differs], sheet_value = sheet[[col]][differs]
  )
}) |> bind_rows()

write.csv(check, file.path(out_dir, "aae-mirna-csv-vs-sheet-v3.csv"), row.names = FALSE)
if (nrow(check) > 0) {
  warning(nrow(check), " cell(s) differ between aae-mirna.csv and the sheet export; ",
    "see ", file.path(out_dir, "aae-mirna-csv-vs-sheet-v3.csv"),
    call. = FALSE
  )
}
seq_cols_differ <- intersect(check$column, c("acc_mirb", "mirna_name", "mat_seq"))
if (length(seq_cols_differ) > 0) {
  stop("The csv and the sheet disagree on ", paste(seq_cols_differ, collapse = ", "),
    ": resolve that before reconciling.",
    call. = FALSE
  )
}

# ==== PART 2: aae-mirna vs miRBase v23.1 ====
aae_rows <- aae_raw |>
  mutate(
    excel_row = row_number() + 1, # row in the sheet (row 1 = header)
    acc_padded = !is.na(acc_mirb) & acc_mirb != str_trim(acc_mirb),
    name_padded = !is.na(mirna_name) & mirna_name != str_trim(mirna_name),
    acc_mirb = str_trim(acc_mirb),
    mirna_name = str_trim(mirna_name),
    seq_in = parse_mat_seq(mat_seq)
  )

cat("\nRows whose accession / name had surrounding spaces (trimmed):",
  sum(aae_rows$acc_padded), "/", sum(aae_rows$name_padded), "\n")

unparsed <- aae_rows |> filter(is.na(seq_in), !is.na(mat_seq))
cat("\nmat_seq values that are not a sequence (treated as missing):\n")
print(count(unparsed, mat_seq))

aae <- aae_rows |>
  group_by(acc_in = acc_mirb, name_in = mirna_name, seq_in) |>
  summarise(
    excel_rows = paste(excel_row, collapse = ","),
    n_entries = n(),
    infections = paste(sort(unique(na.omit(infection))), collapse = ","),
    denv_regulation = paste(sort(unique(na.omit(exp_DENV))), collapse = ","),
    studies = paste(unique(citation_exp), collapse = "; "),
    .groups = "drop"
  )

aae_vs_v23 <- aae |>
  classify_vs_v23(v22, v23, label = "aae-mirna") |>
  select(
    status,
    name_aae = name_in, acc_aae = acc_in, aae_seq = seq_in,
    match_type, v23_acc, v23_name, v23_seq, acc_v23_name, acc_v23_seq,
    aae_seq_in_v22 = seq_in_v22, seed_same,
    denv_regulation, infections, n_entries, excel_rows, studies
  ) |>
  arrange(status, name_aae)

write.csv(aae_vs_v23, file.path(out_dir, "aae-mirna-vs-mirbase-v23.csv"),
  row.names = FALSE
)

# DENV subset (up and down): these are the ones that feed target prediction
aae_denv_vs_v23 <- aae_vs_v23 |> filter(str_detect(infections, "denv"))
write.csv(aae_denv_vs_v23, file.path(out_dir, "aae-mirna-denv-vs-mirbase-v23.csv"),
  row.names = FALSE
)

# ==== PART 3: EVERY v23.1 MATURE miRNA -> IS IT IN aae-mirna? ====
# The reverse view, so every miRBase entry can be checked by hand. The table
# only lists miRNAs a reviewed study reported as differentially expressed, so
# most miRBase entries are expected to be absent.
v23_in_aae <- v23 |>
  mutate(
    in_v22 = case_when(
      paste(mat_acc, mat_seq) %in% paste(v22$mat_acc, v22$mat_seq) ~ "yes, same accession and sequence",
      mat_acc %in% v22$mat_acc ~ "accession yes, sequence changed",
      TRUE ~ "no, new in v23"
    ),
    aae_exact_rows = sapply(mat_seq, function(s) {
      paste(aae_rows$excel_row[aae_rows$seq_in %in% s], collapse = ",")
    }),
    aae_exact_names = sapply(mat_seq, function(s) {
      paste(unique(aae_rows$mirna_name[aae_rows$seq_in %in% s]), collapse = "; ")
    }),
    aae_isomir_names = sapply(mat_seq, function(s) {
      hit <- !is.na(aae_rows$seq_in) & aae_rows$seq_in != s &
        (str_detect(aae_rows$seq_in, fixed(s)) | str_detect(s, fixed(coalesce(aae_rows$seq_in, "X"))))
      paste(unique(aae_rows$mirna_name[hit]), collapse = "; ")
    }),
    aae_acc_names = sapply(mat_acc, function(a) {
      paste(unique(aae_rows$mirna_name[aae_rows$acc_mirb %in% a]), collapse = "; ")
    }),
    aae_denv = sapply(mat_seq, function(s) {
      any(aae_rows$seq_in %in% s & aae_rows$infection %in% "denv")
    }),
    in_aae = case_when(
      aae_exact_rows != "" ~ "yes, exact sequence",
      aae_isomir_names != "" ~ "only as an isomiR (length variant)",
      aae_acc_names != "" ~ "only by accession (different sequence)",
      TRUE ~ "no"
    )
  ) |>
  select(
    mat_acc, mat_name, mat_seq, in_v22, in_aae, aae_denv, aae_exact_names,
    aae_exact_rows, aae_isomir_names, aae_acc_names, precursors
  ) |>
  arrange(in_aae, mat_name)

write.csv(v23_in_aae, file.path(out_dir, "aae-mirbase-v23-in-aae-mirna.csv"),
  row.names = FALSE
)

# ==== SUMMARY ====
cat("\n== aae-mirna.csv vs the v3 sheet export (cells that differ) ==\n")
print(check |> select(excel_row, column, mirna_name, csv_value, sheet_value))
cat("\n== aae-mirna entries vs v23.1 (all conditions) ==\n")
print(count(aae_vs_v23, status))
cat("\n== aae-mirna DENV entries vs v23.1 ==\n")
print(count(aae_denv_vs_v23, status, denv_regulation))
cat("\n== Every aae v23.1 mature miRNA: in miRBase v22.1? in aae-mirna? ==\n")
print(count(v23_in_aae, in_v22, in_aae))
