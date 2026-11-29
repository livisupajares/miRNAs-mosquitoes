# miRBase v22.1 → v23.1 reconciliation

Made by four scripts in `scripts/00-mirbase-scrapping/` (run from the
project root, in this order). Table S1 is only read, never changed.

0. `01-diff-mirbasev22-v23.R`: v22.1 vs v23.1 at the **name** level only (no S1).
1. `02-compare-mirbase-v22-v23.R`: miRBase v22.1 vs v23.1 only (no S1).
2. `03-reconcile-s1-v23.R`: Table S1 (Aedes aegypti) vs miRBase v23.1 (Part 2), and
   `databases/01-isolating-mature-sequences/aae-mirna.csv` (the Aedes aegypti tab of the
   v3 sheet) vs miRBase v23.1 (Part 3). Aedes aegypti only.
   Scripts 04-09 also each repeat their Table S1 steps for aae-mirna.csv
   (Table S1 kept for reference). Order: 03, 04, 05, 09 (S1 and v3 export),
   06, 07, 08, then 10 and 10b (Table S1 copy with the new Aedes aegypti rows).
3. `04-build-aae-mirna-v23.R`: builds `databases/01-isolating-mature-sequences/aae-mirna-v23.csv`.

Shared functions live in `mirbase-helpers.R`.

Matching rule: **mature sequence first** (exact, then containment = isomiR),
accession and normalised name second. A mature product is the pair
(accession, sequence), because one accession can carry two sequences in v23
(MIMAT0014223 is 21 nt on aae-mir-276-1 and 22 nt on aae-mir-276-2).

| File | What it holds |
|---|---|
| `aae-mirbase-v22-vs-v23-names.csv` | Name level: which mature miRNA names are only in v22.1, only in v23.1, or in both, and whether a name that disappeared comes back under another name with the same sequence (script 01) |
| `aae-mirbase-v22-vs-v23-precursors.csv` | Precursor (hairpin) level: unchanged, renamed, hairpin sequence changed, new, removed |
| `aae-mirbase-v22-vs-v23.csv` | Every aae mature miRNA: unchanged, renamed, sequence changed (with seed flag), extra sequence on same accession, new in v23, removed |
| `s1-aae-vs-mirbase-v23.csv` | Every distinct S1 aae entry (name + acc + sequence) mapped to v23, with a `status` to act on and the S1 Excel rows it came from |
| `s1-aae-denv-vs-mirbase-v23.csv` | Same, only entries with DENV evidence (feeds target prediction) |
| `aae-mirna-csv-vs-sheet-v3.csv` | Script 03 Part 3: every cell where `databases/01-isolating-mature-sequences/aae-mirna.csv` differs from the Aedes aegypti tab of the v3 sheet export (2026-11-29: only row 276 `exp_denv_value`, 2.63 vs 2.632) |
| `aae-mirna-vs-mirbase-v23.csv` | Script 03 Part 3: same as `s1-aae-vs-mirbase-v23.csv`, but for every distinct entry of `aae-mirna.csv` (= v3 sheet, Aedes aegypti tab) |
| `aae-mirna-denv-vs-mirbase-v23.csv` | Script 03 Part 3: same, only entries with DENV evidence |
| `../../databases/01-isolating-mature-sequences/aae-mirna-v3-sheet-v23.csv` | Script 04 Part 2: aae-mirna.csv with the v23.1 update applied (same rules and manual decisions as the S1 version `aae-mirna-v23.csv`) |
| `literature-aae-vs-v23-vs-aae-mirna.csv` | Script 05 step (d): every finding from an **aae** paper vs v23.1 and vs aae-mirna.csv (`in_aae_mirna`). 44 aae-mirna rows have no citation; matches to those are flagged "only in rows with no citation (check)" |
| `aae-mirna-v3-cell-notes.csv` | Script 09 run on the v3 sheet export, Aedes aegypti tab only (10 notes) |
| `aae-mirna-new-rows-literature.csv` | Script 06, aae-mirna part: drafted rows in the aae-mirna.csv layout (45 columns) for aae paper findings missing from it |
| `literature-aae-mirna-combined.csv` | Script 07, aae-mirna part: every aae paper finding in aae-mirna.csv columns with its evidence and `aae_mirna_status` |
| `new-v23-mirnas-literature-evidence-aae-mirna.csv` | Script 08, aae-mirna part: new/changed v23 miRNAs vs the aae papers, each finding tagged with its aae-mirna.csv status |
| `TableS1-aae-with-new-literature.xlsx` | Scripts 10 + 10b: copy of Table S1 (metadata + Aedes aegypti sheets of the 2026-11-29 export) with every Aedes aegypti paper miRNA missing from it appended, one row per miRNA per study, filled green; extra columns `is_new`, `needs_manual_revision` (orange when yes), `citation` (Lastname Year), `revision_reason`, `mirna_name_paper`, `sequence_source`, `conditions`, `evidence_locator` |
| `s1-aae-copy-new-rows.csv` | Script 10: the same rows as text (input of 10b) |
| `aae-mirbase-v23-in-s1.csv` | Reverse view: every v23 mature miRNA, whether it was in v22, and whether (and in which S1 Excel rows) it appears in S1 |

## Status values in the S1 files

- `OK: unchanged`, `OK: rename only` – nothing to do except update the name/arm.
- `UPDATE: v23 changed sequence (S1 has v22 seq)` – S1 copied v22; miRBase now
  gives a longer/shorter sequence. Decide which sequence to use.
- `FIX: ...` – accession in S1 is a precursor (MI) or missing.
- `CHECK: ...` – sequence and accession/name disagree, or study sequence is an
  isomiR of the miRBase one. Needs a human look at the original paper.
- `NOT IN miRBase v23` – study-only sequence; the update does not affect it.

## Why the first version of `01-diff-mirbasev22-v23.R` over-reported "new"

The script as first written reported 263 rows as "New in v23 (Not found in
table_s1)". Checking them:

- 173 already existed in miRBase v22.1, so they are not new to miRBase at all.
- 77 of those are in Table S1, just not under DENV infection.
- Only 90 rows (79 distinct mature miRNAs after collapsing duplicate
  precursors) have accessions that are actually new in v23.

Causes: despite its name it never compared v22 against v23 (it built
`aae_mirbase22_final` and then never used it), it compared all of v23 against
**only the DENV rows** of Table S1, it matched on accession or name but never
on sequence, and it did not collapse precursors that share one mature miRNA.

It has since been rewritten so that the three questions live in three scripts
and none of them can be mistaken for another:

| Script | Question | Reads Table S1? |
|---|---|---|
| `01-diff-mirbasev22-v23.R` | which mature miRNA **names** are in v22.1, in v23.1, or in both | no |
| `02-compare-mirbase-v22-v23.R` | what changed at the level of **accession + sequence**, and in the precursors | no |
| `03-reconcile-s1-v23.R` | how **Table S1** (all infections) lines up with v23.1 | yes, read-only |

`01` now writes `aae-mirbase-v22-vs-v23-names.csv`: 61 names unchanged, 11 with
the same name but a different sequence, 92 names only in v22.1 and 169 only in
v23.1 — of which 83 carry a sequence that already existed in v22.1 under
another name, i.e. a rename (`let-7` -> `let-7-5p`), not a new miRNA.

## Literature check against the papers (DENV-2 2026-11-25; ZIKV, CHIKV, Wolbachia 2026-11-26)

Four more scripts, run after the three above (shared code for 06 and 07 is in
`scripts/00-mirbase-scrapping/literature-helpers.R`). They cover all four
infections Table S1 uses: **denv, zika, chikv and wolbachia**. Each finding is
checked against Table S1 for the same study *and the same infection*, and each
drafted row fills its own infection's S1 columns (`exp_DENV` / `exp_ZIKA` /
`exp_CHIKV` / `exp_wolbachia` with their location and cell-line columns). Only
DENV has metric/value/validation columns in Table S1, so for the other three the
paper's fold change and p value stay in the review columns.

4. `05-literature-vs-v23.R`: every finding extracted from the papers in
   the Zotero group *pasantia-upch*, matched to miRBase v23.1 by sequence and
   then checked against Table S1 for the same study and infection.
5. `06-build-s1-literature-tab.R`: drafts the findings that are missing from
   Table S1 as rows in the Table S1 column layout.
6. `07-build-literature-s1-combined.R`: one table with every finding, all
   Table S1 columns filled in, and the study evidence (finding, exact quote,
   locator, source coverage, support). Papers that were read but set aside get
   one row each so the reason stays visible.
7. `08-new-v23-vs-literature.R`: the reverse view, one row per new or changed
   v23 mature product with any paper evidence for it (direct sequence match, or
   candidate by name when the paper gave no arm).

Hand-curated input (one row per study x miRNA x condition, each with a page or
figure locator):

- `databases/00-mirbase-scrapping/literature/paper-de-extract.tsv`
- `databases/00-mirbase-scrapping/literature/su2017-additional-file1-seqs.tsv`
  (sequences from Su et al. 2017 Additional file 1, the Drive copy; the subset
  needed here, not the whole table)
- `databases/00-mirbase-scrapping/literature/study-evidence.tsv` (one row per
  paper: finding, exact quotation, locator, source coverage, support, whether
  it was included or set aside, and what could not be checked)

| File | What it holds |
|---|---|
| `literature-all-vs-v23-vs-s1.csv` | 462 findings from 22 papers across denv, zika, chikv and wolbachia, each with its v23 match, whether that v23 miRNA is new, and whether Table S1 already has it for that study and infection |
| `new-v23-mirnas-literature-evidence.csv` | The reverse view: each of the 97 new or changed v23 mature products, with any paper evidence for it (script 08) |
| `literature-evidence-table.md` | Readable evidence table: each paper with its quote, locator, coverage and support, the visible gaps, the Table S1 rows worth a second look, and the Vancouver reference list |
| `new-v23-vs-papers-summary.md` | Plain-language answer: which new v23 miRNAs the papers support, and what S1 is missing |
| `literature-s1-combined.csv` | **The full table.** 462 findings + 8 set-aside papers. All Table S1 columns first, then `s1_status`, the v23 match, sequence source and coverage, and the study evidence |
| `s1-new-tab-literature.csv` | 204 draft rows in the Table S1 layout for findings S1 does not have, with `curation_status` ADD / CHECK / EXCLUDED and the review columns after the S1 columns |

### Counts per infection (findings, script 07)

| Infection | Papers | Findings | IN S1 | ONLY IN REMOVED | ADD | CHECK | EXCLUDED |
|---|---|---|---|---|---|---|---|
| denv | 9 | 122 | 52 | 15 | 44 | 10 | 1 |
| chikv | 3 | 190 | 133 | 5 | 43 | 9 | 0 |
| wolbachia | 9 | 127 | 40 | 0 | 82 | 5 | 0 |
| zika | 1 | 23 | 12 | 1 | 8 | 2 | 0 |

ADD rows are missing from Table S1 and significant in the paper: 35 distinct
miRNAs for denv, 41 for chikv, 72 for wolbachia and 6 for zika.

Headline: with all four infections in, **three** accessions that are genuinely
new in v23.1 are matched by a paper's own sequence - aae-miR-276-2-5p (Campbell
2014, DENV-2), aae-miR-927-5p (Shrinet 2014, CHIKV) and aae-miR-2796-3p
(Maharaj 2015, CHIKV) - plus six accessions whose sequence changed in v23.
Another 48 new v23 arms are candidates where the paper named a locus but not
the arm. The rest are new to miRBase, not to this literature.

In the other direction, 177 study rows are differentially expressed in a paper
but absent from Table S1 for that study and infection: 154 distinct
miRNA-per-infection entries (35 denv, 41 chikv, 72 wolbachia, 6 zika). The
biggest blocks are Bishop 2022 (44 Wolbachia miRNAs, a study Table S1 does not
have at all), Maharaj 2015 (24 CHIKV saliva miRNAs) and Campbell 2014 (14
DENV-2 miRNAs).

Eight papers were set aside with the reason recorded: Miesen 2016 (nothing
significant after multiple-testing correction), Etebari 2015 (isomiR ratios,
not differential expression), Azlan 2022 (DENV-1), Hess 2011 (no miRNA DE
list), Skalsky 2010 (no infection), Smith 2017 (human cells), Dubey 2019 (no DE
experiment of its own) and Fiorillo 2022 (no significant CHIKV change in saliva
or salivary glands, which contradicts Maharaj 2015). She 2024 was set aside
while this table covered DENV-2 only; it is now included under wolbachia.

### Columns added after the Table S1 columns in `literature-s1-combined.csv`

| Column | Meaning |
|---|---|
| `s1_status` | `IN S1`, `ONLY IN REMOVED`, `ADD` (missing and significant), `CHECK: …` (S1 has a close name), `EXCLUDED: …` (p > 0.05), `STUDY SET ASIDE` |
| `s1_names` | The Table S1 name(s) and sheet that matched, if any |
| `mirna_name_paper`, `direction`, `logFC`, `p` | As printed in the paper |
| `v23_match`, `v23_relation` | `exact` / `isomiR` / `no match` / `name only`, and how the paper sequence differs from v23 |
| `v23_new` | `yes` if the matched v23 miRNA is new in v23; `possible, arm not given (…)` when the paper named only the locus |
| `seq_source`, `sequence_coverage` | Where `mat_seq` came from: `passage retrieved` (paper table), `passage retrieved (paper supplement)`, `guess (another paper's supplement)`, `unavailable` |
| `s1_cell_notes` | Liv's own notes on the Table S1 cells for that study and miRNA, each prefixed with the sheet and cell it came from (script 09); `CHECK PLACEMENT` marks a note that names a different miRNA than the row it sits on |
| `finding`, `exact_quote`, `quote_locator` | Study-level evidence, quoted verbatim from the PDF |
| `source_coverage` | `passage retrieved`, `abstract only` or `unavailable` |
| `study_support`, `finding_support` | `supported`, `contradicted` or `uncertain` (finding-level is `uncertain` when the paper's own p > 0.05) |
| `scope`, `coverage_gap` | `included` or `set aside`, and what could not be checked |

Values from the paper (`exp_denv_value`, `logFC`) are copied as printed. Every
Table S1 column with no information is the text `NA`, as in Table S1.

## Table S1 cell notes (`09-extract-s1-notes.py`, 2026-11-26)

Table S1 carries hand-written notes on individual cells. They hold curation
decisions that exist nowhere else, so they are pulled out into
`s1-cell-notes.csv`, one row per note:

| Column | Meaning |
|---|---|
| `sheet`, `cell`, `row`, `column_letter`, `column_name` | Where the note is |
| `cell_value` | The value the note is attached to |
| `mirna_name`, `acc_mirb`, `species`, `citation_exp`, `doi_exp`, `infection` | That row's context |
| `row_mirna_in_note` | `TRUE` the note names the miRNA of its own row, `FALSE` it names a different one, `NA` it names none |
| `mirnas_named_in_note` | The miRNA names the note text mentions |
| `same_note_on_cells` | Other cells carrying exactly the same note text |
| `note` | The note, verbatim |

137 notes: 63 on the *Aedes albopictus* sheet, 34 on `Aedes aegypti_v23.1`,
23 on *Aedes aegypti* and 17 on *Removed studies*. 75 of them sit on
`mirna_name`, i.e. they are naming decisions.

Source: an .xlsx export of the Google Sheet (`File > Download > Microsoft
Excel`), kept as `databases/00-mirbase-scrapping/table-s1-sheet-export-2026-11-26.xlsx`
so the CSV can be rebuilt. Google Sheets *notes* (the yellow corner) survive
that export and are read here; *threaded comments*, the ones with replies, do
not survive it and are not in this CSV.

**17 notes do not name the miRNA of the row they sit on** (`row_mirna_in_note`
= `FALSE`), and for 11 of them the identical note text is also on another cell.
Four of those pairs look like a copy left behind when the sheet was sorted,
because one of the two cells is the row the note is about:

| Note is about | Sits correctly on | Also sits on |
|---|---|---|
| miR-2945-5p in Campbell 2014 | `Aedes aegypti!B46` (miR-2945-3p) | `B25` (miR-210-5p) |
| miR-34-3p in Campbell 2014 | `B77` (miR-34-5p) | `B44` (miR-2945-3p) |
| let-7 naming | `B182` (let-7) | `B105` (miR-1174-3p) |
| "reported as miR-957 in the paper" | `Aedes albopictus!B162` (miR-957-3p) | `B125` (miR-2940-5p) |

The notes are attached to `literature-s1-combined.csv` and
`s1-new-tab-literature.csv` in an `s1_cell_notes` column, joined on study plus
miRNA (arm and species prefix ignored). A note is never used to change a value:
it is context for whoever reads the row, and a note whose placement is in doubt
is prefixed `CHECK PLACEMENT`.

### What the notes changed in this pass

- **Maharaj et al., 2015 fold changes.** The note on `Aedes aegypti!X6`
  ("As seen in Table 1: Fold Difference 3.0") pointed at a column of the paper
  that was not being used here. Table 1 of Maharaj 2015 does print a *Fold
  Difference* column, but it is library-size normalised (for aae-mir-125 it
  prints 3.0 where the printed read counts give 2.68, a constant ~1.12x), and
  in Tables 2 and 4 it is internally inconsistent (aae-mir-143, 13129 vs 4275
  reads, is printed as 0.8; aal-mir-43a, 2253 vs 1200, as 0.88 while the text
  calls it upregulated). The 161 Maharaj rows therefore keep
  `log2(infected/uninfected)` of the printed read counts, and both the locator
  and the study's `coverage_gap` now say why.
- **Saldaña et al., 2017 miR-1-5p** (`Removed studies!AB4`, "Log2FC: 2.148,
  p < 0.05 at 7 days post infection") agrees with the extracted row
  (logFC 2.148), so that finding is confirmed from two directions.
- **miR-927 / miR-2796 / mir-309.** Two notes (`Aedes albopictus!B118` on Liu
  2015, `B76` on Shrinet 2014) record that the paper's "miR-927" was filed as
  miR-2796-3p, and that Shrinet's only miR-2796 reference is to *Bombyx mori*
  bmo-miR-2796. Sequence matching here independently put Shrinet's "miR-927a"
  on the new v23 accession aae-miR-927-5p and Maharaj's novel "mir-309" on the
  new aae-miR-2796-3p. The three names sit on two loci; which S1 entry each
  belongs to is a call for Liv, not for a script.
