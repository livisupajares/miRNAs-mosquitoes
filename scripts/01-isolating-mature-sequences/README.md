# 01 - Isolating mature sequences

Scripts that take the curated miRNA tables (literature-derived, one row per miRNA per study) and produce the lists and FASTA files of mature miRNA sequences that are used as input for target prediction.

## Scripts

| Script | Purpose |
| --- | --- |
| `cleaning-data-aae.R` | Cleans the *Aedes aegypti* miRNA table and isolates the mature sequences of miRNAs responding to DENV-2 infection (up-regulated, down-regulated, and both). |

## Inputs

Located in `databases/01-isolating-mature-sequences/`:

- `aae-mirna.csv`: *Aedes aegypti* miRNAs with expression data per study (infection, expression direction, citation, etc.).
- `aal-mirna.csv`: *Aedes albopictus* miRNAs with expression data per study.

## Workflow (`cleaning-data-aae.R`)

1. Read `aae-mirna.csv` and prepend `aae-` to every miRNA name.
2. Drop unused columns and rows without a mature sequence (`mat_seq`).
3. Keep only rows where the infection is DENV.
4. Remove duplicated miRNA names (first occurrence is kept).
5. Split the miRNAs into up-regulated and down-regulated sets.
6. Write the sequence tables and FASTA files.

The script has inline comments with the number of unique miRNAs at each step. Update them when the input table changes.

## Outputs

| Location | Files |
| --- | --- |
| `results/00-isolating-mature-sequences/` | `aae_mat_denv_up_seq.csv`, `aae_mat_denv_down_seq.csv`, `aae_mat_denv_up_down_seq.csv` |
| `sequences/01-isolating-mature-sequences/` | `aae_mat_denv_up.fasta`, `aae_mat_denv_down.fasta`, `aae_mat_denv_up_down.fasta` |

The FASTA files are the input of the target prediction step (`scripts/03-mirna-target-pred/`).

## Notes

- **Naming:** miRNA names follow miRBase (v22.1 / v23.1 conventions). For example, `aae-miR-34-5p` is `aae-miR-34-3p` for the mature sequence used, and `aae-miR-999-5p` is `aae-miR-999`.
- **IsomiRs:** Some DENV miRNA sequences are taken as reported in the original study (for example Campbell et al., 2014) and may be isomiRs of the miRBase mature sequence (shifted or trimmed ends). A 5' shift changes the seed region and therefore the predicted targets. A mismatch against miRBase in `scripts/00-mirbase-scrapping/01-diff-mirbasev22-v23.R` is not necessarily an error.
- **Re-running:** If `aae-mirna.csv` changes, re-run the script and update the hard-coded miRNA name lists in the downstream target prediction scripts, then re-run target prediction.
