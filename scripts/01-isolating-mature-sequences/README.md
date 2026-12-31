---
output:
  pdf_document: default
  html_document: default
---
# 01 - Isolating mature sequences

Scripts that take the curated miRNA tables (literature-derived, one row per miRNA per study) and produce the lists and FASTA files of mature miRNA sequences that are used as input for target prediction.

## Scripts

| Script | Purpose |
| --- | --- |
| `cleaning-data-aae.R` | Cleans the *Aedes aegypti* miRNA table and isolates the mature sequences of miRNAs responding to DENV-2 infection (up-regulated, down-regulated, and both). |
| `cleaning-data-aal.R` | Cleans the *Aedes albopictus* miRNA table and isolates the mature sequences of miRNAs responding to DENV-2 infection (up-regulated, down-regulated, and both). |

## Inputs

Located in `databases/01-isolating-mature-sequences/`:

- `aae-mirna.csv`: *Aedes aegypti* miRNAs with expression data per study (infection, expression direction, citation, etc.).
- `aal-mirna.csv`: *Aedes albopictus* miRNAs with expression data per study.

## Curation of the input tables

Each miRNA is recorded as a separate entry for every unique combination of study, biological condition, tissue or cell type and infection status. A miRNA reported in more than one study, or under different conditions (for example DENV-2 infection in midguts versus whole mosquitoes, or different developmental stages), has several entries. The entries keep the miRNA name, species, reference, experimental design, tissue or cell line, infection agent, direction of regulation and supporting evidence. Inclusion or exclusion is therefore decided for each piece of evidence and not for the miRNA as a whole.

Inclusion and exclusion criteria for DENV-2-associated miRNAs (as described in the manuscript Methods):

- The miRNAs reported as differentially expressed during DENV-2 infection in Xu et al. [1] were checked in the corresponding publications (status and direction of regulation).
- A study is included if it (i) used *Aedes* mosquitoes or mosquito-derived cell lines infected with DENV-2, (ii) specified the tissue or cell line analyzed, and (iii) provided evidence of differential expression.
- RNA-Seq studies must report |log2FC| >= 1 (a few applied stricter thresholds, for example |log2FC| >= 2). RT-qPCR studies must compare DENV-2-infected samples directly with uninfected controls under matched conditions.
- A study is excluded if its read counts are extremely low without orthogonal validation, or if its expression levels are missing or inconsistent with the values reported by Xu et al. [1].

## Workflow

### `cleaning-data-aae.R`

1. Read `aae-mirna.csv` and prepend `aae-` to every miRNA name.
2. Drop unused columns and rows without a mature sequence (`mat_seq`).
3. Keep only rows where the infection is DENV.
4. Remove duplicated miRNA names (first occurrence is kept).
5. Split the miRNAs into up-regulated and down-regulated sets.
6. Clean the sequences (remove numbers, hyphens and spaces).
7. Write the sequence tables and FASTA files.

### `cleaning-data-aal.R`

1. Read `aal-mirna.csv` and prepend `aal-` to every miRNA name.
2. Drop unused columns and rows without a mature sequence (`mat_seq`).
3. Keep only rows where the infection is DENV.
4. Identify miRNAs reported as both up- and down-regulated (`problematic_mirnas`) and exclude them, because their direction of change is ambiguous.
5. Split the remaining miRNAs into up-regulated and down-regulated sets, keeping the first row per miRNA name. The combined set is the two sets together.
6. Replace `T` with `U` in the sequences.
7. Write the sequence tables and FASTA files.

Both scripts have inline comments with the number of unique miRNAs at each step. Update them when the input table changes.

## Outputs

| Location | Files |
| --- | --- |
| `results/00-isolating-mature-sequences/` | `aae_mat_denv_up_seq.csv`, `aae_mat_denv_down_seq.csv`, `aae_mat_denv_up_down_seq.csv`, `aal_mat_denv_up_seq.csv`, `aal_mat_denv_down_seq.csv`, `aal_mat_denv_up_down_seq.csv` |
| `sequences/01-isolating-mature-sequences/` | `aae_mat_denv_up.fasta`, `aae_mat_denv_down.fasta`, `aae_mat_denv_up_down.fasta`, `aal_mat_denv_up.fasta`, `aal_mat_denv_down.fasta`, `aal_mat_denv_up_down.fasta` |

The FASTA files are the input of the target prediction step (`scripts/03-mirna-target-pred/`).

## Notes

- **Naming (*Ae. aegypti*):** miRNA names follow miRBase (v23.1 conventions). For example, `aae-miR-34-5p` is `aae-miR-34-3p` for the mature sequence used, and `aae-miR-999-5p` is `aae-miR-999`.
- **Naming (*Ae. albopictus*):** There are no *Ae. albopictus* miRNAs in miRBase. Names and mature sequences in `aal-mirna.csv` are used as reported in the source studies, so they may not follow miRBase conventions (for example, names without an arm suffix).
- **IsomiRs:** Some DENV miRNA sequences are taken as reported in the original study (for example Campbell et al., 2014) and may be isomiRs of the miRBase mature sequence (shifted or trimmed ends). A 5' shift changes the seed region and therefore the predicted targets. A mismatch against miRBase is not necessarily an error: the sequences reported in the original papers can differ from the miRBase mature sequence by a shifted or trimmed end.
- **Ambiguous miRNAs (*Ae. albopictus*):** miRNAs reported as both up- and down-regulated in DENV studies are excluded from every output of `cleaning-data-aal.R`.
- **Re-running:** If `aae-mirna.csv` or `aal-mirna.csv` changes, re-run the matching script and update the hard-coded miRNA name lists in the downstream target prediction scripts, then re-run target prediction.

## Software versions

R 4.6.2. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| dplyr | 1.2.1 |
| tidylog | 1.1.0 |

## Sources
1. Xu TL, Sun YW, Feng XY, Zhou XN, Zheng B. Development of miRNA-based approaches to explore the interruption of mosquito-borne disease transmission. Front Cell Infect Microbiol. 2021;11:665444. doi:10.3389/fcimb.2021.665444
