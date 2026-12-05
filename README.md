# miRNAs and their targets in Mosquitoes during DENV-2 infection: Data Wrangling & Analysis Pipeline

This repository contains code that supports a data pipeline for a research project investigating the target prediction of miRNAs up-regulated during DENV-2 infection in *Aedes aegypti* (aae) and *Aedes albopictus* (aal) species of vector mosquitoes.

> This is not a standalone software package — it's a collection of analysis scripts developed during the course of research.

---

## Project Overview
- **Objective**: ...
- **Key questions**: ...
- **Data sources**: 
  - miRBase: for some *Aedes aegypti* miRNA sequences.
  - VectorBase: for *Aedes albopictus* 3'UTR mRNA sequences and names.
  - Ensembl Metazoa: for *Aedes aegypti* 3'UTR mRNA sequences and names.

---
## Repository Structure

```bash
.
├── databases # Databases used in the project
│   ├── 00-mirbase-scrapping
│   ├── 01-isolating-mature-sequences
│   │   ├── aae-mirna.csv # database curation from data mining
│   │   └── aal-mirna.csv # database curation from data mining
│   ├── 02-target-prediction
│   └── 03-enrichment
├── environment.yml
├── miRNAs-mosquitoes.Rproj
├── README.md # You are here! ツ
├── renv
├── renv.lock
├── requirements.txt
├── results # scripts outputs with no fasta files
│   ├── 00-isolating-mature-sequences # .csv files from isolating mature sequences from main database
│   ├── 01-target-prediction
│   └── 02-enrichment
├── scripts
│   ├── 00-mirbase-scrapping
│   ├── 01-isolating-mature-sequences
│   ├── 02-similarities-mirna-aedes
│   ├── 03-mirna-target-pred
│   ├── 04-enrichment
│   ├── functions.R
└── sequences # output fasta files
    ├── 01-isolating-mature-sequences
    ├── 02-similarities-mirna-aedes
    ├── 03-target-prediction
    └── 04-enrichment
        └── 00-stringdb-input # FASTA files for STRING, one folder per group (see Enrichment inputs)
```

## Usage

### Prerequisites
> 💻 This repo has been tested on: MacOS Sequoia 15.5 (M1), and Ubuntu 22.04 LTS (x86-64).

- Python 3.13.2+ and R 4.5.1+
- Tools: `mamba`, `miRanda`, etc.
- Recommended: Use Conda/Mamba with miniforge3 to manage environments

### Setup

```bash
# Clone the repo
git clone https://github.com/livisupajares/miRNAs-mosquitoes.git
cd miRNAs-mosquitoes

# Create environment (if provided)
mamba env create -f environment.yml
```
### Running the Pipeline
The workflow follows these main steps: 

> ⚠️ Details and flowcharts for how each main step was done is included [here]() or in the `/docs` directory. Some steps have been done manually so we want to include how we did them.

#### Enrichment inputs (`scripts/04-enrichment/`)

The predicted targets of the DENV-2-responsive miRNAs are saved as UniProtKB/UniParc id lists (`.txt`, one id per line), their protein sequences are downloaded as FASTA files, and the FASTA files are uploaded to STRING. Run the scripts from the repository root, in this order:

| Step | Script | What it does |
|---|---|---|
| 1 | `00-save-uniprot-ids/00-aae-save-uniprot-ids-txt.R`, `01-aal-save-uniprot-ids-txt.R` | Write the id `.txt` files of each group below, `<sp>-ids-manifest.csv` (every file with its group, regulation and miRNA) and `<sp>-ids-summary.csv` (files and ids per group; also printed in the console). Input: `results/01-target-prediction/02-add-target-names/` |
| 2 | `01-fetch-sequences-stringdb/01-fetch-uniprot-prot-seq.py` | Downloads the sequence of every id (UniProt REST API; takes about two days for all the groups). `python 01-fetch-uniprot-prot-seq.py --dry-run` lists the files and ids without downloading; group names as arguments run only those groups |
| 3 | `01-fetch-sequences-stringdb/02-retry-failed-uniprot-seq.py` | Retries the ids that failed (fallback to UniParc for obsolete accessions) |
| 4 | `01-fetch-sequences-stringdb/03-dedupe-fasta-records.py` | Reports (and with `--apply` removes) duplicated records, and checks that records = ids in the `.txt` file − unresolved ids − duplicates |
| 5 | `01-fetch-sequences-stringdb/04-split-common-fasta-by-regulation.py` | Builds the FASTA files of the common miRNAs divided by regulation from the FASTA files already downloaded (no download, see below) |
| 6 | `01-fetch-sequences-stringdb/05-fasta-statistics.py` | Writes `fasta-statistics-per-file.csv` and `fasta-statistics-summary.csv` (records, UniProtKB / UniParc, lengths, before and after deduplication) |

If you only changed the groups of the common miRNAs, do not run step 2 again: run step 1, then steps 5, 4 (report only) and 6.

**Groups.** Each group is a folder in `results/02-enrichment/01-raw-input-output/input/` (the `.txt` files) and in `sequences/04-enrichment/00-stringdb-input/` (the FASTA files, same structure):

| Group | Folder | Targets of |
|---|---|---|
| All | `all/` | all the up- and down-regulated miRNAs (each id once) |
| Up | `up/` | the up-regulated miRNAs |
| Down | `down/` | the down-regulated miRNAs |
| Common | `common/` | the common miRNAs (top 5, identical seed) |
| Common up | `common-up/` | the common miRNAs that are up-regulated in the species |
| Common down | `common-down/` | the common miRNAs that are down-regulated in the species |
| Per miRNA, up / down | `per-mirna/<sp>-up-per-mirna/`, `per-mirna/<sp>-down-per-mirna/` | one file per miRNA that is not common |
| Per miRNA, common up / down | `per-mirna/<sp>-common-up-per-mirna/`, `per-mirna/<sp>-common-down-per-mirna/` | one file per common miRNA (these miRNAs are not repeated in the up / down per-miRNA folders) |

The pooled folders (`all/`, `up/`, `down/`, `common/`, `common-up/`, `common-down/`) have one file per species. A species with no common miRNA of a regulation has no file for it: in *Ae. aegypti* all five common miRNAs are down-regulated, so it has no `common-up` group and its `common-down` group is the same as `common`.

**Common FASTA files without a new download.** `04-split-common-fasta-by-regulation.py` copies the FASTA file of each common miRNA from the up or down per-miRNA folder, and builds `common-up` and `common-down` from them (a record that is in several miRNA files is written once). It checks that `common-up` + `common-down` have the same records as the `common` FASTA file, and writes `split-common-fasta-report.csv`. With `--prune` it deletes the older copies of the common miRNAs from the per-miRNA up and down folders (txt and FASTA), only if they are identical to the common copy.

## Data Availability
Processed data are in `/sequences` and `/results` directories.

## Citation
If you use this code or data in your work, please cite (manuscript in progress).

## Contact
For questions about the code or data, open an issue or email: [livisu.pajares.r@upch.pe]
