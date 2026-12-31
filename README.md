# Targets of DENV-2-responsive miRNAs in *Aedes aegypti* and *Aedes albopictus*: prediction, enrichment and networks

This repository contains the code and the results of a project on the predicted targets of miRNAs that respond to DENV-2 infection in the vector mosquitoes *Aedes aegypti* (aae) and *Aedes albopictus* (aal). The pipeline goes from the curated miRNA tables to target prediction, functional enrichment and protein networks.

> This is not a standalone software package. It is a collection of analysis scripts developed during the research. Each step has its own README with the methods, parameters and results.

---

## Project overview

- **Objective**: to predict the targets of the up- and down-regulated miRNAs of each species, to find which biological processes are enriched among them, and to identify which targets might influence immune (or immune-adjacent) pathways, endonucleases or mobile elements in the mosquito against arboviruses.
- **Species**: *Aedes aegypti* (aae) and *Aedes albopictus* (aal). The miRNAs shared by both species are called common miRNAs (5 pairs with 0 mismatches in the seed region, see `scripts/02-similarities-mirna-aedes/README.md`).
- **Data sources**:
  - Literature: curated tables of the miRNAs reported as differentially expressed during DENV-2 infection (`databases/01-isolating-mature-sequences/`).
  - miRBase: hairpin table of *Ae. aegypti* (`databases/00-mirbase-scrapping/`) and miRNA names. *Ae. albopictus* has no entries in miRBase.
  - Ensembl Metazoa: *Ae. aegypti* 3'UTR sequences, transcript names and UniProt ids.
  - VectorBase: *Ae. albopictus* transcript names and UniProt ids.
  - UniProt, STRING and eggNOG-mapper: protein sequences, enrichment and annotation.

---

## Pipeline

<p align="center"><img src="docs/img/00-pipeline.png" alt="Flowchart of the pipeline" width="620"></p>

Rectangles are scripts, inverted trapezoids are manual steps done on a web server or in an application, and parallelograms are data or files. The source of the flowchart is `docs/flowcharts/00-pipeline.dot` (Graphviz). It was rendered with `dot -Tpng -Gdpi=150 docs/flowcharts/00-pipeline.dot -o docs/img/00-pipeline.png`. The curated miRNA tables come from a manual literature check: the miRNAs reported by Xu et al. (2021) and the studies it cites were checked one by one (see the [01 README](scripts/01-isolating-mature-sequences/README.md)). The dashed arrow marks a second manual check: the miRBase table of `00-mirbase-scrapping` was compared by hand with the curated tables, and no later script reads it.

| Step | Folder | What it does | Main results |
| --- | --- | --- | --- |
| 00 | [`scripts/00-mirbase-scrapping/`](scripts/00-mirbase-scrapping/README.md) | Scrapes the hairpin metadata of one organism from miRBase. | `databases/00-mirbase-scrapping/` |
| 01 | [`scripts/01-isolating-mature-sequences/`](scripts/01-isolating-mature-sequences/README.md) | Isolates the mature sequences of the up- and down-regulated miRNAs from the curated tables. | `results/00-isolating-mature-sequences/`, `sequences/01-isolating-mature-sequences/` |
| 02 | [`scripts/02-similarities-mirna-aedes/`](scripts/02-similarities-mirna-aedes/README.md) | Finds the miRNAs shared by both species (global pairwise alignment, seed check, sensitivity analysis). | `results/01-similarities-mirna-aedes/`, `sequences/02-similarities-mirna-aedes/` |
| 03 | [`scripts/03-mirna-target-pred/`](scripts/03-mirna-target-pred/README.md) | Predicts the targets with miRanda (miRNAconsTarget web server), filters and divides them by regulation, and adds UniProt/UniParc ids. | `results/02-target-prediction/`, `databases/02-target-prediction/`, `sequences/03-target-prediction/` |
| 04 | [`scripts/04-enrichment/`](scripts/04-enrichment/README.md) | Saves the ids per group, downloads the sequences, runs STRING and eggNOG-mapper, annotates the enriched proteins and writes the final tables. | `results/03-enrichment/`, `sequences/04-enrichment/`, `databases/04-eggnog-annotation/` |
| 05 | [`scripts/05-target-networks/`](scripts/05-target-networks/README.md) | Builds the immune networks and the functional categories of the proteins for Cytoscape. | `results/04-target-networks/` |
| 06 | [`scripts/06-lollipop-charts/`](scripts/06-lollipop-charts/README.md) | Draws the FDR of the immune enriched terms, one chart per group. | `results/05-lollipop-charts/`, `figures/fdr-plots/` |
| 07 | [`scripts/07-ppi-networks/`](scripts/07-ppi-networks/README.md) | Prepares the STRING node lists for the PPI networks in Cytoscape. | `results/06-ppi-network/` |

The number of a results folder is not always the number of its script folder, because the results folders were renumbered. Each script README gives the folder of its results. Some steps were done by hand on web servers (miRNAconsTarget, STRING, eggNOG-mapper) or in Cytoscape. The settings used are written in the README of the step.

---

## Repository structure

```bash
.
├── databases # Databases used in the project
│   ├── 00-mirbase-scrapping
│   ├── 01-isolating-mature-sequences
│   │   ├── aae-mirna.csv # database curation from data mining
│   │   └── aal-mirna.csv # database curation from data mining
│   ├── 02-target-prediction # raw miRanda output and lookup tables
│   ├── 03-enrichment # STRING annotations and id mappings
│   └── 04-eggnog-annotation # eggNOG-mapper tables, as downloaded
├── docs
│   ├── flowcharts # Graphviz sources of the pipeline flowchart
│   └── img
├── environment.yml
├── figures
│   └── fdr-plots # FDR lollipop charts (step 06)
├── miRNAs-mosquitoes.Rproj
├── README.md # You are here! ツ
├── renv
├── renv.lock
├── results # scripts outputs with no fasta files
│   ├── 00-isolating-mature-sequences
│   ├── 01-similarities-mirna-aedes
│   ├── 02-target-prediction
│   ├── 03-enrichment
│   ├── 04-target-networks
│   ├── 05-lollipop-charts
│   └── 06-ppi-network
├── scripts
│   ├── 00-mirbase-scrapping
│   ├── 01-isolating-mature-sequences
│   ├── 02-similarities-mirna-aedes
│   ├── 03-mirna-target-pred
│   ├── 04-enrichment
│   ├── 05-target-networks
│   ├── 06-lollipop-charts
│   ├── 07-ppi-networks
│   ├── not-used # scripts of earlier versions of the analysis
│   └── functions.R
└── sequences # output fasta files
    ├── 01-isolating-mature-sequences
    ├── 02-similarities-mirna-aedes
    ├── 03-target-prediction
    ├── 04-enrichment
    │   └── 00-stringdb-input # FASTA files for STRING, one folder per group (see Enrichment inputs)
    └── 05-ppi
```

---

## Usage

### Prerequisites
> 💻 This repo has been tested on: MacOS Sequoia 15.5 (M1), and Ubuntu 22.04 LTS (x86-64).

- Python 3.13.2 (`environment.yml`) and R 4.6.2 with Bioconductor 3.24 (`renv.lock`).
- Recommended: Conda/Mamba with miniforge3 to manage the Python environment, and RStudio to open the R project.
- Command-line tool: `seqkit` 2.10.1 (installed by `environment.yml`).
- Web servers and applications used by hand: miRNAconsTarget (miRanda), STRING v12.5, eggNOG-mapper v2.1.14, Cytoscape v3.10.5 with stringApp v2.2.0 and yFiles v1.2. The settings are in the READMEs of steps 03, 04 and 07.
- Optional: Graphviz, to render the flowcharts.

The versions of the R and Python packages used by each step are listed at the end of its README.

### Setup

```bash
# Clone the repo
git clone https://github.com/livisupajares/miRNAs-mosquitoes.git
cd miRNAs-mosquitoes

# Python environment (miRNA-aedes)
mamba env create -f environment.yml
mamba activate miRNA-aedes
```

```r
# R packages: open miRNAs-mosquitoes.Rproj in RStudio, then
renv::restore()
```

All the scripts are run from the repository root, because the paths are relative.

### Running the pipeline

Run the steps in the order of the table above. Each README gives the order of its own scripts, the inputs and the outputs. The part of step 04 that prepares the inputs of STRING is summarised here.

#### Enrichment inputs (`scripts/04-enrichment/`)

The predicted targets of the DENV-2-responsive miRNAs are saved as UniProtKB/UniParc id lists (`.txt`, one id per line), their protein sequences are downloaded as FASTA files, and the FASTA files are uploaded to STRING. The scripts are run from the repository root, in this order:

| Step | Script | What it does |
|---|---|---|
| 1 | `00-save-uniprot-ids/00-aae-save-uniprot-ids-txt.R`, `01-aal-save-uniprot-ids-txt.R` | Write the id `.txt` files of each group, `<sp>-ids-manifest.csv` (every file with its group, regulation and miRNA) and `<sp>-ids-summary.csv` (files and ids per group; also printed in the console). Input: `results/02-target-prediction/02-add-target-names/` |
| 2 | `01-fetch-sequences-stringdb/01-fetch-uniprot-prot-seq.py` | Downloads the sequence of every id (UniProt REST API; takes about two days for all the groups). `python 01-fetch-uniprot-prot-seq.py --dry-run` lists the files and ids without downloading; group names as arguments run only those groups |
| 3 | `01-fetch-sequences-stringdb/02-retry-failed-uniprot-seq.py` | Retries the ids that failed (fallback to UniParc for obsolete accessions) |
| 4 | `01-fetch-sequences-stringdb/03-dedupe-fasta-records.py` | Reports (and with `--apply` removes) duplicated records, and checks that records = ids in the `.txt` file − unresolved ids − duplicates |
| 5 | `01-fetch-sequences-stringdb/04-split-common-fasta-by-regulation.py` | Builds the FASTA files of the common miRNAs divided by regulation from the FASTA files already downloaded (no download, see below) |
| 6 | `01-fetch-sequences-stringdb/05-fasta-statistics.py` | Writes `fasta-statistics-per-file.csv` and `fasta-statistics-summary.csv` (records, UniProtKB / UniParc, lengths, before and after deduplication) |

If only the groups of the common miRNAs changed, step 2 is not run again: run step 1, then steps 5, 4 (report only) and 6.

**Groups.** Each group is a folder in `results/03-enrichment/01-raw-input-output/input/` (the `.txt` files) and in `sequences/04-enrichment/00-stringdb-input/` (the FASTA files, same structure). The groups (G1 to G7) and their sizes are described in [`scripts/04-enrichment/README.md`](scripts/04-enrichment/README.md).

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

---

## Data Availability
Processed data are in the `/sequences`, `/results` and `/figures` directories.

## Citation
Manuscript in progress.

## Contact
For questions about the code or data, open an issue or email: [livisu.pajares.r@upch.pe]
