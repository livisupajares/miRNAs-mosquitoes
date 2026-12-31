# 04 - Enrichment and annotation of the predicted targets

This folder takes the predicted targets of the DENV-2 responsive miRNAs of *Aedes aegypti* (aae) and *Aedes albopictus* (aal) and answers one question: which biological processes are enriched among them, and which proteins are behind each process? **What matters most is to know which of these targets might influence immune pathways (or immune-adjacent ones), or endonucleases and mobile elements, in the mosquito against arboviruses.**

The step has five parts: save the ids, download the sequences (UniProt API), run STRING (enrichment) and eggNOG-mapper (annotation) on the web servers, annotate the enriched proteins with the UniProt, UniParc and VectorBase APIs (plus the eggNOG tables), and tidy everything into the final tables. The STRING and eggNOG runs were done by hand on web servers, so they are written down here with their settings. Everything else is a script. Run the scripts from the repository root, because the paths are relative.

Every number in this document comes from a file of the repository (the statistics CSVs, the fused tables or the final tables). The file is named where it matters.

## Contents

1. [The short version](#the-short-version)
2. [Folders and scripts](#folders-and-scripts)
3. [The groups (G1 to G7)](#the-groups-g1-to-g7)
4. [Step by step](#step-by-step)
5. [Settings of the external tools](#settings-of-the-external-tools)
6. [Statistics of the runs](#statistics-of-the-runs)
7. [Output files and columns](#output-files-and-columns)
8. [Things to keep in mind](#things-to-keep-in-mind)
9. [Order to run everything](#order-to-run-everything)

## The short version

<p align="center"><img src="docs/img/01-overview.png" alt="Overview of the enrichment pipeline" width="580"></p>

The flowcharts use the usual symbols: ovals are the start and the end, rectangles are processes (a script), inverted trapezoids are manual steps (the web servers used by hand), parallelograms are data or files, and diamonds are decisions, with the yes / no branches labeled. Dashed shapes are things not done (or not imported) yet. The flowchart sources are in `docs/flowcharts/` (Graphviz `.dot` files). The PNG files are the ones that were rendered and checked.

In words:

1. The ids of the targets are saved in text files, one file per group.
2. The sequences of those ids are downloaded as FASTA files.
3. The FASTA files go to STRING, which gives the enriched terms and the PPI networks (the networks are handled in `scripts/07-ppi-networks/README.md`). At the same time, the FASTA of G1 (all targets) of each species goes to eggNOG-mapper.
4. The STRING tables are fused, expanded to one row per protein and annotated with UniProt, UniParc and VectorBase.
5. Some enriched proteins were never sent to eggNOG, so they were identified, their sequences were downloaded and eggNOG was run a second time only for them.
6. The eggNOG and UniProt annotations are merged and the final tables are written.

## Folders and scripts

All of it is in `scripts/04-enrichment/`.

| Folder | Script | What it does |
| --- | --- | --- |
| `00-save-uniprot-ids` | `00-aae-save-uniprot-ids-txt.R`, `01-aal-save-uniprot-ids-txt.R` | Saves the target ids of each group as `.txt` files (one id per line), plus a manifest and a summary. |
| `01-fetch-sequences-stringdb` | `01-fetch-uniprot-prot-seq.py` | Downloads the sequence of every id from the UniProt REST API. With the argument `eggnog-missing` it does the same for the ids that eggNOG never saw (see step 5). |
| | `02-retry-failed-uniprot-seq.py` | Retries the failed ids. Deleted accessions are asked to UniParc. |
| | `03-dedupe-fasta-records.py` | Checks that records = ids - unresolved ids - duplicates. Removes duplicates only with `--apply`. |
| | `04-split-common-fasta-by-regulation.py` | Builds the `common-up` and `common-down` FASTA files from files already downloaded. |
| | `05-fasta-statistics.py` | Writes the FASTA statistics (records, UniProtKB / UniParc, lengths, before and after deduplication). |
| `02-fetch-prot-names-enriched-processes` | `01-fuse-enrichment-results.R` | Reads the STRING exports and builds one table for the pooled groups and one for the per-miRNA groups, both species together. |
| | `02-prots-enriched-process.R` | Expands every enriched term to one row per protein. |
| | `03-annotation-uniprot.py` | Annotates every distinct protein id with UniProtKB, UniParc and VectorBase. |
| `03-egg-nog-annotations` | `01-clean-annotation.R` | Tidies the columns made by `03-annotation-uniprot.py`. |
| | `02-separate-df-by-species.R` | Splits the tables by species (8 tables) and writes the statistics of the proteins without annotation. |
| | `03-uniprot-ids-txt.R` | Finds the enriched ids that were not in the eggNOG input and writes them as `.txt`. |
| | `04-eggnog-statistics.R` | Stacks the two eggNOG runs of each species and counts how many enriched proteins got an annotation. |
| | `05-merge-eggnog-uniprot-ann.R` | Joins the eggNOG annotation to the 7 datasets. |
| `04-tidying-results` | `01-merging-all-per-mirna.R` | Sorts, cleans and stacks the species. Writes the `final_expanded_ann_*` tables and the annotation statistics. |
| | `02-add-protein-names.R` | Adds the `protein_name` column. Writes the `prot_final_exp_ann_*` tables. |

Where things are saved:

| Content | Folder |
| --- | --- |
| Id lists (`.txt`), manifests and summaries | `results/03-enrichment/01-raw-input-output/input/` |
| FASTA files for STRING and eggNOG | `sequences/04-enrichment/00-stringdb-input/` |
| FASTA files of the ids missing from eggNOG | `sequences/04-enrichment/01-eggnog-input-missing/` |
| STRING exports (`.tsv`) | `results/03-enrichment/02-enrichment-string/` |
| Fused STRING tables | `results/03-enrichment/03-fused-enrichments-by-species/` |
| One row per protein, with UniProt / UniParc / VectorBase annotation | `results/03-enrichment/04-enrich-full-anotation/` |
| eggNOG tables (`.xlsx`, as downloaded) | `databases/04-eggnog-annotation/` |
| eggNOG clean tables, statistics, missing ids | `results/03-enrichment/05-eggnog-annotation/` |
| Merged tables, final tables | `results/03-enrichment/06-tidying-results/` |

## The groups (G1 to G7)

A group is a set of targets sent to STRING as one analysis. The same group name is used in the file names (`g1_aae-all_0.6.tsv`), in the `group` column of the tables and in the folders of the FASTA files.

Two terms used throughout:

- **Up / down**: the miRNA is up- or down-regulated during DENV-2 infection in that species. In aae there are 32 miRNAs (4 up, 28 down). In aal there are 46 (24 up, 22 down). (See `scripts/03-mirna-target-pred/README.md`.)
- **Common miRNAs**: miRNAs that are paired between the two species. The top 10 shared pairs of the pairwise alignment were taken, and the 5 pairs with 0 mismatches in the seed region (nucleotides 2 to 8) were kept. They are miR-10, miR-124, miR-276, miR-281 and miR-2945. Details are in `scripts/02-similarities-mirna-aedes/README.md`. In aae all five common miRNAs are down-regulated. In aal, miR-276-5p, miR-281-3p and miR-2945-3p are up-regulated and miR-10-5p and miR-124 are down-regulated.

| Group | Name | Targets of | `mirna_regulation` | `common_both_species` | Folder of the FASTA / txt |
| --- | --- | --- | --- | --- | --- |
| G1 | All targets | all the miRNAs, up and down together (a shared target counts once) | both | NA | `all/` |
| G2 | Up-regulated | the up-regulated miRNAs | up | NA | `up/` |
| G3 | Down-regulated | the down-regulated miRNAs | down | NA | `down/` |
| G4 | Common | the 5 common miRNAs together | both | yes | `common/` |
| G4a | Common, up | the common miRNAs that are up in that species | up | yes | `common-up/` |
| G4b | Common, down | the common miRNAs that are down in that species | down | yes | `common-down/` |
| G5a | Per miRNA, common, up | one analysis for each common miRNA that is up | up | yes | `per-mirna/<sp>-common-up-per-mirna/` |
| G5b | Per miRNA, common, down | one analysis for each common miRNA that is down | down | yes | `per-mirna/<sp>-common-down-per-mirna/` |
| G6 | Per miRNA, up | one analysis for each up miRNA that is not common | up | no | `per-mirna/<sp>-up-per-mirna/` |
| G7 | Per miRNA, down | one analysis for each down miRNA that is not common | down | no | `per-mirna/<sp>-down-per-mirna/` |

Some details that are easy to forget:

- G1 to G4b are **pooled** (all the targets of the group in one list). G5a to G7 are **per miRNA** (one list for each miRNA). The fused tables are split like this: `all-stringdb.csv` for the pooled groups and `per-mirna-stringdb.csv` for the per-miRNA groups.
- G4 is the union of the targets of the 5 common miRNAs. For aae it is the same list as G4b, because all five are down. That is why aae has no G4a.
- The common miRNAs are not repeated in G6 and G7. Their per-miRNA analyses are G5a and G5b.
- The `common` miRNAs of aal changed from an older version of this analysis because the parameters of the pairwise alignment were changed. The current groups use the current alignment.

How many targets each group has, and how many of those groups had significant enrichment (FDR <= 0.01):

| Group | aae sequences | aal sequences | aae enriched | aal enriched |
| --- | --- | --- | --- | --- |
| G1 | 4,480 | 1,564 | 498 terms | 32 terms |
| G2 | 1,202 | 864 | 304 terms | 15 terms |
| G3 | 3,739 | 1,042 | 457 terms | 33 terms |
| G4 | 824 | 265 | 35 terms | none |
| G4a | no group | 155 | no group | none |
| G4b | 824 | 131 | 35 terms | none |
| G5a | no miRNAs | 3 files | no miRNAs | 1 miRNA (miR-276-5p), 2 terms |
| G5b | 5 files | 2 files | 5 miRNAs, 39 terms | 1 miRNA (miR-124), 1 term |
| G6 | 4 files | 21 files | 4 miRNAs, 324 rows (247 different terms) | 12 miRNAs, 36 terms |
| G7 | 23 files | 20 files | 22 miRNAs, 637 rows (520 different terms) | 9 miRNAs, 18 terms |

("Terms" are the rows of the fused tables with `export_status = exported`. For the per-miRNA groups the same term can appear for several miRNAs, so rows and different terms are both given. "Files" is the number of per-miRNA id lists.)

Groups with no significant enrichment have no STRING export. They are not dropped: the fused table has one row for each of them with `export_status = no export` and the reason in `export_note`.

## Step by step

### Step 0. Save the ids (`00-save-uniprot-ids`)

The input is the output of the target prediction (`results/02-target-prediction/02-add-target-names/`): one row per unique UniProt or UniParc id, with the best miRanda site of each id. The scripts write one `.txt` file per group (the groups above) and per species, one id per line. Each species has a manifest (`aae-ids-manifest.csv`, `aal-ids-manifest.csv`: every file with its group, regulation and miRNA) and a summary (`aae-ids-summary.csv`, `aal-ids-summary.csv`).

Some aae targets have a UniParc id (`UPI...`) and not a UniProt accession, because UniProt deleted the entry. In aae, 2,891 of the 4,483 ids of G1 are UniProt accessions and 1,592 are UniParc ids. All the aal ids are UniProt accessions.

### Step 1. Download the sequences (`01-fetch-sequences-stringdb`)

<p align="center"><img src="docs/img/02-sequences.png" alt="Flowchart of the sequence download" width="430"></p>

`01-fetch-uniprot-prot-seq.py` asks the UniProt REST API for every id. It is slow, around two days for all the groups. `--dry-run` lists the files and ids without downloading anything, and group names given as arguments run only those groups. The ids that failed are retried with `02-retry-failed-uniprot-seq.py`. For deleted accessions the script asks UniParc instead.

`03-dedupe-fasta-records.py` checks that the number of records is the number of ids minus the unresolved ids minus the duplicates. aae lost 3 records in G1 (4,483 ids, 4,480 records), 1 in G2 and 2 in G3. aal lost none.

`04-split-common-fasta-by-regulation.py` is only for the common groups. It copies the FASTA of each common miRNA from the up or down per-miRNA folder and builds `common-up` and `common-down` from them. It does not download anything. It is needed again only if the list of common miRNAs changes.

In the FASTA files of G1, a record that comes from an active entry has a header like `>tr|ACCESSION|NAME`. A record of a deleted entry has a header like `>UPI... status=...`. This matters later, in step 5.

### Step 2. STRING (web server, by hand)

The FASTA file of every group was uploaded to STRING and the enrichment tables were exported as `.tsv`. The files are named `<group>_<species>-<set>_<similarity>.tsv`, for example `g1_aae-all_0.6.tsv` or `g6_aal-miR-87.tsv`. A file with `-imm` in the name has only the immune-related terms of the same analysis (62 complete tables and 12 immune subsets, 74 files in total).

The number at the end is the value of "merge rows by similarity" used in the web server (0.6 or 0.7). It is not the confidence score of the network. G1 aae used 0.6, and G1 aal, G2 aal and G3 aae used 0.7. The other files have no value in their name, so the fused table has `merge_similarity` empty for them.

The settings of STRING are in [Settings of the external tools](#settings-of-the-external-tools).

**The PPI networks.** The same STRING runs also gave the protein-protein interaction networks. Their import and the Cytoscape/NDEx steps are described in `scripts/07-ppi-networks/README.md`.

### Step 3. Fuse, expand and annotate (`02-fetch-prot-names-enriched-processes`)

<p align="center"><img src="docs/img/03-enrichment-annotation.png" alt="Flowchart of enrichment to annotated proteins" width="460"></p>

**01-fuse-enrichment-results.R.** It reads the 74 files, joins each immune subset to its complete file, and adds the metadata of the species and the group (see the columns below). It checks that every immune term is inside its complete file, and that no term is repeated inside a group. Result: `all-stringdb.csv` (1,413 rows: 1,409 terms and 4 placeholder rows) and `per-mirna-stringdb.csv` (1,057 rows).

**02-prots-enriched-process.R.** The STRING tables have the proteins of each term in one cell. This script gives one row per protein of each term, using `matching_proteins_id_network` for the id and the labels. The result is four tables: `full-expanded-all`, `full-expanded-per-mirna`, `immune-expanded-all` and `immune-expanded-per-mirna`. The `immune-` tables have only the terms with `is_immune_non_domain = yes`.

**03-annotation-uniprot.py.** Every distinct protein id is asked once (2,820 ids in total), and the answer is copied to all the rows with that id.

- **UniProtKB REST**: protein name, function, GO biological process, GO molecular function, keywords and sequence similarity. 494 of the 2,820 ids are active.
- **UniParc**: for the ids that UniProt deleted (2,326 of 2,820, `uniprot_status = inactive_deleted`) there is no entry any more. For those, UniParc was used: protein name, the InterPro entries hit by the sequence, and the predicted keywords. These values are predictions, so the column `annotation_from_uniparc` says `yes` when the values came from there (2,127 ids). If a deleted entry was merged into one current accession, that accession is annotated and written in `uniprot_id_current`.
- **VectorBase web service**: product description and gene name for each id. 2,817 of the 2,820 ids have a description. It needs a personal API key. The script reads it only from the environment variable `VEUPATHDB_API_KEY`. The key is never written in the script, the logs or the cache.

The STRING `annotation` column is renamed `annotation_string`.

**03-egg-nog-annotations/01-clean-annotation.R and 02-separate-df-by-species.R.** `01` removes `gene_primary` (almost empty, and most of its values are NCBI Gene numbers, not gene symbols), merges the two protein name columns into `protein_name_uniprot` and puts all the annotation columns next to `annotation_string`. `02` splits the tables by species (8 tables) and counts how many proteins have no annotation at all.

### Step 4. eggNOG-mapper, first run (web server, by hand)

At the same time as STRING, eggNOG-mapper (legacy version) was run on the FASTA of **G1** of each species: `uniprot-aae-miranda-all.fasta` (4,480 sequences) and `uniprot-aal-miranda-all.fasta` (1,564 sequences). G1 was used because it has all the targets of the species, so eggNOG did not have to be run for every group. eggNOG annotates proteins, not groups, so one table per species is enough, and later it is joined by protein id.

The tables came as Excel files in `databases/04-eggnog-annotation/`: `g1_aae_all_eggnog.xlsx` (4,437 rows) and `g1_aal_all_eggnog.xlsx` (1,480 rows). eggNOG does not list the sequences it found no hit for, so the rows are fewer than the sequences.

### Step 5. The enriched proteins that eggNOG never saw (`03-uniprot-ids-txt.R`)

<p align="center"><img src="docs/img/04-eggnog.png" alt="Flowchart of the eggNOG steps" width="600"></p>

Comparing the enriched proteins with the eggNOG input showed that some enriched ids were not in it. `03-uniprot-ids-txt.R` finds them by looking at the headers of the G1 FASTA files: an enriched id counts as already run if its accession is in a header, or its UniParc id (column `uniparc_id`) is.

| | aae | aal |
| --- | --- | --- |
| Enriched ids not in the eggNOG input | 179 | 95 |
| ... not in the list of targets at all (`not_in_target_list`) | 159 | 95 |
| ... in the list of targets, but with no sequence in the FASTA (`in_target_list_not_in_fasta`) | 20 | 0 |
| UniProt status: active / deleted | 48 / 131 | 3 / 92 |

The script writes `aae_missing_eggnog.txt`, `aal_missing_eggnog.txt` and `missing_eggnog_ids.csv` (with the reason and the status of each id) to `results/03-enrichment/05-eggnog-annotation/uniprot_ids_txt/`.

The python script was then used again, with the `eggnog-missing` option, to get their sequences. 5 ids failed the first time. The script was fixed to use the UniParc ids as a hint, and then they downloaded. The FASTA files are in `sequences/04-enrichment/01-eggnog-input-missing/` (`aae_missing_eggnog.fasta`: 179 sequences, `aal_missing_eggnog.fasta`: 95).

Those two files were run through eggNOG-mapper (legacy, same settings). The tables are `g1_aae_all_eggnog_missing.xlsx` (178 rows) and `g1_aal_all_eggnog_missing.xlsx` (95 rows).

### Step 6. eggNOG statistics and merge (`04-eggnog-statistics.R`, `05-merge-eggnog-uniprot-ann.R`)

`04-eggnog-statistics.R` puts the two eggNOG runs of each species one below the other (`output_clean/aae_all_eggnog.csv`, `aal_all_eggnog.csv`). Then it matches each enriched id to a row, in this order:

1. its accession (`uniprot_id`),
2. its UniParc id (`uniparc_id`): deleted accessions were sent to eggNOG as UniParc entries,
3. its current accession (`uniprot_id_current`): renamed accessions.

An id counts as **not annotated** when it has no eggNOG row (`no_eggnog_hit`) or its row has NA in `Description`, `Preferred_name` and `PFAMs` (`row_all_na`). The counts are in the [statistics](#statistics-of-the-runs).

`05-merge-eggnog-uniprot-ann.R` joins the eggNOG columns to each of the datasets by protein id. It also renames `matching_proteins_id_network` to `uniprot_id`, and `cc_function`, `go_p`, `go_f` to `cc_function_uniprot`, `go_p_uniprot`, `go_f_uniprot`. Result: 7 tables in `06-tidying-results/01-uniprot-eggnog/`.

### Step 7. Final tables (`04-tidying-results`)

<p align="center"><img src="docs/img/05-final-tables.png" alt="Flowchart of the final tables" width="430"></p>

**01-merging-all-per-mirna.R** reads the 7 merged tables, sorts each one by `term_description` and then by `false_discovery_rate`, sets `annotation_string` to NA when it only says "Uncharacterized protein" or is a VectorBase-style id, and stacks aae and aal. It prints the annotation statistics in the console and also saves them as CSV in `01-final-expanded-ann/statistics/`.

**02-add-protein-names.R** adds the `protein_name` column right after `uniprot_id`. The name is taken in this order: the STRING label (unless it looks like a VectorBase or UniProt id), then `preferred_name_eggnog`, then the `uniprot_id` itself. The tables are otherwise the same.

## Settings of the external tools

### STRING

The same settings were used for all the groups. STRING version 12.5. Reference: Szklarczyk D, Nastou K, Koutrouli M, Kirsch R, Mehryary F, Hachilif R, et al. The STRING database in 2025: protein networks with directionality of regulation. *Nucleic Acids Res*. 2025;53(D1):D730-7. [doi:10.1093/nar/gkae1113](https://doi.org/10.1093/nar/gkae1113).

| Setting | Value |
| --- | --- |
| Organism | *Aedes aegypti* (taxon 7159) and *Aedes albopictus* (taxon 7160) |
| Network type | Full STRING network |
| Meaning of the edges | Confidence (line thickness shows the strength of the evidence) |
| Active interaction sources | All |
| Minimum required interaction score | 0.400 (medium confidence) |
| Max number of interactors to show | 1st shell: none. 2nd shell: none |
| Disconnected nodes | Hidden |
| FDR stringency | High, 1 percent (FDR <= 0.01 is reported) |
| Background | Whole genome (default) |
| Merge rows by term similarity | 0.6 or 0.7, see step 2 |
| Minimum count in network | 2 |
| Minimum signal | 0.01 |
| Minimum strength | 0.01 |

The network of G1 aae has 1,998 proteins (425 of them without links), 6,839 edges (5,208 expected), an average node degree of 6.85, a clustering coefficient of 0.204 and a PPI enrichment p-value below 1.0e-64. The merged export of G1 aae has 498 terms (252 GO Process, 53 GO Function, 43 GO Component, 37 COMPARTMENTS, 33 STRING clusters, 33 Reactome, 21 UniProt Keywords, 13 InterPro, 10 SMART and 3 KEGG).

The network clustering of STRING used the Leiden algorithm, and only to explore the network, not for the results.

### eggNOG-mapper

Both runs (first run on G1, second run on the missing ids) used the **legacy** web server, eggNOG-mapper v2.1.14 with the eggNOG 5.0 database. The settings, as recorded:

| Setting | Value |
| --- | --- |
| Input type | proteins |
| Search | DIAMOND, sensitive mode, iterative search on |
| Taxonomic scope | auto, inner narrowest |
| E-value / seed ortholog e-value | 0.001 / 0.001 |
| GO evidence | non-electronic |
| Target orthologs | all |
| Report orthologs | yes |
| Output | Excel |

The same settings as an `emapper.py` command (for the aae file; aal is the same with its own file):

```bash
emapper.py -i uniprot-aae-miranda-all.fasta -o query --cpu 10 --itype proteins \
  -m diamond --sensmode sensitive --dmnd_iterate yes --tax_scope auto \
  --tax_scope_mode inner_narrowest --evalue 0.001 --seed_ortholog_evalue 0.001 \
  --go_evidence non-electronic --target_orthologs all --report_orthologs --excel
```

The jobs on the eggNOG-mapper server:

| Run | Job |
| --- | --- |
| aae, all targets | https://eggnog-mapper.cgmlab.org/job/fK63zZHvS6fyFk4cISrMEllZIikFwXpT/ |
| aal, all targets | https://eggnog-mapper.cgmlab.org/job/uZL7PhrDFxK9FUv8o6wMSu9_NKddH7VA/ |
| aae, missing ids | https://eggnog-mapper.cgmlab.org/job/FI1C4l_OkReP1QzaeZaqkdQBA2vedmjy/ |
| aal, missing ids | https://eggnog-mapper.cgmlab.org/job/NHtIah_HPVyp8R-YCZjmPcgu311SWnqQ/ |

The eggNOG terms (GO, KEGG, COG, PFAM, EC and gene names) are transferred from the orthologs inside the automatic taxonomic scope. Each annotation carries a confidence tag.

- eggNOG-mapper (the tool): Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: functional annotation, orthology assignments, and domain prediction at the metagenomic scale. *Mol Biol Evol*. 2021;38(12):5825-9. [doi:10.1093/molbev/msab293](https://doi.org/10.1093/molbev/msab293)
- eggNOG 5.0 (the database): Huerta-Cepas J, Szklarczyk D, Heller D, Hernández-Plaza A, Forslund SK, Cook H, et al. eggNOG 5.0: a hierarchical, functionally and phylogenetically annotated orthology resource based on 5090 organisms and 2502 viruses. *Nucleic Acids Res*. 2019;47(D1):D309-14. [doi:10.1093/nar/gky1085](https://doi.org/10.1093/nar/gky1085)

### UniProt, UniParc and VectorBase

| Service | Use |
| --- | --- |
| UniProtKB REST (`rest.uniprot.org/uniprotkb/<id>`) | Name, function, GO P / F, keywords, similarity. Marks inactive entries (`inactive_deleted`, `inactive_merged`...). |
| UniParc | Only for ids that UniProt deleted and could not annotate through a successor. Values are predictions, flagged with `annotation_from_uniparc`. |
| VectorBase web service (VEuPathDB) | Search of the ids as a list, then the standard transcript report with the product description and gene name. Ids are sent in batches of 100. If an id has more than one value, they go to `annotation_vb_2`, `annotation_vb_3`... |

**About the VectorBase fetch.** VectorBase (VEuPathDB) has no simple "ask one id" call for this, so `03-annotation-uniprot.py` uses its web service the same way the website does. First it saves the ids of a batch as a list in the VectorBase account (`POST /users/current/datasets`, which returns a list number). Then it runs the transcript search `GeneByLocusTag` on that list and reads the standard report (product description and gene name). Every result row is tied back to the id that was sent, through its `input_id`. Each batch leaves one small saved list in the VectorBase account. The API key comes only from `VEUPATHDB_API_KEY`, and is never saved in the files.

The answers of the three services are cached in `results/03-enrichment/04-enrich-full-anotation/output_uniprot_annotation/cache/`, so running the script again does not repeat the requests.

## Statistics of the runs

### FASTA files for STRING

From `sequences/04-enrichment/00-stringdb-input/fasta-statistics-summary.csv` (after removing duplicates):

| Species | Group | Records | UniProtKB | UniParc | Length min / median / max |
| --- | --- | --- | --- | --- | --- |
| aae | all | 4,480 | 1,056 | 3,424 | 36 / 552.5 / 7,160 |
| aae | up | 1,202 | 312 | 890 | 54 / 537.5 / 7,160 |
| aae | down | 3,739 | 840 | 2,899 | 36 / 572 / 4,882 |
| aae | common (= common-down) | 824 | 183 | 641 | 58 / 626 / 4,649 |
| aal | all | 1,564 | 422 | 1,142 | 49 / 405.5 / 5,650 |
| aal | up | 864 | 225 | 639 | 50 / 434.5 / 5,650 |
| aal | down | 1,042 | 281 | 761 | 49 / 418 / 2,836 |
| aal | common | 265 | 67 | 198 | 52 / 422 / 2,499 |
| aal | common-up | 155 | 37 | 118 | 52 / 486 / 2,258 |
| aal | common-down | 131 | 36 | 95 | 52 / 353 / 2,499 |

"UniProtKB" and "UniParc" are the type of header of the record. A UniParc record means the entry was deleted from UniProtKB, which is common in these two species (about 76% of the aae records and 73% of the aal records).

### eggNOG: how many enriched proteins were annotated

From `results/03-enrichment/05-eggnog-annotation/statistics/eggnog-summary.csv`. "Matched by" shows how the enriched id found its eggNOG row.

| Dataset | Enriched ids | By accession | By UniParc id | By current accession | Not annotated | % not annotated |
| --- | --- | --- | --- | --- | --- | --- |
| aae_all | 1,924 | 429 | 1,492 | 1 | 114 | 5.9 |
| aal_all | 888 | 63 | 822 | 0 | 18 | 2.0 |
| aae_per_mirna | 1,191 | 221 | 970 | 0 | 60 | 5.0 |
| aal_per_mirna | 82 | 2 | 80 | 0 | 3 | 3.7 |
| aae_all_immune | 168 | 28 | 140 | 0 | 4 | 2.4 |
| aal_all_immune | 72 | 0 | 72 | 0 | 1 | 1.4 |
| aal_per_mirna_immune | 12 | 0 | 12 | 0 | 1 | 8.3 |

`aae_per_mirna_immune` is empty: no per-miRNA immune term was found in aae. In `aae_all`, 2 ids have no eggNOG row at all, and in `aal_all` 3 (the other not annotated ids have a row with everything NA).

The most common way of matching is by UniParc id, because most of the targets are deleted entries that were sent to eggNOG as UniParc sequences.

### Annotation of the final tables

From `06-tidying-results/02-final-enrichment/01-final-expanded-ann/statistics/annotation-summary.csv`. It counts the proteins (distinct ids) that have no annotation at all in the columns `annotation_string`, `protein_name_uniprot`, `cc_function_uniprot`, `go_p_uniprot`, `go_f_uniprot`, `description_eggnog` and `preferred_name_eggnog`, and the ones with only one of them.

| Dataset | Ids | All NA | Only one annotation |
| --- | --- | --- | --- |
| aae_all | 1,924 | 12 | 121 |
| aal_all | 888 | 0 | 16 |
| aae_per_mirna | 1,191 | 6 | 63 |
| aal_per_mirna | 82 | 0 | 2 |
| aae_all_immune | 168 | 0 | 4 |
| aal_all_immune | 72 | 0 | 0 |
| aal_per_mirna_immune | 12 | 0 | 0 |

(`annotation_from_uniparc`, `interpro_uniprot` and `uniprot_keywords` are left out of this count on purpose.)

### Size of the final tables

| Table | Rows |
| --- | --- |
| `final_expanded_ann_all.csv` | 103,140 (aae 96,047 + aal 7,089 + 4 placeholder rows) |
| `final_expanded_ann_per_mirna.csv` | 18,564 (aae 18,375 + aal 189) |
| `final_expanded_ann_all_immune.csv` | 540 (aae 384 + aal 156) |
| `final_expanded_ann_per_mirna_immune.csv` | 12 (aal only) |

The `prot_final_exp_ann_*` tables have the same number of rows.

### Immune terms found

Terms flagged `is_immune_non_domain = yes` in the fused tables (these leave out the terms that come from InterPro, UniProt Keywords, Pfam and SMART, which describe domains and not processes):

| Group | aae | aal |
| --- | --- | --- |
| G1 | 9 | 3 |
| G2 | 3 | 3 |
| G3 | 11 | 2 |
| G4 / G4b | 2 | none |
| G6 | none | 3 |

The other groups have none.

### Tier classification of the G1 aae analysis
<!--
This analysis is described in the Google Doc "STRINGdb parameters" (the tabs on immune terms), not in the scripts of this folder.-->
This step was done manually. It is summarised here so that the README holds the full method. <!--The supporting files are `immune_related_terms_aae_all_corrected_0.6.csv`, `graph_colour_terms_aae_all.csv` and `metadata_immune_term_files_aae_all.csv`, described in that document.-->

For G1 of aae (corrected network of 1,998 proteins; export of 498 terms with rows merged at similarity >= 0.6) the terms were compared by description with a word list built from the literature: Toll, IMD, JAK-STAT, JNK, RNAi and siRNA, antimicrobial peptides, complement, melanization, phagocytosis, apoptosis, autophagy and general words for immunity and defence. Each term was assigned a tier:

| Tier | Meaning | Use |
| --- | --- | --- |
| A | Pathway or effector with functional antiviral evidence in mosquitoes: STAT signalling, melanization, RNA silencing, MAPK (ERK arm [34], JNK arm [6]), apoptosis, phagocytosis, Notch | Report; Notch is B if a conservative tier is preferred |
| B | Cellular process linked to antiviral defence, but broad or with partial support: JNK cluster (provisional until its member proteins are named), negative regulation of MAPK, actin and phagocytic cup cluster, generic endocytosis | Report JNK (CL:5077) with reservations; the other terms support the A terms |
| C | Looks immune but is structural or non-specific: immunoglobulin-like domains, haemostasis, wounds and stress, transcription by RNA polymerase II | Do not report |
| D | Immune candidates (Hippo, TGF-beta and EGFR) without antiviral evidence in mosquitoes in the literature reviewed | Do not report until the literature is checked |
| E | Dropped from the immune group after the literature review: Wnt signalling (KEGG aag04310, Reactome MAP-3858494) | Enrichment only, no immune assignment |
| P | Post-transcriptional regulation: RNA binding, translational repression, mRNA degradation, P-bodies and granules | Context of the miRNA layer |
| M | Placeholder row for retrotransposons and mobile elements: no enriched term names them | Nothing to colour |

Main findings of that analysis (values of the corrected network; genes / background is the number of proteins of the network with the term over the number of Aedes aegypti background proteins with the term):

| Finding | Main term (genes / background) | FDR |
| --- | --- | --- |
| STAT signalling | GO:1904892 Regulation of receptor signaling pathway via STAT (14 / 28) | 4.1e-5 |
| JNK signalling | CL:5077 JNK cascade (12 / 20) | 2.6e-4 |
| RNA silencing | GO:0016441 Post-transcriptional gene silencing (21 / 71); related GO:0035278 (4 / 4, FDR 3.2e-3) | 1.8e-3 |
| Melanization | GO:0035006 Melanization defense response (16 / 53) | 6.7e-3 |
| Apoptosis | GO:0043065 Positive regulation of apoptotic process (23 / 72); related GO:0042981 (48 / 220, FDR 1.4e-3) | 2.9e-4 |
| Phagocytosis | GO:0006911 Phagocytosis, engulfment (8 / 17) | 6.2e-3 |
| Notch signalling | GO:0008593 Regulation of Notch signaling pathway (20 / 73) | 6.2e-3 |
| MAPK signalling | aag04013 MAPK signaling pathway - fly (23 / 75); related GO:0000165 MAPK cascade (16 / 47, FDR 1.8e-3) | 1.7e-3 |

The tiers of the MAPK, JNK, Notch, apoptosis, phagocytosis and Wnt terms were revised after the literature review of 13 December: MAPK (KEGG aag04013), apoptosis and phagocytosis moved from B to A, the JNK cluster moved from A to a provisional B, Notch moved from D to A (B if conservative) and Wnt was excluded. The tiers of the other terms were not revised and the number of terms per tier was not recounted. Wnt was enriched (KEGG aag04310, 25 / 74, FDR 1.7e-4) but was not kept because the evidence in mosquitoes is limited: the only functional test is the silencing of dishevelled in *Aedes aegypti* infected with Rift Valley fever virus [12], and dishevelled also regulates JNK signalling, so a Wnt effect cannot be separated from a JNK effect; in the same study the relationship was not seen in *Culex tarsalis*; the other mosquito support is transcriptional [11, 33]; and no antiviral study of Wnt in *Drosophila* was found. Evidence from human cells was not considered. Notch (20 / 73, FDR 6.2e-3) was kept because silencing the Notch ligand Delta increased dengue virus infection of the *Ae. aegypti* midgut [30]. Two further studies of the *Ae. aegypti* midgut point to Delta-Notch, one as a hypothesis [31] and one as a correlative rise of transcripts after a second challenge [32], and Notch was enriched among the upregulated genes of DENV-2-infected *Aedes albopictus* C6/36 cells [33]. The evidence is limited to the midgut, two of the three *Ae. aegypti* studies share a first author, and the proposed mechanism is cell regeneration and not direct restriction of the virus. No antiviral study of Notch in *Drosophila* was found. References 12 and 30-33 were read as abstracts.

The Toll (KEGG aag04620) and Reactome apoptosis (MAP-109581) terms that appeared in the first run no longer met FDR <= 0.01 after the network correction and are not reported. The list has no terms for the IMD pathway, antimicrobial peptides, complement, response to virus, defense response or innate immune response. Many targets lack annotation, so the absence does not show that those genes are not targets. G1 pools up- and down-regulated miRNAs, so the enrichment does not indicate direction.

Literature used for the tiers (full references in [References](#references)):

- JAK-STAT against dengue: [4, 5].
- JNK pathway, complement and apoptosis: [6, 9].
- RNA silencing (Dicer-2, siRNA, Argonaute 2): [7-9].
- Phagocytosis and haemocytes: [10].
- MAPK: [6, 11, 12, 34].
- Wnt (excluded) and Notch: [11, 12, 30-33].
- Melanization: [29].
- Toll (not reported after the correction): [13]. IMD: [14].
- General reviews: [15, 16].
- Tier P, miRNAs of Aedes in arbovirus infection: [17-22].
- Tier M, endogenous viral elements, piRNAs and transposable elements: [23-28].

References 11, 13 and 15 are older than five years and are kept as foundational works for their pathway. References 30-32 are also older than five years and are the mosquito studies found for Notch. Reference 29 is a book chapter and is not indexed in PubMed.

## Output files and columns

There is one row per protein of each enriched term, so a term appears many times.

**Final tables** (`06-tidying-results/02-final-enrichment/`):

| Folder | Files | Notes |
| --- | --- | --- |
| `01-final-expanded-ann/` | `final_expanded_ann_all.csv`, `..._per_mirna.csv`, `..._all_immune.csv`, `..._per_mirna_immune.csv` | Both species in the same file. Also `statistics/`. |
| `02-prot-final-exp-ann/` | `prot_final_exp_ann_all.csv`, `..._per_mirna.csv`, `..._all_immune.csv`, `..._per_mirna_immune.csv` | The same tables with the extra column `protein_name`. |

`all` has the pooled groups (G1 to G4b). `per_mirna` has the per-miRNA groups (G5a to G7). The `immune` files have only the terms with `is_immune_non_domain = yes`.

**Columns of the final tables.**

| Column | Meaning |
| --- | --- |
| `species` | *Aedes aegypti* or *Aedes albopictus*. |
| `mirna` | The miRNA (only in the per-miRNA tables). |
| `mirna_regulation` | `up`, `down` or `both`: regulation of the miRNAs of the group. `both` is for the groups that pool up and down miRNAs. |
| `common_both_species` | `yes` if the miRNAs are common to both species (G4 to G5b), `no` for G6 and G7, NA for G1 to G3. |
| `group`, `group_definition` | G1 to G7 and its description (see the table above). |
| `export_status`, `export_note` | `exported`, or `no export` with the reason (placeholder rows of groups without significant enrichment). |
| `term_ID`, `term_description` | The enriched term (GO, KEGG, Reactome, etc.). |
| `observed_gene_count`, `background_gene_count` | Proteins of the group with the term, and proteins of the genome with the term. |
| `strength`, `signal`, `false_discovery_rate` | STRING enrichment values. Only FDR <= 0.01 is kept. |
| `uniprot_id` | The protein id of the STRING network (the accession, also for deleted ones). |
| `protein_name` | Name of the protein (only in `prot_final_exp_ann_*`), see step 7. |
| `matching_proteins_labels_network` | The label that STRING shows for the protein. |
| `annotation_string` | The description that STRING gives. NA when it is "Uncharacterized protein" or a VectorBase-style id. |
| `protein_name_uniprot`, `cc_function_uniprot`, `go_p_uniprot`, `go_f_uniprot` | UniProtKB (or UniParc) name, function, GO process and GO function. |
| `uniprot_keywords`, `cc_similarity`, `interpro_uniprot` | UniProt keywords, "belongs to the ... family", and InterPro entries. |
| `annotation_from_uniparc` | `yes` if the values above came from UniParc (predicted) and not from UniProtKB. |
| `description_eggnog`, `preferred_name_eggnog`, `pfams_eggnog` | eggNOG description, preferred name and PFAM domains. |
| `eggnog_match`, `eggnog_status` | How the id matched its eggNOG row (`accession`, `uniparc_id`...) and if it was annotated. |
| `uniprot_status` | `active`, `inactive_deleted`, `inactive_merged`... or `not_found`. |
| `uniparc_id`, `uniprot_id_current` | UniParc id of a deleted entry, and the accession that was annotated. |
| `annotation_vb`, `gene_name_or_symbol_vb` | VectorBase product description and gene name. `_2`, `_3`... exist when an id has more than one value. |
| `dataset` | The STRING category: GO Biological Process, GO Molecular Function, GO Cellular Component, Subcellular Location (COMPARTMENTS), Local Network Cluster String, KEGG, Reactome, InterPro, SMART, UniProt Keywords, Pfam. |
| `is_immune` | `yes` if the term is in the immune subset (`-imm` file) of the same analysis. |
| `is_immune_non_domain` | `yes` if the term is immune and its `dataset` is not InterPro, UniProt Keywords, Pfam or SMART. |
| `enrichment_method`, `protein_db` | `stringdb` and the version (`STRINGv12.5`). |
| `taxon_id`, `assembly_name`, `stringdb_id` | Species metadata (7159 / 7160). |
| `merge_similarity` | Value of "merge rows by term similarity" used in STRING (0.6 or 0.7, empty if it was not recorded). |

## Things to keep in mind

- **Both species are poorly annotated, *Ae. albopictus* much worse.** *Ae. aegypti* also has many proteins with no name or function, but *Ae. albopictus* is far worse. This shows in the smaller number of enriched terms in *Ae. albopictus*. It is not a failure of the pipeline.
- **Mobile elements.** Terms like reverse transcriptase are kept as possible but not conclusive, because the annotation of these species is incomplete.
- **Deleted UniProt entries.** Most of the targets (2,326 of the 2,820 enriched ids) were deleted from UniProtKB. Their annotation comes from UniParc (predicted) or from eggNOG. This is why there are two flags: `uniprot_status` and `annotation_from_uniparc`.
- **STRING PPI networks** are covered in `scripts/07-ppi-networks/README.md`.

## Order to run everything

From the repository root:

```bash
# 0. ids
Rscript scripts/04-enrichment/00-save-uniprot-ids/00-aae-save-uniprot-ids-txt.R
Rscript scripts/04-enrichment/00-save-uniprot-ids/01-aal-save-uniprot-ids-txt.R

# 1. sequences
python scripts/04-enrichment/01-fetch-sequences-stringdb/01-fetch-uniprot-prot-seq.py
python scripts/04-enrichment/01-fetch-sequences-stringdb/02-retry-failed-uniprot-seq.py
python scripts/04-enrichment/01-fetch-sequences-stringdb/03-dedupe-fasta-records.py --apply
python scripts/04-enrichment/01-fetch-sequences-stringdb/04-split-common-fasta-by-regulation.py
python scripts/04-enrichment/01-fetch-sequences-stringdb/05-fasta-statistics.py

# 2. STRING and eggNOG-mapper (web servers, by hand), see the settings above

# 3. fuse, expand, annotate (needs VEUPATHDB_API_KEY in the environment)
Rscript scripts/04-enrichment/02-fetch-prot-names-enriched-processes/01-fuse-enrichment-results.R
Rscript scripts/04-enrichment/02-fetch-prot-names-enriched-processes/02-prots-enriched-process.R
python scripts/04-enrichment/02-fetch-prot-names-enriched-processes/03-annotation-uniprot.py

# 4. eggNOG
Rscript scripts/04-enrichment/03-egg-nog-annotations/01-clean-annotation.R
Rscript scripts/04-enrichment/03-egg-nog-annotations/02-separate-df-by-species.R
Rscript scripts/04-enrichment/03-egg-nog-annotations/03-uniprot-ids-txt.R
python scripts/04-enrichment/01-fetch-sequences-stringdb/01-fetch-uniprot-prot-seq.py eggnog-missing
# second eggNOG run (web server, by hand) on the missing ids
Rscript scripts/04-enrichment/03-egg-nog-annotations/04-eggnog-statistics.R
Rscript scripts/04-enrichment/03-egg-nog-annotations/05-merge-eggnog-uniprot-ann.R

# 5. final tables
Rscript scripts/04-enrichment/04-tidying-results/01-merging-all-per-mirna.R
Rscript scripts/04-enrichment/04-tidying-results/02-add-protein-names.R
```

`03-dedupe-fasta-records.py` without `--apply` only reports. Use `--apply` only after reading the report. The options of each script are explained in its header.

## References

Vancouver style. Each entry was checked in PubMed (author, title, year and DOI), except reference 29, a book chapter checked through its DOI and publisher records.

1. Szklarczyk D, Nastou K, Koutrouli M, Kirsch R, Mehryary F, Hachilif R, et al. The STRING database in 2025: protein networks with directionality of regulation. Nucleic Acids Res. 2025;53(D1):D730-7. doi:10.1093/nar/gkae1113
2. Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: functional annotation, orthology assignments, and domain prediction at the metagenomic scale. Mol Biol Evol. 2021;38(12):5825-9. doi:10.1093/molbev/msab293
3. Huerta-Cepas J, Szklarczyk D, Heller D, Hernández-Plaza A, Forslund SK, Cook H, et al. eggNOG 5.0: a hierarchical, functionally and phylogenetically annotated orthology resource based on 5090 organisms and 2502 viruses. Nucleic Acids Res. 2019;47(D1):D309-14. doi:10.1093/nar/gky1085
4. Souza-Neto JA, Sim S, Dimopoulos G. An evolutionary conserved function of the JAK-STAT pathway in anti-dengue defense. Proc Natl Acad Sci U S A. 2009;106(42):17841-6. doi:10.1073/pnas.0905006106
5. Jupatanakul N, Sim S, Angleró-Rodríguez YI, Souza-Neto J, Das S, Poti KE, et al. Engineered Aedes aegypti JAK/STAT Pathway-Mediated Immunity to Dengue Virus. PLoS Negl Trop Dis. 2017;11(1):e0005187. doi:10.1371/journal.pntd.0005187
6. Chowdhury A, Modahl CM, Tan ST, Wong Wei Xiang B, Missé D, Vial T, et al. JNK pathway restricts DENV2, ZIKV and CHIKV infection by activating complement and apoptosis in mosquito salivary glands. PLoS Pathog. 2020;16(8):e1008754. doi:10.1371/journal.ppat.1008754
7. Samuel GH, Pohlenz T, Dong Y, Coskun N, Adelman ZN, Dimopoulos G, et al. RNA interference is essential to modulating the pathogenesis of mosquito-borne viruses in the yellow fever mosquito Aedes aegypti. Proc Natl Acad Sci U S A. 2023;120(11):e2213701120. doi:10.1073/pnas.2213701120
8. Dong Y, Dong S, Dizaji NB, Rutkowski N, Pohlenz T, Myles K, et al. The Aedes aegypti siRNA pathway mediates broad-spectrum defense against human pathogenic viruses and modulates antibacterial and antifungal defenses. PLoS Biol. 2022;20(6):e3001668. doi:10.1371/journal.pbio.3001668
9. Dong S, Dimopoulos G. Aedes aegypti Argonaute 2 controls arbovirus infection and host mortality. Nat Commun. 2023;14(1):5773. doi:10.1038/s41467-023-41370-y
10. Cardoso-Jaime V, Tikhe CV, Tavadia M, Dimopoulos G. Aedes aegypti Hemocytes Mediate Antiviral Immunity. Int J Mol Sci. 2025;26(18):8779. doi:10.3390/ijms26188779
11. Behura SK, Gomez-Machorro C, Harker BW, deBruyn B, Lovin DD, Hemme RR, et al. Global cross-talk of genes of the mosquito Aedes aegypti in response to dengue virus infection. PLoS Negl Trop Dis. 2011;5(11):e1385. doi:10.1371/journal.pntd.0001385
12. Smith CB, Hodges NF, Kading RC, Campbell CL. Dishevelled Has Anti-Viral Activity in Rift Valley Fever Virus Infected Aedes aegypti. Viruses. 2023;15(11):2140. doi:10.3390/v15112140
13. Xi Z, Ramirez JL, Dimopoulos G. The Aedes aegypti toll pathway controls dengue virus infection. PLoS Pathog. 2008;4(7):e1000098. doi:10.1371/journal.ppat.1000098
14. Russell TA, Ayaz A, Davidson AD, Fernandez-Sesma A, Maringer K. Imd pathway-specific immune assays reveal NF-κB stimulation by viral RNA PAMPs in Aedes aegypti Aag2 cells. PLoS Negl Trop Dis. 2021;15(2):e0008524. doi:10.1371/journal.pntd.0008524
15. Sim S, Jupatanakul N, Dimopoulos G. Mosquito immunity against arboviruses. Viruses. 2014;6(11):4479-504. doi:10.3390/v6114479
16. Lee WS, Webster JA, Madzokere ET, Stephenson EB, Herrero LJ. Mosquito antiviral defense mechanisms: a delicate balance between innate immunity and persistent viral infection. Parasit Vectors. 2019;12(1):165. doi:10.1186/s13071-019-3433-8
17. Yen PS, Chen CH, Sreenu V, Kohl A, Failloux AB. Assessing the Potential Interactions between Cellular miRNA and Arboviral Genomic RNA in the Yellow Fever Mosquito, Aedes aegypti. Viruses. 2019;11(6):540. doi:10.3390/v11060540
18. Miesen P, Ivens A, Buck AH, van Rij RP. Small RNA Profiling in Dengue Virus 2-Infected Aedes Mosquito Cells Reveals Viral piRNAs and Novel Host miRNAs. PLoS Negl Trop Dis. 2016;10(2):e0004452. doi:10.1371/journal.pntd.0004452
19. Saldaña MA, Etebari K, Hart CE, Widen SG, Wood TG, Thangamani S, et al. Zika virus alters the microRNA expression profile and elicits an RNAi response in Aedes aegypti mosquitoes. PLoS Negl Trop Dis. 2017;11(7):e0005760. doi:10.1371/journal.pntd.0005760
20. She L, Shi M, Cao T, Yuan H, Wang R, Wang W, et al. Wolbachia mediates crosstalk between miRNA and Toll pathways to enhance resistance to dengue virus in Aedes aegypti. PLoS Pathog. 2024;20(6):e1012296. doi:10.1371/journal.ppat.1012296
21. Su J, Wang G, Li C, Xing D, Yan T, Zhu X, et al. Screening for differentially expressed miRNAs in Aedes albopictus (Diptera: Culicidae) exposed to DENV-2 and their effect on replication of DENV-2 in C6/36 cells. Parasit Vectors. 2019;12(1):44. doi:10.1186/s13071-018-3261-2
22. Li Y, Cui C, Ding J, Wang Y, Yun J, Li F, et al. Host serum-circulating flavivirus NS1 co-opts mosquito miRNA processing to suppress early immune defense. Nat Commun. 2026;17(1). doi:10.1038/s41467-026-72631-1
23. Whitfield ZJ, Dolan PT, Kunitomi M, Tassetto M, Seetin MG, Oh S, et al. The Diversity, Structure, and Function of Heritable Adaptive Immunity Sequences in the Aedes aegypti Genome. Curr Biol. 2017;27(22):3511-3519.e7. doi:10.1016/j.cub.2017.09.067
24. Palatini U, Miesen P, Carballar-Lejarazu R, Ometto L, Rizzo E, Tu Z, et al. Comparative genomics shows that viral integrations are abundant and express piRNAs in the arboviral vectors Aedes aegypti and Aedes albopictus. BMC Genomics. 2017;18(1):512. doi:10.1186/s12864-017-3903-3
25. Suzuki Y, Baidaliuk A, Miesen P, Frangeul L, Crist AB, Merkling SH, et al. Non-retroviral endogenous viral element limits cognate virus replication in Aedes aegypti ovaries. Curr Biol. 2020;30(18):3495-506.e6. doi:10.1016/j.cub.2020.06.057
26. Ter Horst AM, Nigg JC, Dekker FM, Falk BW. Endogenous viral elements are widespread in arthropod genomes and commonly give rise to PIWI-interacting RNAs. J Virol. 2019;93(6):e02124-18. doi:10.1128/JVI.02124-18
27. Garambois C, Boulesteix M, Fablet M. Effects of arboviral infections on transposable element transcript levels in Aedes aegypti. Genome Biol Evol. 2024;16(5):evae092. doi:10.1093/gbe/evae092
28. Blair CD. Deducing the role of virus genome-derived PIWI-associated RNAs in the mosquito-arbovirus arms race. Front Genet. 2019;10:1114. doi:10.3389/fgene.2019.01114
29. Nakhleh J, El Moussawi L, Osta MA. The melanization response in insect immunity. Adv Insect Physiol. 2017;52:83-109. doi:10.1016/bs.aiip.2016.11.002
30. Taracena ML, Bottino-Rojas V, Talyuli OAC, Walter-Nuno AB, Oliveira JHM, Angleró-Rodriguez YI, et al. Regulation of midgut cell proliferation impacts Aedes aegypti susceptibility to dengue virus. PLoS Negl Trop Dis. 2018;12(5):e0006498. doi:10.1371/journal.pntd.0006498
31. Serrato-Salas J, Hernández-Martínez S, Martínez-Barnetche J, Condé R, Alvarado-Delgado A, Zumaya-Estrada F, et al. De novo DNA synthesis in Aedes aegypti midgut cells as a complementary strategy to limit dengue viral replication. Front Microbiol. 2018;9:801. doi:10.3389/fmicb.2018.00801
32. Serrato-Salas J, Izquierdo-Sánchez J, Argüello M, Conde R, Alvarado-Delgado A, Lanz-Mendoza H. Aedes aegypti antiviral adaptive response against DENV-2. Dev Comp Immunol. 2018;84:28-36. doi:10.1016/j.dci.2018.01.022
33. Li M, Xing D, Su D, Wang D, Gao H, Lan C, et al. Transcriptome analysis of responses to dengue virus 2 infection in Aedes albopictus (Skuse) C6/36 cells. Viruses. 2021;13(2):343. doi:10.3390/v13020343
34. Liu WQ, Chen SQ, Bai HQ, Wei QM, Zhang SN, Chen C, et al. The Ras/ERK signaling pathway couples antimicrobial peptides to mediate resistance to dengue virus in Aedes mosquitoes. PLoS Negl Trop Dis. 2020;14(8):e0008660. doi:10.1371/journal.pntd.0008660

## Software versions

R 4.6.2. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| dplyr | 1.2.1 |
| purrr | 1.3.0 |
| readr | 2.2.0 |
| readxl | 1.6.0 |
| stringr | 1.6.0 |
| tibble | 3.3.1 |
| tidylog | 1.1.0 |
| tidyr | 1.3.2 |

Python 3.13.2. Package versions are those of `environment.yml` at the root of the repository.

| Python package | Version |
| --- | --- |
| pandas | 2.2.3 |
| requests | 2.32.3 |
| tqdm | 4.67.1 |
