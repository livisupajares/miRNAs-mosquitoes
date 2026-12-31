# 03 - miRNA target prediction

Scripts that predict the targets of the DENV-responsive miRNAs of *Aedes aegypti* (aae) and *Aedes albopictus* (aal), divide them by regulation and add UniProt/UniParc ids. The input is the set of mature miRNA sequences isolated in `scripts/01-isolating-mature-sequences/` and the shared miRNAs found in `scripts/02-similarities-mirna-aedes/`. The output feeds `scripts/04-enrichment/`.

Every number in this document comes from the CSV files listed under [Outputs](#outputs). Run all scripts from the repository root, because the paths are relative.

## Workflow

<p align="center"><img src="docs/img/01-workflow.png" alt="Flowchart of the miRNA target prediction" width="620"></p>

Ovals are the start and the end, rectangles are scripts, inverted trapezoids are manual steps (the web server used by hand) and parallelograms are data or files. The source of the flowchart is `docs/flowcharts/01-workflow.dot` (Graphviz). It was rendered from this folder with `dot -Tpng -Gdpi=150 docs/flowcharts/01-workflow.dot -o docs/img/01-workflow.png`.

The positive control (`00-control-add-target-names/control-add-target-names.R`, two human miRNAs: hsa-miR-548ba and hsa-let-7b-5p) is not part of the workflow. It was run only to test the miRNAconsTarget server (miRanda algorithm), and its output is not used by any later step.

## Scripts

| Script | Purpose |
| --- | --- |
| `00-control-add-target-names/control-add-target-names.R` | Positive control. Adds gene names and UniProt ids (biomaRt) to the miRanda predictions of two human miRNAs with experimentally validated targets (hsa-miR-548ba: LIFR, PTEN, NEO1, SP110; hsa-let-7b-5p: CDC25A, BCL7A) and checks their energy and score. |
| `01-divide-up-down/00-fetch-aae-3-utr.R` | Downloads the 3'UTR sequences of *Ae. aegypti* from Ensembl Metazoa (biomaRt), removes entries without a sequence and writes them as FASTA with `df_2_fasta()`. |
| (web server) | miRNAconsTarget, see [Target prediction](#target-prediction-with-mirnaconstarget). |
| `01-divide-up-down/01-divide-up-down.R` | Filters the miRanda output by energy and score, labels each miRNA as up- or down-regulated, divides the targets into up, down and common groups, and also by individual miRNA. Adds `gene_id` to every row. |
| `02-aae-add-target-names/01-fetch-aae-uniprot.R` | Downloads the gene, transcript, UniProt and UniParc ids of *Ae. aegypti* from Ensembl Metazoa. UniParc ids fill the rows that have no UniProt id. |
| `02-aae-add-target-names/02-aae-add-target-names.R` | Adds UniProt/UniParc ids to the up, down and common targets of *Ae. aegypti*, per group and per miRNA, and writes statistics. |
| `03-aal-add-target-names/00-aal-add-target-names.R` | Same for *Ae. albopictus*, using the VectorBase transcript table. |
| `functions-add-target-names.R` | Functions shared by the two add-target-names scripts (lookup tables, merge, best site per id, statistics, export). |

## Target prediction with miRNAconsTarget

The targets were predicted with the **miRNAconsTarget** web server of sRNAtoolbox (https://arn.ugr.es/srnatoolbox/amirconstarget/), using the miRanda algorithm. One run per species was made with the up- and down-regulated miRNAs together. Up/down labels are assigned afterwards in R.

| | *Ae. aegypti* | *Ae. albopictus* |
| --- | --- | --- |
| miRNA input | `sequences/01-isolating-mature-sequences/aae_mat_denv_up_down.fasta` (32 miRNAs: 4 up, 28 down) | `sequences/01-isolating-mature-sequences/aal_mat_denv_up_down.fasta` (46 miRNAs: 24 up, 22 down) |
| 3'UTR input | Uploaded: `sequences/03-target-prediction/aae_3utr.fasta` (27,624 sequences from `00-fetch-aae-3-utr.R`), because the server has no *Ae. aegypti* 3'UTR database | Built-in *Ae. albopictus* 3'UTR database of the server (`Aedes_albopictus3p_UTR.fa`, according to `aal-conf.json`) |
| Raw output used | `databases/02-target-prediction/00-miRNAconsTarget/aae-up-down/aae-miranda.txt` | `databases/02-target-prediction/00-miRNAconsTarget/aal-up-down/aal-miranda.txt` |

Parameters entered in the server (miRanda):

```
-sc 140 -en 1.0 -scale 4.0 -go -4.0 -ge -9.0
```

| Parameter | Value | Meaning |
| --- | --- | --- |
| `-sc` | 140 | Minimum alignment score of a hit. |
| `-en` | 1.0 | Energy threshold in kcal/mol. A hit is kept when its energy is below this value, so +1.0 keeps practically every hit. The energy filter is applied later in R. |
| `-scale` | 4.0 | Scaling of the complementarity score in the seed region (5' end of the miRNA). |
| `-go` / `-ge` | -4.0 / -9.0 | Gap open and gap extension penalties. |

Notes for the Methods section:

- The server developer reported these values as the miRanda defaults. The string above is the `parameter_string` recorded in the `conf.json` that the server wrote for each run (program `MIRANDA`). Both runs have the same string. The files are saved next to the raw output as `aae-conf.json` (pipeline `6NBZCH2DN4TIM4S`) and `aal-conf.json` (pipeline `E6BD350T20NDBV1`). The `miranda.txt` files have no header, only the column names.
- Every raw hit has a score of at least 140, so the score filter in R changes nothing. The energy filter is the one that removes hits.
- The energy filter of -20 kcal/mol was applied in R (`01-divide-up-down.R`) with `energy <= -20`. More negative energy means a stronger predicted site, so a hit with -22 is kept and one with -18 is removed.

The raw file is tab separated, one row per hit:

| Column | Description |
| --- | --- |
| `microRNA` | miRNA name (`aae-miR-34-5p`, `aal-miR-1767`). |
| `mRNA` | Target transcript id of VectorBase. *Ae. aegypti*: `AAEL019426-RE`. *Ae. albopictus*: `AALF011532-RA.1` (with a version suffix). |
| `energy` | Free energy of the miRNA-target duplex, in kcal/mol. More negative is stronger. |
| `targetStart` | Start position of the site in the 3'UTR sequence. |
| `targetEnd` | End position of the site in the 3'UTR sequence. |
| `score` | miRanda alignment score. Higher is better. |

## Counting convention

All outputs use the same four counts. They are nested, so sites >= transcripts >= genes.

| Term | Meaning | Example |
| --- | --- | --- |
| Site | One miRanda hit: one miRNA on one transcript at one position. One row of the raw and divided files. | |
| Transcript | One VectorBase transcript id, which is what miRanda reports as the target. | `AAEL019426-RE` |
| Gene | The VectorBase gene id. One gene can have several transcripts (`-RC`, `-RD`, `-RE`), so it is counted once. | `AAEL019426` |
| Id | One UniProt or UniParc accession. UniParc ids start with `UPI`. One transcript can map to several ids. | `Q16M19`, `UPI000B77A70C` |

Transcripts are not removed when they belong to the same gene; the `gene_id` column and the gene counts are there so that a gene with three transcripts is not counted three times. In the same way, several ids of one transcript come from the same VectorBase id, so they are not independent targets. The statistics tables count them separately (see [Statistics columns](#statistics-columns)).

*Ae. albopictus* has one transcript per gene (`-RA.1`), so its transcript and gene counts are equal.

## Results summary

### Filtering funnel

| Step | *Ae. aegypti* | *Ae. albopictus* |
| --- | ---: | ---: |
| miRNAs submitted | 32 | 46 |
| Raw hits (sites) | 113,669 | 15,754 |
| Transcripts with a hit | 19,780 | 3,536 |
| Genes with a hit | 8,852 | 3,536 |
| Sites with energy <= -20 kcal/mol (score >= 140) | 6,792 | 2,303 |
| Transcripts after the filter | 4,910 | 1,115 |
| Genes after the filter | 1,760 | 1,115 |
| miRNAs with at least one site after the filter | 32 | 46 |

The energy filter keeps 6.0% of the raw *Ae. aegypti* sites and 14.6% of the raw *Ae. albopictus* sites.

### Targets by group

The common group holds the miRNAs shared between the two species that have an identical seed (nucleotides 2-8, `seed_mm == 0` in `scripts/02-similarities-mirna-aedes/`): miR-10, miR-281-3p, miR-276, miR-2945-3p and miR-124. A common miRNA is also up- or down-regulated in its species, so the common group overlaps with the up or down group. All five *Ae. aegypti* common miRNAs are down-regulated. In *Ae. albopictus* miR-281-3p, miR-276-5p and miR-2945-3p are up-regulated and miR-10-5p and miR-124 are down-regulated.

| Species | Group | miRNAs | Sites | Transcripts | Genes |
| --- | --- | ---: | ---: | ---: | ---: |
| *Ae. aegypti* | up | 4 | 1,491 | 1,285 | 484 |
| *Ae. aegypti* | down | 28 | 5,301 | 4,183 | 1,448 |
| *Ae. aegypti* | common | 5 | 1,048 | 945 | 315 |
| *Ae. albopictus* | up | 24 | 1,062 | 620 | 620 |
| *Ae. albopictus* | down | 22 | 1,241 | 730 | 730 |
| *Ae. albopictus* | common | 5 | 235 | 191 | 191 |

Up plus down equals the filtered total (aae 1,491 + 5,301 = 6,792; aal 1,062 + 1,241 = 2,303). Common is a subset and is not added.

### UniProt/UniParc ids by group (*Ae. aegypti*)

Unique ids only. The last three columns count ids that depend on the same VectorBase transcript id.

| Group | n miRNAs | Sites | Transcripts | Genes | Unique ids | UniProt | UniParc | Transcripts with >1 id | Max ids per transcript | Ids from transcripts with >1 id | Ids found in >1 transcript |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| up | 4 | 1,491 | 1,285 | 484 | 1,203 | 801 | 402 | 239 | 7 | 564 | 172 |
| down | 28 | 5,301 | 4,183 | 1,448 | 3,741 | 2,355 | 1,386 | 685 | 6 | 1,598 | 550 |
| common | 5 | 1,048 | 945 | 315 | 824 | 493 | 331 | 156 | 5 | 343 | 123 |

### UniProt ids by group (*Ae. albopictus*)

The VectorBase table of *Ae. albopictus* has no UniParc ids.

| Group | n miRNAs | Sites | Transcripts | Genes | Unique ids | UniProt | UniParc | Transcripts with >1 id | Max ids per transcript | Ids from transcripts with >1 id | Ids found in >1 transcript |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| up | 24 | 1,062 | 620 | 620 | 864 | 864 | 0 | 173 | 12 | 430 | 12 |
| down | 22 | 1,241 | 730 | 730 | 1,042 | 1,042 | 0 | 195 | 12 | 517 | 10 |
| common | 5 | 235 | 191 | 191 | 265 | 265 | 0 | 50 | 12 | 128 | 3 |

Reading the tables: for example, in the aae common group 945 transcripts (315 genes) give 824 unique ids, and 156 of those transcripts map to more than one id (up to 5 for one transcript). The ids of those 156 transcripts are listed in `aae-transcripts-with-multiple-ids.csv`.

### Counts per miRNA (*Ae. aegypti*)

`Raw hits` are the sites predicted by miRanda before the energy filter. The other columns are after the filter. The `common` rows repeat miRNAs that are also in `up` or `down`.

| Group | miRNA | Raw hits | Sites | Transcripts | Genes | Unique ids | UniProt | UniParc |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| up | aae-miR-34-3p | 1,030 | 214 | 211 | 82 | 209 | 138 | 71 |
| up | aae-miR-34-5p | 1,416 | 913 | 840 | 308 | 778 | 499 | 279 |
| up | aae-miR-5119-5p | 1,956 | 121 | 113 | 47 | 127 | 87 | 40 |
| up | aae-miR-988-3p | 1,040 | 243 | 243 | 67 | 194 | 113 | 81 |
| down | aae-bantam-3p | 2,465 | 159 | 159 | 38 | 145 | 61 | 84 |
| down | aae-let-7-5p | 1,460 | 282 | 278 | 98 | 254 | 160 | 94 |
| down | aae-miR-10 | 589 | 154 | 154 | 39 | 140 | 63 | 77 |
| down | aae-miR-1000-5p | 2,149 | 153 | 153 | 57 | 137 | 79 | 58 |
| down | aae-miR-1175-3p | 2,681 | 307 | 301 | 112 | 261 | 172 | 89 |
| down | aae-miR-11900-3p | 45,851 | 5 | 5 | 1 | 6 | 4 | 2 |
| down | aae-miR-124 | 941 | 210 | 210 | 69 | 176 | 115 | 61 |
| down | aae-miR-1890-3p | 5,891 | 52 | 51 | 22 | 48 | 37 | 11 |
| down | aae-miR-210-5p | 1,487 | 252 | 241 | 77 | 219 | 118 | 101 |
| down | aae-miR-276-2-3p | 463 | 101 | 101 | 36 | 83 | 55 | 28 |
| down | aae-miR-276-3p | 1,207 | 88 | 88 | 36 | 89 | 57 | 32 |
| down | aae-miR-281-3p | 1,278 | 230 | 230 | 68 | 179 | 104 | 75 |
| down | aae-miR-2945-3p | 1,845 | 353 | 325 | 113 | 290 | 175 | 115 |
| down | aae-miR-2b-3p | 1,076 | 28 | 28 | 11 | 25 | 18 | 7 |
| down | aae-miR-305-5p | 3,725 | 417 | 405 | 140 | 361 | 238 | 123 |
| down | aae-miR-308-3p | 1,542 | 20 | 20 | 8 | 17 | 9 | 8 |
| down | aae-miR-317-3p | 2,047 | 380 | 371 | 135 | 304 | 198 | 106 |
| down | aae-miR-33-5p | 3,518 | 161 | 161 | 57 | 154 | 110 | 44 |
| down | aae-miR-3368-5p | 1,763 | 47 | 43 | 20 | 43 | 23 | 20 |
| down | aae-miR-3722-5p | 2,783 | 761 | 721 | 215 | 626 | 383 | 243 |
| down | aae-miR-4275-5p | 2,640 | 10 | 10 | 5 | 9 | 7 | 2 |
| down | aae-miR-5108-5p | 859 | 181 | 181 | 51 | 158 | 87 | 71 |
| down | aae-miR-79-3p | 4,294 | 48 | 48 | 12 | 39 | 22 | 17 |
| down | aae-miR-79c-3p | 4,378 | 67 | 67 | 21 | 58 | 37 | 21 |
| down | aae-miR-8-3p | 3,402 | 89 | 88 | 33 | 76 | 53 | 23 |
| down | aae-miR-932-5p | 2,176 | 271 | 268 | 122 | 264 | 188 | 76 |
| down | aae-miR-999 | 3,912 | 274 | 274 | 71 | 215 | 132 | 83 |
| down | aae-miR-iab-4-5p | 1,805 | 201 | 201 | 63 | 153 | 89 | 64 |
| common | aae-miR-10 | 589 | 154 | 154 | 39 | 140 | 63 | 77 |
| common | aae-miR-124 | 941 | 210 | 210 | 69 | 176 | 115 | 61 |
| common | aae-miR-276-2-3p | 463 | 101 | 101 | 36 | 83 | 55 | 28 |
| common | aae-miR-281-3p | 1,278 | 230 | 230 | 68 | 179 | 104 | 75 |
| common | aae-miR-2945-3p | 1,845 | 353 | 325 | 113 | 290 | 175 | 115 |

### Counts per miRNA (*Ae. albopictus*)

| Group | miRNA | Raw hits | Sites | Transcripts | Genes | Unique ids | UniProt | UniParc |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| up | aal-miR-1767 | 209 | 26 | 25 | 25 | 36 | 36 | 0 |
| up | aal-miR-1889b-3p | 424 | 8 | 8 | 8 | 10 | 10 | 0 |
| up | aal-miR-190-5p | 1,026 | 31 | 30 | 30 | 44 | 44 | 0 |
| up | aal-miR-193-5p | 119 | 62 | 55 | 55 | 76 | 76 | 0 |
| up | aal-miR-1951 | 507 | 27 | 25 | 25 | 32 | 32 | 0 |
| up | aal-miR-252b-5p | 148 | 10 | 10 | 10 | 21 | 21 | 0 |
| up | aal-miR-276-5p | 176 | 55 | 52 | 52 | 76 | 76 | 0 |
| up | aal-miR-2796-3p | 112 | 66 | 60 | 60 | 91 | 91 | 0 |
| up | aal-miR-281-3p | 264 | 39 | 35 | 35 | 49 | 49 | 0 |
| up | aal-miR-2943 | 367 | 43 | 43 | 43 | 72 | 72 | 0 |
| up | aal-miR-2945-3p | 223 | 33 | 32 | 32 | 44 | 44 | 0 |
| up | aal-miR-2945b-3p | 195 | 28 | 26 | 26 | 32 | 32 | 0 |
| up | aal-miR-2a-3p | 284 | 29 | 28 | 28 | 35 | 35 | 0 |
| up | aal-miR-33b-5p | 452 | 8 | 8 | 8 | 11 | 11 | 0 |
| up | aal-miR-4110-5p | 189 | 26 | 26 | 26 | 33 | 33 | 0 |
| up | aal-miR-424-3p | 684 | 38 | 36 | 36 | 48 | 48 | 0 |
| up | aal-miR-4728-5p | 243 | 214 | 155 | 155 | 198 | 198 | 0 |
| up | aal-miR-5706 | 322 | 17 | 17 | 17 | 24 | 24 | 0 |
| up | aal-miR-622 | 393 | 116 | 105 | 105 | 136 | 136 | 0 |
| up | aal-miR-87 | 531 | 60 | 58 | 58 | 95 | 95 | 0 |
| up | aal-miR-970-3p | 237 | 25 | 25 | 25 | 40 | 40 | 0 |
| up | aal-miR-976-5p | 186 | 52 | 49 | 49 | 63 | 63 | 0 |
| up | aal-miR-993-3p | 170 | 36 | 34 | 34 | 43 | 43 | 0 |
| up | aal-miR-998 | 212 | 13 | 13 | 13 | 17 | 17 | 0 |
| down | aal-miR-1-3p | 600 | 40 | 34 | 34 | 49 | 49 | 0 |
| down | aal-miR-10-5p | 175 | 31 | 31 | 31 | 50 | 50 | 0 |
| down | aal-miR-124 | 225 | 77 | 66 | 66 | 84 | 84 | 0 |
| down | aal-miR-184 | 282 | 147 | 123 | 123 | 184 | 184 | 0 |
| down | aal-miR-1889-3p | 413 | 85 | 57 | 57 | 76 | 76 | 0 |
| down | aal-miR-1891b | 203 | 6 | 6 | 6 | 8 | 8 | 0 |
| down | aal-miR-263a-3p | 278 | 29 | 28 | 28 | 34 | 34 | 0 |
| down | aal-miR-275-3p | 188 | 68 | 64 | 64 | 81 | 81 | 0 |
| down | aal-miR-277-3p | 829 | 43 | 42 | 42 | 65 | 65 | 0 |
| down | aal-miR-281-5p | 280 | 77 | 60 | 60 | 77 | 77 | 0 |
| down | aal-miR-286a-3p | 240 | 47 | 47 | 47 | 63 | 63 | 0 |
| down | aal-miR-286b | 285 | 48 | 48 | 48 | 77 | 77 | 0 |
| down | aal-miR-2940-3p | 284 | 48 | 48 | 48 | 73 | 73 | 0 |
| down | aal-miR-2940-5p | 810 | 90 | 87 | 87 | 118 | 118 | 0 |
| down | aal-miR-306-5p | 156 | 50 | 46 | 46 | 62 | 62 | 0 |
| down | aal-miR-317-3p | 373 | 46 | 43 | 43 | 57 | 57 | 0 |
| down | aal-miR-4448 | 244 | 72 | 66 | 66 | 86 | 86 | 0 |
| down | aal-miR-8-3p | 511 | 17 | 17 | 17 | 17 | 17 | 0 |
| down | aal-miR-8-5p | 345 | 46 | 44 | 44 | 74 | 74 | 0 |
| down | aal-miR-92b-3p | 346 | 46 | 45 | 45 | 64 | 64 | 0 |
| down | aal-miR-957-3p | 290 | 62 | 58 | 58 | 73 | 73 | 0 |
| down | aal-miR-9a-5p | 724 | 66 | 61 | 61 | 88 | 88 | 0 |
| common | aal-miR-10-5p | 175 | 31 | 31 | 31 | 50 | 50 | 0 |
| common | aal-miR-124 | 225 | 77 | 66 | 66 | 84 | 84 | 0 |
| common | aal-miR-276-5p | 176 | 55 | 52 | 52 | 76 | 76 | 0 |
| common | aal-miR-281-3p | 264 | 39 | 35 | 35 | 49 | 49 | 0 |
| common | aal-miR-2945-3p | 223 | 33 | 32 | 32 | 44 | 44 | 0 |

## Outputs

### Raw miRanda output (`databases/02-target-prediction/00-miRNAconsTarget/`)

| File | Contents |
| --- | --- |
| `aae-up-down/aae-miranda.txt` | Raw miranda hits of the 32 *Ae. aegypti* miRNAs (113,669 rows). Columns above. |
| `aal-up-down/aal-miranda.txt` | Raw miranda hits of the 46 *Ae. albopictus* miRNAs (15,754 rows). |
| `aae-up-down/aae-conf.json`, `aal-up-down/aal-conf.json` | Configuration written by the server for each run: pipeline id, program, parameter string, miRNA file and 3'UTR file. This is the record of the parameters used. |
| `aae_up/`, `aae_down/`, `aal_up/` | Old results of runs made per regulation group. They are not used by the current scripts. |
| `hsa_controls/miranda.csv` | Raw output of the human positive controls. |

### `01-divide-up-down.R` (`results/02-target-prediction/01-divide-up-down/`)

| File | Contents |
| --- | --- |
| `<sp>-miranda-up.csv` | Sites of up-regulated miRNAs with energy <= -20 and score >= 140. |
| `<sp>-miranda-down.csv` | Sites of down-regulated miRNAs. |
| `<sp>-miranda-common.csv` | Sites of the common miRNAs (identical seed). |
| `individual-mirnas/<sp>-<group>/<miRNA>.csv` | The same sites divided by miRNA, one file per miRNA and group. Same columns as the group files. |
| `summary-divide-up-down.csv` | Number of miRNAs, sites, transcripts and genes per species and group. |
| `summary-by-mirna.csv` | Number of sites, transcripts and genes per miRNA, species and group. |

`<sp>` is `aae` or `aal`. Columns of the divided files:

| Column | Description |
| --- | --- |
| `microRNA` | miRNA name. |
| `mRNA` | Target transcript id exactly as miRanda reported it. |
| `gene_id` | Gene of the transcript (`mRNA` without the `-R?` suffix and the `.1` version). |
| `energy` | Duplex free energy in kcal/mol (all <= -20 here). |
| `targetStart`, `targetEnd` | Position of the site in the 3'UTR. |
| `score` | miRanda score (all >= 140 here). |
| `mirna_expression` | `up-regulated` or `down-regulated` in DENV-2 infection. |
| `partner_mirna` | (common files only) The miRNA of the other species it was matched with in the pairwise alignment. |
| `seed_identical` | (common files only) `yes` when the seed (nt 2-8) of the pair is identical. It is always `yes` in the current common files. |

Columns of `summary-divide-up-down.csv`: `species`, `group`, `n_mirnas`, `n_sites`, `n_transcripts`, `n_genes`. `summary-by-mirna.csv` has `species`, `group`, `microRNA`, `n_sites`, `n_transcripts`, `n_genes`.

### Add target names (`results/02-target-prediction/02-add-target-names/{aae,aal}/`)

| File | Contents |
| --- | --- |
| `<sp>-<group>-annotated.csv` | Every site with its ids: one row per site and id. A site is repeated when its transcript has several ids. |
| `<sp>-<group>-unique-ids.csv` | The best site of every unique id (highest score, then lowest energy). Rows without an id are removed. This is the input for the enrichment analysis. |
| `individual-mirnas/<group>/annotated/<miRNA>.csv` | Annotated table of one miRNA. |
| `individual-mirnas/<group>/unique-ids/<miRNA>.csv` | Unique-id table of one miRNA. |
| `<sp>-uniprot-summary-groups.csv` | Statistics per group (up, down, common). |
| `<sp>-uniprot-summary-by-mirna.csv` | Statistics per miRNA. |
| `<sp>-transcripts-with-multiple-ids.csv` | Transcripts that map to more than one id. |

Columns of the annotated and unique-id tables:

| Column | Description |
| --- | --- |
| `microRNA` | miRNA name. |
| `mRNA` | Target transcript id as miRanda reported it (`AALF011532-RA.1` keeps its version). |
| `transcript_id` | `mRNA` without the version suffix. This is the key used to join the lookup tables. |
| `gene_id` | VectorBase gene id. |
| `transcript_product_descrip` | (*Ae. albopictus* only) VectorBase transcript product description, for example `unspecified product`. |
| `uniprot_id` | UniProt or UniParc accession of the transcript. Empty (`NA`) when the transcript has no id. The name is kept for compatibility, it also holds UniParc ids. |
| `id_type` | `uniprot` or `uniparc` (ids that match `UPI` plus 10 hexadecimal characters). |
| `ids_per_transcript` | How many different ids come from this same VectorBase transcript. A value above 1 means the row is one of several ids of the same target. |
| `energy`, `targetStart`, `targetEnd`, `score`, `mirna_expression` | As in the divided files. |
| `partner_mirna`, `seed_identical` | (common group only) As in the divided files. |

Columns of `<sp>-transcripts-with-multiple-ids.csv`: `species`, `group`, `transcript_id`, `gene_id`, `n_ids`, `n_uniprot`, `n_uniparc`, `ids` (all ids of the transcript, separated by `;`). A transcript appears once per group that contains it.

#### Statistics columns

Used in `<sp>-uniprot-summary-groups.csv` and `<sp>-uniprot-summary-by-mirna.csv`. Only unique ids are counted.

| Column | Description |
| --- | --- |
| `species` | `aae` or `aal`. |
| `group` | `up`, `down` or `common`. |
| `level` | `group` (whole group) or `miRNA` (one miRNA). |
| `microRNA` | `ALL` for a group row, otherwise the miRNA name. |
| `n_sites` | Unique sites (miRNA, transcript, start, end). Equals the rows of the divided file. |
| `n_transcripts` | Unique VectorBase transcript ids. |
| `n_genes` | Unique VectorBase gene ids. |
| `n_transcripts_with_id` | Transcripts that have at least one UniProt/UniParc id. |
| `n_transcripts_without_id` | Transcripts with no id. |
| `n_unique_ids` | Unique UniProt plus UniParc ids. |
| `n_unique_uniprot` | Unique UniProt ids. |
| `n_unique_uniparc` | Unique UniParc ids. |
| `n_transcripts_with_multiple_ids_same_vectorbase_id` | Transcripts that map to more than one id. All of those ids come from the same VectorBase transcript id. |
| `max_ids_per_transcript` | Largest number of ids found for a single transcript. |
| `n_ids_from_transcripts_with_multiple_ids` | Unique ids that belong to a transcript with more than one id. |
| `n_ids_shared_by_multiple_transcripts` | Unique ids that are found in more than one transcript (for example isoforms of the same gene). |
| `n_transcript_id_pairs` | Unique transcript-id pairs, before collapsing to unique ids. |

## How the ids are added

| | *Ae. aegypti* | *Ae. albopictus* |
| --- | --- | --- |
| Lookup table | `results/02-target-prediction/01-ensembl-metazoa-biomart/uniprots_aae_biomart.csv` (Ensembl Metazoa, from `01-fetch-aae-uniprot.R`) | `databases/02-target-prediction/aal-transcript-names-vectorbase.csv` (VectorBase, Foshan strain) |
| Columns used | `ensembl_transcript_id`, `uniprotsptrembl` | `source_id`, `Transcript Product Description`, `UniProt ID(s)` |
| Ids per cell | One id per row; transcripts repeat | Several ids separated by commas; they are split into one row per id |
| No id | Not present in the table | `N/A`, converted to empty |
| UniParc | Used when a row has no UniProt id (`UPI...`) | Not present |
| Join key | `transcript_id` | `transcript_id` (miRanda's `.1` version is removed first) |

All target transcripts were found in both lookup tables, and the gene ids of the divided files agree with the lookup tables. The scripts stop with an error if a column name differs from the expected one, if a file name does not match its miRNA, or if the number of sites changes after the merge.

## Reproducing the results

1. `01-divide-up-down/00-fetch-aae-3-utr.R` (needs internet, writes `sequences/03-target-prediction/aae_3utr.fasta`).
2. Run miRNAconsTarget (https://arn.ugr.es/srnatoolbox/amirconstarget/) for each species with the parameters above and save the raw miranda table to `databases/02-target-prediction/00-miRNAconsTarget/<sp>-up-down/<sp>-miranda.txt`.
3. `01-divide-up-down/01-divide-up-down.R` (needs `scripts/02-similarities-mirna-aedes/02-pairwise-alignment-global.R` run first, for the shared pairs).
4. `02-aae-add-target-names/01-fetch-aae-uniprot.R` (needs internet), then `02-aae-add-target-names/02-aae-add-target-names.R`.
5. `03-aal-add-target-names/00-aal-add-target-names.R`.

Packages: dplyr, tidyr, tidylog, biomaRt (the fetch and control scripts).

## Limitations and pending

- The raw `miranda.txt` files come from a web server, so the run itself is not reproducible from this repository. Keep the server log file of each run with the raw output.
- miRanda was run on the web server with an energy threshold of 1.0 (`-en 1.0`), because the server did not run when the threshold was set to -20. The hits were filtered at -20 kcal/mol afterwards in R. The sensitivity of the results to this cutoff was not tested.
- A transcript maps to several ids. Counts of ids are therefore higher than counts of transcripts or genes (for example 864 ids for 620 transcripts in the aal up group). Gene counts give the number of targets, and id counts are the enrichment input.
<!--
- `03-aae-down-add-target-names.R` was replaced by the group loop of `02-aae-add-target-names.R` and moved to `scripts/not-used/`.
-->

## Software versions

R 4.6.2; Bioconductor 3.24. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| biomaRt | 2.70.7 |
| dplyr | 1.2.1 |
| tidylog | 1.1.0 |
| tidyr | 1.3.2 |
