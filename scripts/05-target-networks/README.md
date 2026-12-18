# 05 - Target networks for Cytoscape

This folder takes the immune (and immune-adjacent) enrichments of the predicted targets of the DENV-2 responsive miRNAs of *Aedes aegypti* (aae) and *Aedes albopictus* (aal) and turns them into the input tables for Cytoscape: which proteins sit behind each enriched term, and which broad functional category each protein belongs to. **What matters most is to see which targets might influence immune pathways (or immune-adjacent ones), or mobile elements, in the mosquito against arboviruses.**

I did it in three scripts: (1) the network tables (arrows and nodes), (2) a table with the categories of every protein node, (3) the Cytoscape-ready node tables with the category columns, a palette and a bar plot. A fourth script (Python, optional, not tracked by git) checks the DOIs of the references behind the category tags that come from knowledge of the gene. The networks themselves are drawn in Cytoscape, by hand. Run the scripts from the repository root, because the paths are relative.

Every number in this document comes from a file of the repository. The file is named where it matters.

> The scripts are in `scripts/05-target-networks/`, and their results go to `results/04-target-networks/` (the number of the results folder follows the enrichment step, the number of the scripts follows the order of the pipeline).

## Contents

1. [The short version](#the-short-version)
2. [Folders and scripts](#folders-and-scripts)
3. [The networks](#the-networks)
4. [Step by step](#step-by-step)
5. [The categories](#the-categories)
6. [Output files and columns](#output-files-and-columns)
7. [Importing into Cytoscape](#importing-into-cytoscape)
8. [Things to keep in mind](#things-to-keep-in-mind)
9. [Order to run everything](#order-to-run-everything)

## The short version

In words:

1. The immune tables of the enrichment step (`prot_final_exp_ann_all_immune.csv` and `prot_final_exp_ann_per_mirna_immune.csv`) are filtered to the groups used in the networks.
2. For each group (and each miRNA in the per-miRNA groups) the script writes two files: a `*_matching.csv` (one row per arrow: protein to enriched term, and protein to miRNA in the per-miRNA networks) and a `*_names.csv` (one row per node: name and type).
3. Every protein node gets one to four categories out of nine broad categories. The category sets are kept as a table inside script 02, so the decisions are written down and can be checked.
4. Script 03 adds the categories to the `*_names.csv` files (one `0/1` column per category, so Cytoscape can draw pie / ring nodes), writes the palette and draws a bar plot.
5. The files are imported into Cytoscape (format of [this tutorial](https://medium.com/@snippetsbio/how-to-use-cytoscape-for-making-interaction-networks-6-simple-steps-176a1e147020)).

## Folders and scripts

| Script | What it does |
| --- | --- |
| `01-immune_cytoscape-miRN-network.R` | Reads the two immune tables, keeps the groups used, removes repeated nodes and writes the `*_matching.csv` and `*_names.csv` files of the 8 networks, plus two tables about the removed nodes. |
| `02-immune_node-category-table.R` | Holds the categories of the 177 protein nodes as a table (a `tribble` in the script), checks it against the `*_names.csv` files and writes `node_categories_reviewed.csv`. |
| `03-immune_node-categories.R` | Reads `node_categories_reviewed.csv`, classifies only the nodes that are not in it (keyword rules), and writes the Cytoscape tables, the palette, the counts per network and the bar plot. |
| `category-evidence-citations.py` | Optional. Looks up the DOI of the hand-listed references behind the category tags that come from knowledge of the gene, with the Crossref API. Standard library only. It is not tracked by git (see `.gitignore`). |

Where things are saved:

| Content | Folder |
| --- | --- |
| Immune tables read by script 01 | `results/03-enrichment/06-tidying-results/02-final-enrichment/02-prot-final-exp-ann/` |
| Network tables (`*_matching.csv`, `*_names.csv`) and the two tables of removed nodes | `results/04-target-networks/` |
| Category tables, Cytoscape node tables, palette and bar plot | `results/04-target-networks/node-categories/` |

## The networks

Only the groups of the sub-tab "Significant immune enrichments" of the STRING parameters document are used (the groups are described in `scripts/04-enrichment/README.md`). Enrichment is reported by FDR only (FDR <= 0.01, the cutoff of the STRING export). **8 networks** come out:

| Network (file prefix) | Group | Protein nodes | Term nodes | miRNA node | Enriched terms (short) |
| --- | --- | --- | --- | --- | --- |
| `aae_g2_up` | G2, up-regulated miRNAs | 22 | 3 | no | mRNA 3'-UTR binding; translation repressor activity; actin dynamics and RAC1 GTPase cycle |
| `aae_g3_down` | G3, down-regulated miRNAs | 98 | 11 | no | MAPK, JNK, JAK-STAT and Notch signaling; apoptotic process; miRNA-mediated silencing; mRNA 3'-UTR binding |
| `aae_g4_down_common` | G4, common miRNAs | 7 | 2 | no | JAK-STAT receptor signaling (regulation and positive regulation) |
| `aal_g2_up` | G2, up-regulated miRNAs | 35 | 3 | no | reverse transcriptase / RNase H; Pol polyprotein and DDE transposase |
| `aal_g3_down` | G3, down-regulated miRNAs | 39 | 2 | no | DDE transposase and reverse transcriptase; Pao retrotransposon peptidase |
| `aal_g6_miR-87_up_not-common` | G6, aal-miR-87 | 7 | 1 | yes | reverse transcriptase / RNase H |
| `aal_g6_miR-970-3p_up_not-common` | G6, aal-miR-970-3p | 3 | 1 | yes | Attenuation phase and Cdc37 (weak, see below) |
| `aal_g6_miR-998_up_not-common` | G6, aal-miR-998 | 2 | 1 | yes | Antimicrobial peptide production (weak, see below) |

(The node counts are the rows of each `*_names.csv`. Some proteins are in more than one network, so the 8 networks add up to more nodes than the **177 different protein nodes**: 110 in aae and 67 in aal.)

How the groups were chosen, and what was left out:

- **G1 is not used**, because the same enrichments appear in G2 and G3 (up and down). Say this in the manuscript.
- **G4b is not used**, because it is the same set as G4 (the script checks it and stops if it is not).
- **G4 is labelled `down`.** In the table it is `both`, but at FDR <= 0.01 only aae has enrichment for the common miRNAs, and all the common miRNAs of aae are down-regulated.
- **aal-miR-193-5p is not used** (it is not in the immune table).
- **"Immune" includes immune-adjacent terms and possible mobile-element terms.** Terms like reverse transcriptase are kept as possible but not conclusive, because the annotation of these species is incomplete.

## Step by step

### Step 1. Network tables (`01-immune_cytoscape-miRN-network.R`)

- **Node name** is `protein_name`. If the same `protein_name` repeats inside the same enriched term of the same network, only the first row is kept. The removed rows (42 in total) are saved in `dropped_repeated_nodes_immune.csv`, and `statistics_dropped_nodes_immune.csv` has the rows before and after for each term (and each miRNA in the per-miRNA networks).
- **Enriched terms** are cleaned for Cytoscape: "Mixed, incl." is removed, and commas, parentheses and extra spaces too.
- **Weak enrichments.** aal-miR-998 (Antimicrobial peptide production) and aal-miR-970-3p (Attenuation phase, Cdc37) pass FDR <= 0.01, but each rests on very few nodes that are near-identical gene copies in the *Ae. albopictus* annotation (more than 98% amino-acid identity). For example, the two nodes of aal-miR-998 are both named AKAP10 and are 99.1% identical, and the term has only 3 genes in the aal background. These two networks are kept for the supplementary figures only, not to support conclusions. The repeated-node rule does not collapse them: the STRING name is added to the node name, as in `AKAP10 (RP20_CCG011501)`.
- **File names**: `species_group[_mirna]_direction[_common]_immune_<type>.csv`.

### Step 2. Category table (`02-immune_node-category-table.R`)

The script holds one row per protein node (species, node, UniProt id, categories, confidence, note, and the categories that come from knowledge of the gene). Before writing, it checks that:

- there are no duplicated (species, node) pairs,
- every category name is one of the nine valid ones, and a node has at most 4,
- `Unknown` is never combined with another category,
- the set of nodes is exactly the set of protein nodes of the `*_names.csv` files. If script 01 is run again and new nodes appear, the script stops and prints the missing and the extra nodes: add them to the table.

The output is `node_categories_reviewed.csv`. It is the source of truth for the categories: script 03 does not change the nodes that are in it.

### Step 3. Cytoscape tables (`03-immune_node-categories.R`)

- Nodes that are in `node_categories_reviewed.csv` are used as they are.
- Nodes that are **not** in it are classified from their annotation columns with keyword rules, and nodes with no rule hit, or with fewer than 3 informative annotation fields, stay `Unknown / insufficient annotation`. They are saved in `node_categories_new_draft.csv` and the script **stops** (`allow_unreviewed <- FALSE`), so they are checked and added to the table of script 02 before the final files are made. With the table complete, nothing is classified.
- The `*_names_categories.csv` files are the `*_names.csv` files plus the category columns. The script only makes tables: the pies and the images are made in Cytoscape.

### Step 4. DOIs of the knowledge-based tags (`category-evidence-citations.py`, optional)

Of the 204 category tags of the 177 nodes, 193 come from the annotation columns of the final enrichment tables and 11 come from knowledge of the gene (column `knowledge_categories` of `node_categories_reviewed.csv`). The script takes the hand-written list of references (`REFS`), sends the author and the title words to Crossref, and accepts a DOI only if the record exists, the expected first author is in it, the year is within 1 of the expected one, the title shares words with the search, and Crossref lists no retraction, withdrawal or removal notice. Otherwise the DOI stays empty and the reason is written in `doi_check`. It does **not** read the papers or judge that they support the claim: they support the function of the gene (or of its fly, worm or human ortholog), not the mosquito protein. For some tags there is no reference.

## The categories

Nine broad categories, one colour each (`category_palette.csv`). A node can have 1 to 4 categories; the first one is the primary category. In the current table 152 nodes have 1 category, 23 have 2 and 2 have 3.

| Category | Column in Cytoscape | Colour |
| --- | --- | --- |
| Signaling cascades | `cat_signaling` | `#F1C40F` |
| Apoptosis, cell cycle and growth | `cat_apoptosis_growth` | `#E74C3C` |
| Transcription, RNA binding and post-transcriptional regulation | `cat_transcription_rna` | `#E67E22` |
| Protein homeostasis and degradation | `cat_protein_homeostasis` | `#8E44AD` |
| Cytoskeleton, adhesion and trafficking | `cat_cytoskeleton_adhesion` | `#27AE60` |
| Development and differentiation | `cat_development` | `#2E5EAA` |
| Metabolism and mitochondria | `cat_metabolism` | `#795548` |
| Retrotransposon / mobile element | `cat_retrotransposon` | `#E91E9C` |
| Unknown / insufficient annotation | `cat_unknown` | `#9E9E9E` |

Number of nodes by primary category (`node_categories_reviewed.csv`):

| Primary category | aae | aal | Total |
| --- | --- | --- | --- |
| Signaling cascades | 35 | 2 | 37 |
| Transcription, RNA binding and post-transcriptional regulation | 28 | 0 | 28 |
| Cytoskeleton, adhesion and trafficking | 16 | 0 | 16 |
| Protein homeostasis and degradation | 11 | 1 | 12 |
| Apoptosis, cell cycle and growth | 9 | 0 | 9 |
| Metabolism and mitochondria | 4 | 0 | 4 |
| Development and differentiation | 2 | 0 | 2 |
| Retrotransposon / mobile element | 0 | 63 | 63 |
| Unknown / insufficient annotation | 5 | 1 | 6 |
| **Total** | **110** | **67** | **177** |

Rules worth knowing:

- `Unknown` is never combined with another category.
- Nodes with conflicting annotation (UBA1 of aal, Q17NA0 and Q17NA3) are `Unknown`, not forced into a category. J9I002, Q16M89 and TM2D2 are `Unknown` too.
- `Retrotransposon / mobile element` is always a single category. 63 of the 67 aal nodes have it as their primary category.
- Each node has a `confidence` label (105 high, 46 medium, 26 low) and, where it helps, a `note`.

## Output files and columns

In `results/04-target-networks/`:

| File | Content |
| --- | --- |
| `<network>_matching.csv` | One row per arrow. All-targets networks: `protein_name`, `enriched_term`. Per-miRNA networks: `protein_name`, `mirna/enriched_term` (both the miRNA and the term). |
| `<network>_names.csv` | One row per node: `name`, `type` (`protein`, `enriched term` or `miRNA`). |
| `dropped_repeated_nodes_immune.csv` | The repeated nodes that were removed, with the id that was kept and the id that was dropped. |
| `statistics_dropped_nodes_immune.csv` | `n_before`, `n_dropped`, `n_after` for each term (and each miRNA). |

In `results/04-target-networks/node-categories/`:

| File | Content |
| --- | --- |
| `node_categories_reviewed.csv` | Written by script 02. Columns: `species`, `node`, `uniprot_id`, `primary_category`, `all_categories`, `n_categories`, `confidence`, `note`, `knowledge_categories`. |
| `node_categories_final.csv` | One row per node (177). The columns of the reviewed table plus `method` and the nine `cat_*` columns (0/1). |
| `<network>_names_categories.csv` | To import in Cytoscape: `name`, `type`, `primary_category`, `categories`, and the nine `cat_*` columns. |
| `category_palette.csv` | `category`, `column`, `colour`. |
| `node_categories_per_network.csv` | `network`, `species`, `category`, `n_nodes`. |
| `node_categories_barplot.png` | Nodes per category. |
| `node_categories_citations.csv` | Written by the optional Python script. Not tracked by git. |

## Importing into Cytoscape

1. Import the `*_matching.csv` file as a network (source: first column, target: second column).
2. Import the `*_names_categories.csv` file as a table on the nodes (key: `name`).
3. Colour the nodes with `type` and `primary_category`, or draw them as pies with the `cat_*` columns (Style, Image/Chart) and the colours of `category_palette.csv`.

The enriched-term and miRNA rows have blank (not `NA`) category cells. The files are written with `na = ""` so Cytoscape reads the `cat_*` columns as numbers, not as text.

## Things to keep in mind

- **Both species are poorly annotated, *Ae. albopictus* much worse.** Most aal nodes are retrotransposon-related proteins. This is the annotation, not a failure of the pipeline.
- **Mobile elements.** Reverse transcriptase and similar terms are kept as possible but not conclusive.
- **Categories are broad.** They come from the annotation columns and, for 11 tags, from knowledge of the gene. They describe the kind of process a protein is involved in, not a tested role in the mosquito.
- **Weak networks.** aal-miR-998 and aal-miR-970-3p are for the supplementary figures only.
- **The Cytoscape pie / ring style has not been tested yet** with these files.
- **If script 01 is run again**, check that script 02 still accepts the node set before running script 03.

## Order to run everything

From the repository root (the folder with the `.Rproj`):

```bash
# 1. network tables
Rscript scripts/05-target-networks/01-immune_cytoscape-miRN-network.R

# 2. category table (stops if the nodes of the networks and of the table differ)
Rscript scripts/05-target-networks/02-immune_node-category-table.R

# 3. Cytoscape tables, palette, counts and bar plot (stops if there are nodes that are not in the table of step 2)
Rscript scripts/05-target-networks/03-immune_node-categories.R

# 4. optional: DOIs of the knowledge-based tags (needs internet, no key)
python3 scripts/05-target-networks/category-evidence-citations.py
```

The header of each script explains its input, its output and its settings.
