# 07 – PPI networks (STRING + Cytoscape)

Protein–protein interaction (PPI) networks of the predicted miRNA targets, built from the STRING exports in `results/06-ppi-network/` and visualised in Cytoscape. Networks are grouped by the differential expression of the miRNAs against DENV in *Aedes aegypti* (aae) and *Aedes albopictus* (aal), and by whether the targets were pooled (G1–G4) or analysed per miRNA (G5b–G7).

| Group | Content |
|---|---|
| G1 | all targets (pooled) |
| G2 | up-regulated miRNAs (pooled) |
| G3 | down-regulated miRNAs (pooled) |
| G4 | common miRNAs (pooled) |
| G5b | per-miRNA, common, down-regulated |
| G6 | per-miRNA, up-regulated |
| G7 | per-miRNA, down-regulated |

## 1. Input preparation: `scripts/07-ppi-networks/01-cytoscape-import.R`

The script prepares the STRING node lists of every network folder (`results/06-ppi-network/g1_*` to `g7_*`) so that they can be imported into Cytoscape with readable node labels.

**Inputs**

- `string_coordinates_<N>_nodes.tsv`: node list exported by STRING.
- `string_mapping.tsv`: STRING mapping file (used for the bitscore of every stringId).
- `results/03-enrichment/06-tidying-results/02-final-enrichment/02-prot-final-exp-ann/prot_final_exp_ann_all.csv` and `prot_final_exp_ann_per_mirna.csv`: final annotation tables with the eggNOG-mapper `protein_name` of every protein and species.

**Processing**

1. The annotation tables (one row per enriched term and protein) are reduced to one row per species, UniProt ID and protein name. The "all" and "per-miRNA" tables are combined because G1–G4 are pooled networks and G5b–G7 are per-miRNA networks.
2. For every network folder, the nodes are annotated with:
   - `string_id`: STRING identifier (`taxonId.uniprotId`),
   - `original_id`: node name exported by STRING (preferred name),
   - `uniprot_id`: `string_id` without the taxon ID,
   - `protein_name`: eggNOG-mapper name. If a node has no name in the annotation tables, the UniProt ID is used instead (`name_source` records which one was used).
3. Several stringIds can share one protein name. Only one node per protein name is kept: the stringId with the highest bitscore in `string_mapping.tsv` (a stringId with several queries uses its best bitscore; ties are resolved by keeping the first stringId in alphabetical order).
4. The script checks that every STRING node appears once, that every node has a bitscore, and that no protein name or stringId is repeated after de-duplication.

**Outputs** (in `results/06-ppi-network/<network>/output/`)

- `<network>_node_table.tsv`: all nodes with their annotation.
- `<network>_node_table_dedup_bitscore.tsv`: one node per protein name (bitscore rule above). This table is the one used in Cytoscape.

Both tables are tab-separated without quotes, because Cytoscape keeps the quote characters of CSV files and then matches 0 nodes.

## 2. Network construction in Cytoscape

Software: Cytoscape v3.10.5, stringApp v2.2.0 and yFiles v1.2.

1. In the **Network** tab, check that **STRING: protein query** is selected and paste the stringIds (`taxonId.uniprotId`) of `g*_node_table_dedup_bitscore.tsv`.
2. Select the species and the STRING parameters, then run the query (the same settings are used for every network):
   - Species: *Aedes aegypti* or *Aedes albopictus*, according to the network.
   - Network type: full STRING network.
   - Confidence (score) cutoff: 0.40.
   - Maximum additional interactors: 0.
   - Use Smart Delimiters: checked.
   - Load Enrichment Data: checked.
3. Remove the singletons (nodes without edges) and deselect the STRING style labels.
4. Import the complete `g*_node_table_dedup_bitscore.tsv` (not only the stringIds) with **File → Import → Table from File**. `string_id` is set as key and the remaining columns are kept as string values.
5. Style (set once; in later networks only the label mapping has to be changed):
   - **Style → More Properties…**: add Shape, Label Font Face and Label Font Size.
   - Lock node width and height.
   - Label: passthrough mapping of `protein_name`.
   - Node size, label font face (sans-serif, bold or semibold) and label font size increased for legibility.
6. Layout → **yFiles Remove Overlaps**.
7. Copy the style (menu ≡ → *Copy style*) and name it after the network with the suffix `STRING`, because the node colours assigned by stringApp are lost when a new network is imported. The style can be re-applied if the colours are needed again.
8. Rename the network collection to the group name and the network to its full descriptive name (underscore-separated), e.g. `g1_aae-all`.
9. Export the tables: node, edge, network (`* default_network.csv`) and enrichment.
10. Export the figure. In **Detach view**, enlarge the view to the full screen and use **Fit content**. Then **File → Export → Network to Image**:
    - SVG with *export text as font*,
    - PNG at zoom 500 %, *show all graphic details*, transparent background.

    Afterwards **Reattach view**.

Steps are repeated for every network.

## 3. PPI enrichment results

Only networks with a **PPI enrichment p-value ≤ 0.01** are reported, because the number of nodes decreased after the eggNOG annotation and the removal of repeated protein names. The p-value is the one calculated by STRING for each network (one test per network, no correction across networks; the minimum value reported by stringApp is 1e-16). All values come from the `* default_network.csv` file of each network.

One network (g7_aae-miR-11900-3p) reached p ≤ 0.01 but has only 3 nodes and 1 edge, so it is not reported.

Networks are ordered by p-value (smallest to largest) within each group.

### Pooled networks (G1–G4)

| Network | Nodes | Edges | Avg. node degree | Avg. local clustering coefficient | Expected edges | PPI enrichment p-value | Status |
|---|---|---|---|---|---|---|---|
| g1_aae-all | 1788 | 4126 | 4.62 | 0.347 | 3153 | 1e-16 | reported |
| g3_aae-all-down | 1477 | 2689 | 3.64 | 0.324 | 2016 | 1e-16 | reported |
| g2_aae-all-up | 495 | 373 | 1.51 | 0.311 | 277 | 2.74e-08 | reported |
| g3_aal-all-down | 671 | 658 | 1.96 | 0.273 | 555 | 1.12e-05 | reported |
| g1_aal-all | 1029 | 1495 | 2.91 | 0.262 | 1350 | 5.41e-05 | reported |
| g4_aae-all-common | 318 | 113 | 0.71 | 0.278 | 83 | 0.001 | reported |
| g2_aal-all-up | 576 | 477 | 1.66 | 0.289 | 419 | 0.0032 | reported |

### Per-miRNA networks (G5b–G7)

| Network | Nodes | Edges | Avg. node degree | Avg. local clustering coefficient | Expected edges | PPI enrichment p-value | Status |
|---|---|---|---|---|---|---|---|
| g7_aae-miR-305-5p_per-mirna-down | 154 | 45 | 0.58 | 0.241 | 19 | 2.49e-07 | reported |
| g7_aae-miR-3722-5p_per-mirna-down | 235 | 56 | 0.48 | 0.213 | 32 | 9.12e-05 | reported |
| g5b_aae-miR-124_per-mirna-common-down | 71 | 11 | 0.31 | 0.171 | 3 | 0.00029 | reported |
| g5b_aae-miR-2945-3p_per-mirna-common-down | 113 | 18 | 0.32 | 0.248 | 7 | 0.00036 | reported |
| g6_aae-miR-34-5p_per-mirna-up | 307 | 140 | 0.91 | 0.257 | 104 | 0.00047 | reported |
| g7_aae-miR-11900-3p_per-mirna-down | 3 | 1 | 0.67 | 0.667 | 0 | 0.00067 | not reported (too few nodes and edges) |
| g7_aae-miR-317-3p_per-mirna-down | 135 | 43 | 0.64 | 0.258 | 27 | 0.0021 | reported |
| g6_aal-miR-4728-5p_per-mirna-up | 140 | 49 | 0.7 | 0.218 | 32 | 0.0025 | reported |
| g6_aae-miR-34-3p_per-mirna-up | 87 | 23 | 0.53 | 0.292 | 12 | 0.0027 | reported |
| g7_aae-miR-33-5p_per-mirna-down | 65 | 10 | 0.31 | 0.185 | 4 | 0.0048 | reported |
| g7_aae-miR-5108-5p_per-mirna-down | 56 | 14 | 0.5 | 0.232 | 6 | 0.007 | reported |
| g7_aal-miR-277-3p_per-mirna-down | 39 | 6 | 0.31 | 0.128 | 2 | 0.0091 | reported |
| g7_aae-miR-210-5p_per-mirna-down | 73 | 10 | 0.27 | 0.164 | 5 | 0.0367 | not reported (p > 0.01) |
| g7_aae-miR-1000-5p_per-mirna-down | 55 | 4 | 0.15 | 0.145 | 2 | 0.0687 | not reported (p > 0.01) |
| g6_aal-miR-970-3p_per-mirna-up | 24 | 1 | 0.08 | 0.083 | 1 | 0.5899 | not reported (p > 0.01) |

## 4. Interactive networks in NDEx

The networks with PPI enrichment p-value ≤ 0.01 (18 networks, those with status *reported* above) are uploaded to [NDEx](https://www.ndexbio.org/) for interactive viewing. CyNDEx-2 v3.7.3 cytoscape app was installed first.

The 18 NDEx networks are:

- [g1_aae-all](https://www.ndexbio.org/viewer/networks/6d5c8dcc-03b6-11f2-a65b-005056ae3c32?accesskey=35d68152fb186338c561d77db3c8605ccad7079f599bf6b104492f02df04e7f6)
- [g1_aal-all](https://www.ndexbio.org/viewer/networks/69e565a8-03fc-11f2-a65b-005056ae3c32?accesskey=7ba2c020b7519f6e8a913ec44f241b8bc163de10af6a3cdaeaa633108c0a6f1a)
- [g2_aae-all-up](https://www.ndexbio.org/viewer/networks/b799f9ab-03fc-11f2-a65b-005056ae3c32?accesskey=3342a180a8ce44b935103758fc96fcfc8e7b845a1bfb2785bf8163d14a7aa696)
- [g2_aal-all-up](https://www.ndexbio.org/viewer/networks/f942244e-03fc-11f2-a65b-005056ae3c32?accesskey=8eede9c48021a867e657bdff7a0ab2ac6cf9a3399e3c051a4a46e030eddc2885)
- [g3_aae-all-down](https://www.ndexbio.org/viewer/networks/2dc570b1-03fd-11f2-a65b-005056ae3c32?accesskey=6fade3d53228d1d371afd7111606ffd3ae14e0a7840a57ff0d18c5a1e8d2a64e)
- [g3_aal-all-down](https://www.ndexbio.org/viewer/networks/d8ff8424-03fd-11f2-a65b-005056ae3c32?accesskey=f8a7fcecde075352d759f1650576ea18a68377c6d4420a83bdf66db6e991e950)
- [g4_aae-all-common](https://www.ndexbio.org/viewer/networks/65471387-03fe-11f2-a65b-005056ae3c32?accesskey=c7b894fad2a9faf252dde535923a647f54a27b2d9e2c22f69887b2af3898fc33)
- [g5b_aae-miR-124_per-mirna-common-down](https://www.ndexbio.org/viewer/networks/680667c8-0458-11f2-a65b-005056ae3c32?accesskey=2a45d3723f97d190d22675fb1b72ecab7bb9f4b7de827fd364446158a23421e8)
- [g5b_aae-miR-2945-3p_per-mirna-common-down](https://www.ndexbio.org/viewer/networks/ad10d03b-0458-11f2-a65b-005056ae3c32?accesskey=d8b5358dfed39796b50ce9f8297b703d929360175c18f49fa75692eb34a71c67)
- [g6_aae-miR-34-3p_per-mirna-up](https://www.ndexbio.org/viewer/networks/53d452de-045d-11f2-a65b-005056ae3c32?accesskey=4a7cbe14f53a5da775cfc2167b40bd177a9bd7a1024e7b1c147d473b83bf88cf)
- [g6_aae-miR-34-5p_per-mirna-up](https://www.ndexbio.org/viewer/networks/247a2c31-045e-11f2-a65b-005056ae3c32?accesskey=28732ed052318baf8ca463c427ddcb7aca5978b544546ae8635390b054ad47d4)
- [g6_aal-miR-4728-5p_per-mirna-up](https://www.ndexbio.org/viewer/networks/5ed9b714-045e-11f2-a65b-005056ae3c32?accesskey=bc073eeb66c357e11c05d5115e0d2d86c55fd09fc9120879064a2f2a17fc7244)
- [g7_aae-miR-33-5p_per-mirna-down](https://www.ndexbio.org/viewer/networks/fe501807-0460-11f2-a65b-005056ae3c32?accesskey=a81a626e2cfa2280fcee3b0ddd03b6dd40b2b9c43e8aad647ee81fdabb64914c)
- [g7_aae-miR-305-5p_per-mirna-down](https://www.ndexbio.org/viewer/networks/4d0c30fa-0461-11f2-a65b-005056ae3c32?accesskey=ae07d09e9bbdbd2ff987183d01794c93f48ab118460c0aa497524273cce3645f)
- [g7_aae-miR-317-3p_per-mirna-down](https://www.ndexbio.org/viewer/networks/865bd27d-0461-11f2-a65b-005056ae3c32?accesskey=cd6c9e6172d42c1d68e0700680ee1923623b311e63095da40eb00d38d716a4e3)
- [g7_aae-miR-3722-5p_per-mirna-down](https://www.ndexbio.org/viewer/networks/bbf63430-0461-11f2-a65b-005056ae3c32?accesskey=5227f1a0dc7ace3bef215b4ce7b72b1338832703bb484beffd8e2937bf21348f)
- [g7_aae-miR-5108-5p_per-mirna-down](https://www.ndexbio.org/viewer/networks/bac14133-0462-11f2-a65b-005056ae3c32?accesskey=ce9e552e185da1068484eaf349715828499a2f08e607fa7a686f01ad3d9cabcb)
- [g7_aal-miR-277-3p_per-mirna-down](https://www.ndexbio.org/viewer/networks/2f2e3f56-0463-11f2-a65b-005056ae3c32?accesskey=df399fc9afa846cfee4751872c8d2b8ed8282f6940791b40e5d6d0e7a1992e8d)

## Software versions

R 4.6.2. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| dplyr | 1.2.1 |
| stringr | 1.6.0 |
| tidylog | 1.1.0 |
| tidyr | 1.3.2 |
