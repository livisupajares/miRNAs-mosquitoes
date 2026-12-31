# 02 - Similarities between miRNAs of Aedes aegypti and Aedes albopictus

Scripts that look for DENV-responsive miRNAs that are shared between *Aedes aegypti* (aae) and *Aedes albopictus* (aal). The input is the set of mature sequences isolated in `scripts/01-isolating-mature-sequences/`. The shared miRNAs are compared first by name and then by sequence (global pairwise alignment).

This document is written so that its methods, parameters and results can be moved into a manuscript. Every number in the results section comes from the CSV files listed under [Outputs](#outputs).

## Scripts

| Script | Purpose |
| --- | --- |
| `01-common-mirna-names-aae-aal.R` | Finds miRNAs that have the same name in both species (after removing the `aae-` and `aal-` prefixes) and writes them as FASTA. |
| `02-pairwise-alignment-global.R` | Aligns every aal miRNA against every aae miRNA, keeps the best aae partner of each aal miRNA, calls a pair "shared" using percent identity and internal gaps, checks the seed region, tests how stable the result is to the parameters, and writes tables, FASTA files and figures. |

Run both from the repository root, because the paths are relative (the script sources `scripts/functions.R` for `df_2_fasta()`).

## Why compare by sequence and not only by name

- *Ae. albopictus* has no miRNA entries in miRBase. The aal names and sequences are used as reported in the source papers.
- The aae names follow miRBase v22.1 / v23.1. Names changed between versions, so the same miRNA can carry different names (for example `aae-miR-275-5p` became `aae-miR-275-2-3p`, and the sequence is almost identical).
- Some sequences are isomiRs (variants with shifted or trimmed ends) taken as reported in the original studies, not the miRBase canonical sequence.

For these reasons a name match misses real counterparts. Matching by name found 5 miRNAs shared by both species (miR-2945-3p, miR-124, miR-281-3p, miR-317-3p and miR-8-3p). The alignment recovers these 5 and 5 more that are named differently (see [Results](#results-summary)).

## Input

| File | Contents | Records |
| --- | --- | --- |
| `sequences/01-isolating-mature-sequences/aal_mat_denv_up_down.fasta` | *Ae. albopictus* DENV up- and down-regulated mature miRNAs (24 up, 22 down) | 46 |
| `sequences/01-isolating-mature-sequences/aae_mat_denv_up_down.fasta` | *Ae. aegypti* DENV up- and down-regulated mature miRNAs (4 up, 28 down) | 32 |

Sequences are RNA (U, not T). The expression direction of each miRNA is read from `results/00-isolating-mature-sequences/*_mat_denv_up_seq.csv` and `*_mat_denv_down_seq.csv`.

## Method

### 1. Global pairwise alignment

Each of the 46 aal miRNAs is aligned against each of the 32 aae miRNAs (1,472 alignments) with `pwalign::pairwiseAlignment(type = "global")`.

Global alignment (Needleman-Wunsch) aligns both sequences from end to end. It is used because mature miRNAs are short (about 18-24 nt) and the question is whether the two whole miRNAs are the same molecule. A local alignment (Smith-Waterman) would score only the best matching stretch and would hide length differences and 5' shifts, which matter for the seed.

### 2. How the score is measured

The alignment score is the value the algorithm maximizes. In `pwalign`, `gapOpening` is the cost of starting a gap and `gapExtension` is the cost added along the length of the gap [1][2]. The documentation does not print a formula. The following one reproduces every score in this analysis:

```
score = (matches x match_score) - (mismatches x |mismatch_score|) - sum over gaps of (gap_open + n x gap_ext)
```

n is the gap length, so a 1-nt gap costs 5 + 1 x 2 = 7 and a 3-nt gap costs 5 + 3 x 2 = 11.

Worked checks against the output (match = 1, mismatch = -1, gap_open = 5, gap_ext = 2):

| Rank | Pair | Calculation | Score |
| --- | --- | --- | --- |
| 1 | aal-miR-10-5p vs aae-miR-10 | 22 matches, no gaps | 22 |
| 2 | aal-miR-281-3p vs aae-miR-281-3p | 22 matches, one 1-nt end gap: 22 - 7 | 15 |
| 8 | aal-miR-124 vs aae-miR-124 | 19 matches, one 3-nt end gap: 19 - 11 | 8 |
| 9 | aal-miR-33b-5p vs aae-miR-33-5p | 17 matches, a 3-nt gap and a 1-nt gap at the ends: 17 - 11 - 7 | -1 |
| 10 | aal-miR-2a-3p vs aae-miR-2b-3p | 17 matches, 1 mismatch, a 1-nt and a 2-nt end gap: 17 - 1 - 7 - 9 | 0 |

**Why a score of 0 or -1 can still be a good alignment.** Global alignment penalizes end gaps. For miRNAs of about 20 nt, two end gaps cost about as much as all the matches. The score therefore combines identity with a penalty for length differences and 5'/3' offsets. It does not show whether the alignment has gaps inside the sequence, which is the criterion used here. For that reason the score is only used to break ties, and the call is made with percent identity and the internal gap count.

### 3. Percent identity (PID4)

`pwalign::pid()` has four definitions of percent identity. They differ only in the denominator [3][4]:

| Type | Denominator |
| --- | --- |
| PID1 | aligned positions plus internal gap positions |
| PID2 | aligned positions (gaps not counted) |
| PID3 | length of the shorter sequence |
| PID4 | average length of the two sequences |

PID4 is used. PID1 to PID3 can report 100% for two miRNAs that differ by an extra end base, while PID4 is lowered by any length difference, which suits isomiR-like variants. For example, rank 2 has 22 identical positions and lengths of 22 and 23 nt, so PID4 = 22 / 22.5 = 97.8%. The choice of the denominator changes the reported identity by up to 11.5%, so the method must be stated [4].

### 4. Best partner and the "shared" call

For each aal miRNA, the aae miRNA with the highest PID4 is its best partner. Ties are broken by the alignment score. Only one partner is kept per aal miRNA, so an aae miRNA can be the partner of several aal miRNAs (for example aae-miR-2945-3p appears twice).

A pair is called **shared** when both conditions hold:

1. PID4 >= 80%.
2. Zero internal gaps. An internal gap is a gap column between the first and the last column where both sequences have a base. End gaps are not counted. This is the rule "an alignment is good as long as there are no gaps in the middle".

On this dataset the two conditions agree: ranks 1-10 have no internal gaps and PID4 of 87.2% or more, and ranks 11-20 all have internal gaps (1-4) and PID4 of 72.3% or less.

### 5. Seed comparison

The seed (nucleotides 2-8 from the 5' end) drives target recognition. 5'-isomiRs have a shifted seed and different targets, while 3' differences do not change it [5][6][7][8]. Percent identity cannot capture this, so seed mismatches are counted on the original sequences (positions 2-8 of each sequence), not on the alignment. A 1-nt 5' offset therefore shows up as several seed mismatches even when PID4 is above 95%.

The seed mismatch count is used to rank pairs for the main figure: pairs with 0 seed mismatches have an identical seed.

**Shared miRNA pairs used in the analysis.** Among the 10 alignments with PID4 >= 80% and no internal gaps, the 5 with 0 seed mismatches are taken as the shared miRNA pairs for the analysis (aae miRNA with its aal counterpart):

- aae-miR-10 and aal-miR-10-5p
- aae-miR-124 and aal-miR-124
- aae-miR-276-2-3p and aal-miR-276-5p
- aae-miR-281-3p and aal-miR-281-3p
- aae-miR-2945-3p and aal-miR-2945-3p

The other 5 alignments (ranks 5, 6, 7, 9 and 10) have 5-7 seed mismatches and are not used as shared pairs.

**Why the seed is used as the criterion.** The seed is the most constrained region of mammalian mature miRNAs, more than the rest of the mature sequence, the star sequence and the loop [10]. In teleosts, major strands are under stronger purifying selection than minor strands, especially in the seed and the 3'-complementary region [11], and few miRNA paralogs change their seed after genome duplication [12]. A single nucleotide substitution in the seed changes the spectrum of targets by more than 50% [13], and sites where pairing at the 3' end compensates for a seed mismatch are less than 2% of the conserved sites detected in human 3' UTRs [14]. MicroRNAs are grouped into families by the identity of the extended seed (nucleotides 2-8), and members of one family share the same predicted targets [15,16]. The homolog search tool miRNAminer filters candidates on 100% conservation of the seed (nucleotides 2-8) [17]. Two miRNAs with an identical seed are therefore expected to recognise the same seed-matching sites even when the rest of the sequence has diverged, whereas a high whole-sequence identity does not ensure this (see the 1-nt 5' offset pairs).

Limits of this criterion: an identical seed does not establish orthology, which also uses genomic synteny [10,18]; the 3' end can still contribute to target recognition [14,19]; and the seed depends on the exact 5' end of the reported sequence, which can shift between isomiRs [20].

### 6. Sensitivity analysis

No paper was found that gives match, mismatch or gap values for comparing two mature miRNAs, so the parameters are tested empirically. The alignment is repeated over a grid of 18 combinations, and for each one the best partners and the shared calls are recomputed (using the same PID4 and internal gap rules). A pair that is shared under all combinations does not depend on the parameter choice. This is controlled by `run_sensitivity` in the script.

### Parameters

| Parameter | Value | Where | Rationale |
| --- | --- | --- | --- |
| Alignment type | global | `pairwiseAlignment(type = )` | Whole short miRNAs are compared end to end. |
| Match score | +1 | `match_score` | Makes the score reflect identity directly. |
| Mismatch score | -1 | `mismatch_score` | Same scale as the match. Tested at -2 in the sensitivity analysis. |
| Substitution matrix | `nucleotideSubstitutionMatrix(baseOnly = TRUE, type = "RNA")` | `sub_mat` | Only A, C, G and U. The script checks that U is present. |
| Gap opening | 5 | `gap_open` | A 1-nt gap (7) costs more than a mismatch (2), so alignments prefer mismatches over gaps. This suits isomiRs that differ by one or two bases. |
| Gap extension | 2 | `gap_ext` | Each additional gapped base costs 2. |
| Percent identity | PID4 | `pid_type` | Lowered by length differences [3][4]. |
| Identity threshold | 80% | `pid_threshold` | See the note below. |
| Maximum internal gaps | 0 | `max_internal_gaps` | The rule of no gaps in the middle. |
| Seed region | nt 2-8 | `seed_start`, `seed_end` | Standard seed definition. |
| Sensitivity grid | gap_open in {2, 5, 10}; gap_ext in {1, 2, 4}; mismatch in {-1, -2}; match = 1 | `param_grid` | 18 combinations. The baseline (5, 2, -1) is part of the grid. |
| Rows kept in the table | 20 | `best_matches[1:min(20, ...)]` | Shows the shared pairs and the next closest ones. |
| Supplementary figures | top 10 shared pairs | `top_n_figures` | The 10 pairs above the break in identity. |
| Main figures | shared pairs with seed mismatches = 0 | `main_rows` | Pairs most likely to share targets. |
| Figure style | `ggmsa`, `Chemistry_NT` colors, `char_width = 0.5`, 12 x 3 in, 300 dpi PNG and PDF | `save_alignment_figure()` | |

**The 80% threshold.** No source supports a specific identity threshold for miRNAs. The studies on percent identity used proteins and only support the choice of the denominator [3][4]. The 80% value was chosen after looking at the data: PID4 drops from 87.2% at rank 10 to 72.3% at rank 11, and any threshold between about 73% and 87% returns the same 10 pairs. State this in the manuscript as a data-driven cut, not a literature value. The sensitivity analysis does not test the threshold.

## Outputs

### `results/01-similarities-mirna-aedes/`

| File | Contents |
| --- | --- |
| `top_pairs_results.csv` | One row per pair for the 20 best matches. Columns: `rank`, `albo_name`, `aegypti_name`, `albo_regulation`, `aegypti_regulation`, `pct_id` (PID4), `score`, `n_internal_gaps`, `shared`, `seed_mm` (seed mismatches), `seed_match` (seed_mm == 0), `in_top10`, `seed_rank`, `main_figure_n`, `albo_seq`, `aegypti_seq`. `rank` orders by shared, identity, then score. `seed_rank` orders the shared pairs by seed mismatches, then identity. `main_figure_n` is the number of the file `main_figure_alignment_<n>`. |
| `sensitivity_summary.csv` | 18 rows, one per parameter combination: `n_mirnas`, `n_shared`, and `n_same_best_partner` (aal miRNAs whose best aae partner equals the baseline partner). |
| `sensitivity_pair_stability.csv` | One row per pair that was shared in at least one combination, with `n_combos_shared` and `prop_combos_shared`. This is the table to cite for robustness. |
| `sensitivity_best_partners.csv` | 828 rows (46 aal miRNAs x 18 combinations): best partner, `pct_id`, `n_internal_gaps`, `shared` and the parameters. It allows following a miRNA that is close to the threshold. |

### `sequences/02-similarities-mirna-aedes/`

| File | Contents |
| --- | --- |
| `aae_denv_match.fasta`, `aal_denv_match.fasta` | The 5 miRNAs with the same name in both species (script 01). |
| `top10_shared_pairs.fasta` | Both original sequences (no gaps) of each of the 10 shared pairs. |
| `main_figure_seed_pairs.fasta` | Both sequences of the 5 identical-seed pairs used in the main figure. |

FASTA headers are `<miRNA name>_rank<rank>`, because an aae miRNA can pair with several aal miRNAs.

### Figures

Written to `fig_dir`, which is a hard-coded path outside the repository so the repository stays small. Change `fig_dir` in the script if the folder changes.

- `pairwise_alignment_rank_<rank>.png` / `.pdf`: supplementary figures, top 10 shared pairs. The subtitle shows PID4, score, seed mismatches and internal gaps.
- `main_figure_alignment_<n>.png` / `.pdf`: main figures, the 5 identical-seed pairs. The title keeps the rank, so `main_figure_alignment_5` is "Rank 8".

## Results summary

Of 46 aal miRNAs, 10 have an aae partner that is shared (PID4 >= 80% and no internal gaps). The next best partners (ranks 11-20) have PID4 of 72.3% or less and 1-4 internal gaps.

| Rank | aal miRNA (regulation) | aae miRNA (regulation) | PID4 (%) | Score | Seed mismatches | Group |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | aal-miR-10-5p (down) | aae-miR-10 (down) | 100.0 | 22 | 0 | Identical seed |
| 2 | aal-miR-281-3p (up) | aae-miR-281-3p (down) | 97.8 | 15 | 0 | Identical seed |
| 3 | aal-miR-276-5p (up) | aae-miR-276-2-3p (down) | 97.7 | 14 | 0 | Identical seed |
| 4 | aal-miR-2945-3p (up) | aae-miR-2945-3p (down) | 97.7 | 14 | 0 | Identical seed |
| 5 | aal-miR-8-3p (down) | aae-miR-8-3p (down) | 95.7 | 8 | 6 | 1-nt 5' offset |
| 6 | aal-miR-2945b-3p (up) | aae-miR-2945-3p (down) | 95.2 | 6 | 7 | 1-nt 5' offset |
| 7 | aal-miR-317-3p (down) | aae-miR-317-3p (down) | 93.0 | 4 | 6 | 1-nt 5' offset |
| 8 | aal-miR-124 (down) | aae-miR-124 (down) | 92.7 | 8 | 0 | Identical seed |
| 9 | aal-miR-33b-5p (up) | aae-miR-33-5p (down) | 89.5 | -1 | 5 | Related family members |
| 10 | aal-miR-2a-3p (up) | aae-miR-2b-3p (down) | 87.2 | 0 | 7 | Related family members |

- **Identical seed (main figure):** 5 pairs (ranks 1, 2, 3, 4, 8). These are the shared miRNA pairs used in the analysis (section 5).
- **1-nt 5' offset:** ranks 5, 6 and 7 have an identical core sequence, but one miRNA starts one nucleotide earlier, which shifts the seed (6-7 mismatches). They may be isomiRs or annotation differences. This was not checked against miRBase or the source papers.
- **Related family members:** ranks 9 and 10 have lower identity and different paralog names, so they are related, not the same miRNA.
- **Renamed pairs:** 5 of the 10 pairs have the same name in both species (ranks 2, 4, 5, 7 and 8), which name matching also finds. The other 5 are named differently (ranks 1, 3, 6, 9 and 10), and only the sequence comparison finds them.
- **Expression direction:** 4 pairs are down-regulated in both species (ranks 1, 5, 7, 8). The other 6 are up-regulated in aal and down-regulated in aae. No pair is up-regulated in both species. Among the 5 main-figure pairs, 2 are concordant (miR-10 and miR-124) and 3 are discordant (miR-281-3p, miR-276 and miR-2945-3p). Only 4 aae miRNAs are up-regulated in the input, which limits how many concordant up pairs are possible.
- **Close but excluded:** ranks 11 and 12 (aal-miR-286b and aal-miR-286a-3p vs aae-miR-2945-3p) have an identical seed but one internal gap and PID4 of 72.3% and 69.6%. They are excluded by the no-internal-gap rule. They can be reported as a separate shared-seed category.
- **Score:** shared pairs have scores from -1 to 22. The low scores are the end gap penalties described above and do not mean a poor alignment.

### Sensitivity analysis

- `n_shared` is 10 in all 18 parameter combinations.
- All 10 pairs are shared in 18 of 18 combinations (`prop_combos_shared` = 1), and no other pair is ever shared.
- `n_same_best_partner` ranges from 13 to 46 (46 is the baseline by definition). This is expected: the 36 aal miRNAs without a real counterpart receive whichever aae miRNA scores slightly higher under each setting. It does not affect the 10 shared pairs.
- Not tested: the 80% threshold, the PID4 choice, and very cheap gaps (gap opening below 2). The result is stable mainly because of the wide gap in identity between rank 10 (87.2%) and rank 11 (72.3%).

<!--
## Suggested text for the manuscript

**Methods.** Mature miRNA sequences of *Ae. aegypti* (n = 32) and *Ae. albopictus* (n = 46) responding to DENV-2 were compared by global pairwise alignment (Needleman-Wunsch, `pwalign::pairwiseAlignment`, R) with a match score of +1, a mismatch score of -1, a gap opening penalty of 5 and a gap extension penalty of 2. Percent identity was calculated as identical positions divided by the mean length of the two sequences (PID4 in `pwalign`) [3][4]. For each *Ae. albopictus* miRNA, the *Ae. aegypti* miRNA with the highest percent identity was kept. A pair was considered shared when percent identity was at least 80% and the alignment had no internal gaps. The seed region (nucleotides 2-8) was compared on the original sequences. Robustness was assessed by repeating the analysis over 18 combinations of gap opening (2, 5, 10), gap extension (1, 2, 4) and mismatch score (-1, -2).

**Results.** Ten *Ae. albopictus* miRNAs had a shared *Ae. aegypti* counterpart (percent identity 87.2-100%). Five pairs had an identical seed. All ten pairs were identified under all 18 parameter combinations.

The numbers in these paragraphs are to be checked against the CSV files before submission, and the sources below cited. The sources have not been re-read in full yet (see the reminder at the end of this file).

-->

## Limitations

- The gap penalties and the mismatch score are not taken from a reference for miRNAs. They are justified only by the sensitivity analysis.
- The 80% threshold is data-driven (see above).
- Only the best aae partner of each aal miRNA is evaluated. The reverse direction (best aal partner of each aae miRNA) is not computed.
- The 1-nt offset pairs (ranks 5-7) may reflect isomiR annotation. Check them against miRBase and the source papers before reporting them as the same miRNA.
- The sequences of both species are taken as reported in the source studies. Results depend on those reported isomiR sequences.
- Not done: positive and negative controls (conserved miRNAs and shuffled sequences) and a Z-score against randomized sequences, which Raghava and Barton found tracks similarity better than percent identity for proteins [4].
- A seed-based call does not test orthology and does not cover target recognition by the 3' end (section 5). No study of seed conservation in *Aedes* was found; the supporting studies are from mammals, teleosts and other metazoans.

## Software versions

R 4.6.2; Bioconductor 3.24. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| Biostrings | 2.82.0 |
| ggmsa | 1.20.0 |
| ggplot2 | 4.0.5 |
| pwalign | 1.10.0 |

## Sources
1. Aboyoun P. Pairwise sequence alignments [Internet]. pwalign package vignette, Bioconductor 3.21; 2025 Jan 22 [cited 2026 Dec 30]. Available from: https://bioconductor.statistik.tu-dortmund.de/packages/3.21/bioc/vignettes/pwalign/inst/doc/PairwiseAlignments.pdf
2. Aboyoun P, Gentleman R. pwalign: perform pairwise sequence alignments [Internet]. Bioconductor; [cited 2026 Dec 30]. doi:10.18129/B9.bioc.pwalign. Available from: https://bioconductor.org/packages/pwalign
3. May ACW. Percent sequence identity: the need to be explicit. Structure. 2004;12(5):737-8. doi:10.1016/j.str.2004.04.001
4. Raghava GPS, Barton GJ. Quantification of the variation in percentage identity for protein sequence alignments. BMC Bioinformatics. 2006;7:415. doi:10.1186/1471-2105-7-415
5. Manzano M, Forte E, Raja AN, Schipma MJ, Gottwein E. Divergent target recognition by coexpressed 5'-isomiRs of miR-142-3p and selective viral mimicry. RNA. 2015;21(9):1606-20. doi:10.1261/rna.048876.114
6. Nersisyan S, Gorbonos A, Makhonin A, Zhiyanov A, Shkurnikov M, Tonevitsky A. isomiRTar: a comprehensive portal of pan-cancer 5'-isomiR targeting. PeerJ. 2022;10:e14205. doi:10.7717/peerj.14205
7. Bofill-De Ros X, Yang A, Gu S. IsomiRs: expanding the miRNA repression toolbox beyond the seed. Biochim Biophys Acta Gene Regul Mech. 2020;1863(4):194373. doi:10.1016/j.bbagrm.2019.03.005
8. Tan GC, Dibb N. IsomiRs have functional importance. Malays J Pathol. 2015;37(2):73-81. PMID: 26277662
9. Gagniuc PA, Gagniuc E. The sequence alignment problem: boundary conditions as the unifying principle. Brief Bioinform. 2026;27(3):bbag333. doi:10.1093/bib/bbag333 (background on global and local alignment and on parameter bias)
10. Power S, Huang Z. Comparative genomics reveals deep conservation and lineage-specific evolution of mammalian microRNAs. bioRxiv [Preprint]. 2025 Dec 25. doi:10.64898/2025.12.23.696236 (the seed is the most constrained region of mammalian miRNAs)
11. Desvignes T, Sydes J, Montfort J, Bobe J, Postlethwait JH. Evolution after whole-genome duplication: teleost microRNAs. Mol Biol Evol. 2021;38(8):3308-31. doi:10.1093/molbev/msab105
12. Peterson KJ, Beavan A, Chabot PJ, McPeek MA, Pisani D, Fromm B, et al. MicroRNAs as indicators into the causes and consequences of whole-genome duplication events. Mol Biol Evol. 2022;39(1):msab344. doi:10.1093/molbev/msab344
13. Hill CG, Jabbari N, Matyunina LV, McDonald JF. Functional and evolutionary significance of human microRNA seed region mutations. PLoS One. 2014;9(12):e115241. doi:10.1371/journal.pone.0115241
14. Friedman RC, Farh KK, Burge CB, Bartel DP. Most mammalian mRNAs are conserved targets of microRNAs. Genome Res. 2009;19(1):92-105. doi:10.1101/gr.082701.108
15. Bartel DP. Metazoan microRNAs. Cell. 2018;173(1):20-51. doi:10.1016/j.cell.2018.03.006
16. Bartel DP. MicroRNAs: target recognition and regulatory functions. Cell. 2009;136(2):215-33. doi:10.1016/j.cell.2009.01.002
17. Artzi S, Kiezun A, Shomron N. miRNAminer: a tool for homologous microRNA gene search. BMC Bioinformatics. 2008;9:39. doi:10.1186/1471-2105-9-39
18. Langschied F, Leisegang MS, Brandes RP, Ebersberger I. ncOrtho: efficient and reliable identification of miRNA orthologs. Nucleic Acids Res. 2023;51(13):e71. doi:10.1093/nar/gkad467
19. Łaski A, Brümmer A, Lucic M, Federici E, Mestres-Pascual I, Imig J, et al. Seedless 3' pairing enables miR-17 family miRNAs to seize let-7 target sites. Nucleic Acids Res. 2026;54(15):gkag767. doi:10.1093/nar/gkag767
20. Wheeler BM, Heimberg AM, Moy VN, Sperling EA, Holstein TW, Heber S, et al. The deep evolution of metazoan microRNAs. Evol Dev. 2009;11(1):50-68. doi:10.1111/j.1525-142X.2008.00302.x

No source in this list validates the specific gap penalties or the 80% threshold.

<!-- 
> **Reminder (TODO): re-check the sources before submission.**
> - The authors, year, journal and DOI of sources 3 to 10 were checked against PubMed and bioRxiv on 2026-12-30. The papers were not re-read in full: open each one and confirm the claim it is cited for.
> - Sources 9 and 10 are background only. Source 10 is a bioRxiv preprint (not peer reviewed); bioRxiv listed no journal version on 2026-12-30.
> - Sources 3 and 4 study proteins. They support the choice of the PID denominator, not any identity threshold for miRNAs.
> - The 1-nt 5' offset pairs (ranks 5-7) still need to be checked against miRBase and the source papers.
> - Check that the text in the manuscript still matches the CSV files if the script is re-run with different data or parameters.
-->
