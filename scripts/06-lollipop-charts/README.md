# 06 - FDR lollipop charts of the immune enrichments

This folder draws the false discovery rate (FDR) of the immune-related enriched terms of the predicted targets of the DENV-2 responsive miRNAs of *Aedes aegypti* (aae) and *Aedes albopictus* (aal), one lollipop chart per group. **What matters most is to see at a glance which immune (or immune-adjacent) terms, or possible mobile-element terms, are the most strongly enriched in each group.**

The step has one script, `01-tidy-fold-enrichment-graph.R`, which uses the tidyplots package. Run it from the repository root, because the paths are relative.

Every number in this document comes from a file of the repository. The file is named where it matters.

> The script is in `scripts/06-lollipop-charts/`, its table goes to `results/05-lollipop-charts/` and its figures to `figures/fdr-plots/` (the number of the results folder follows the target-network step, the number of the script follows the order of the pipeline).

## Contents

1. [The short version](#the-short-version)
2. [The figures](#the-figures)
3. [Step by step](#step-by-step)
4. [Output files and columns](#output-files-and-columns)
5. [Things to keep in mind](#things-to-keep-in-mind)
6. [Order to run everything](#order-to-run-everything)

## The short version

In words:

1. The fused STRING enrichment tables (`all-stringdb.csv` and `per-mirna-stringdb.csv`) are read, and `neg_log_fdr = -log(false_discovery_rate)` (natural logarithm) is added.
2. Only the rows with `is_immune_non_domain == "yes"` of groups G2, G3 and G4 (all targets) and G6 (per miRNA) are kept. G1 is not used. This gives **24 terms**, the ones of the tab "paper immune enrich" of the STRING parameters document. The script stops if the filter does not give 24.
3. One lollipop chart is drawn per group (and per species). The FDR is on the x axis, the terms are on the y axis sorted by FDR (the lowest on top), and the colour is `-log(FDR)`.
4. The weak enrichments (aal-miR-970-3p and aal-miR-998) are not in the main figures: they go in a separate figure for the supplementary material.
5. A table with every plotted value and the figure it is in is saved next to the figures.

## The figures

| Figure (file in `figures/fdr-plots/`) | Group | Terms | Broken x axis |
| --- | --- | --- | --- |
| `aae_g2_up_immune_fdr.pdf` | aae G2, up-regulated miRNAs, all targets | 3 | no |
| `aae_g3_down_immune_fdr.pdf` | aae G3, down-regulated miRNAs, all targets | 11 | yes |
| `aae_g4_common_immune_fdr.pdf` | aae G4, common miRNAs | 2 | no |
| `aal_g2_up_immune_fdr.pdf` | aal G2, up-regulated miRNAs, all targets | 3 | yes |
| `aal_g3_down_immune_fdr.pdf` | aal G3, down-regulated miRNAs, all targets | 2 | no |
| `aal_g6_miR-87_up_immune_fdr.pdf` | aal G6, aal-miR-87 | 1 | no |
| `aal_g6_weak_supplementary_fdr.pdf` | aal G6, aal-miR-970-3p and aal-miR-998 (supplementary) | 2 | no |

(The number of terms per figure is counted in `results/05-lollipop-charts/fdr_plot_data.csv`. The groups are described in `scripts/04-enrichment/README.md`.)

How the groups were chosen, and what was left out:

- **G1 is not used**, because the same enrichments appear in G2 and G3 (up and down).
- **Enrichment is reported by FDR only** (FDR <= 0.01, the cutoff of the STRING export).
- **Weak enrichments.** aal-miR-970-3p (Attenuation phase and Cdc37) and aal-miR-998 (Antimicrobial peptide production) pass the FDR cutoff, but each rests on very few nodes that are near-identical gene copies in the *Ae. albopictus* annotation (see `scripts/05-target-networks/README.md`). They are listed in `weak_mirnas` at the top of the script and are drawn only in the supplementary figure. The script checks that the supplementary figure holds only these terms and that the main figures hold none of them.
- **"Immune" includes immune-adjacent terms and possible mobile-element terms.** Terms like reverse transcriptase are kept as possible but not conclusive, because the annotation of these species is incomplete.

## Step by step

### Reading and filtering

- The tables are read from `results/03-enrichment/03-fused-enrichments-by-species/` (`path_in`).
- The groups used are set at the top of the script (`groups_used` for `all-stringdb.csv`, `mirna_groups_used` for `per-mirna-stringdb.csv`).
- **Term labels.** "Mixed, incl." is removed from the term names, as in the network tables, the terms of the per-miRNA group start with the miRNA (`aal-miR-87: ...`), and the text is wrapped at 30 characters per line (`label_width`).

### Drawing (`plot_fdr()`)

- **Colour.** `colors_diverging_icefire` on `-log(FDR)`, with about six legend breaks and two decimals in the legend (`breaks_extended(6)`, `number_format(accuracy = 0.01)`).
- **Visibility.** A thin grey stem and a dark point outline are drawn under the coloured layers, so that near-white values (the middle of the colour scale) stay visible. They have no mapped colour, so the legend is not changed.
- **Size.** The width is the tidyplots default (small but readable figures). The height grows with the number of terms: 9 mm per term, 50 mm at least.
- **Broken x axis** (`brk = c(a, b)` in `figures`). Used where a few very small FDR values sit next to the axis, so that they can be told apart: the axis is shown from 0 to `a` (enlarged) and from `b` to the largest value, the part between `a` and `b` is cut out and marked with `//` on the axis line, and the stems stay continuous. **The two parts have different scales**, so distances across the cut are not to scale. In aal G2 the cut falls in a real gap of the data (FDR 9.51e-06 against 1.1e-03 and 1.7e-03). In aae G3 there is no gap: the cut (5.5e-04 to 6.5e-04) was chosen to separate the three smallest FDR values. The ticks of this figure are set by hand (`brk_ticks`) so that the labels do not overlap.
- **Hand-set ticks without a break** (`x_ticks`). Used in the aal-miR-87 figure (0, 0.00005, 0.0001), because the default labels overlap.

### Table of plotted values

The script ends by writing every plotted term with its figure name, and stops if a term is in no figure or in more than one.

## Output files and columns

In `figures/fdr-plots/`: one `.pdf` per figure (see the table above).

In `results/05-lollipop-charts/`:

| File | Content |
| --- | --- |
| `fdr_plot_data.csv` | One row per plotted term (24). Columns: `figure`, `species`, `group`, `mirna` (`NA` in the all-targets groups), `term_ID`, `term_description`, `observed_gene_count`, `background_gene_count`, `false_discovery_rate`, `neg_log_fdr`. |

## Things to keep in mind

- **The x axes are not the same in all the figures.** Each figure has its own range, and the two broken axes have two scales (see above).
- **The aal-miR-87 figure has one term**, so its colour legend is a single colour and carries no information.
- **Both species are poorly annotated, *Ae. albopictus* much worse.** Most aal terms are retrotransposon-related. This is the annotation, not a failure of the pipeline.
- **Mobile elements.** Reverse transcriptase and similar terms are kept as possible but not conclusive.
- **If the enrichment tables change**, the script stops when the filter no longer gives 24 terms: check the new terms and update the number in the script.

## Order to run everything

From the repository root (the folder with the `.Rproj`):

```bash
# FDR lollipop charts (needs the fused enrichment tables of scripts/04-enrichment)
Rscript scripts/06-lollipop-charts/01-tidy-fold-enrichment-graph.R
```

The header of the script explains its input, its output and its settings.

## Software versions

R 4.6.2. Package versions are those locked in `renv.lock` at the root of the repository (`renv::restore()`).

| R package | Version |
| --- | --- |
| dplyr | 1.2.1 |
| ggplot2 | 4.0.5 |
| scales | 1.4.0 |
| stringr | 1.6.0 |
| tidyplots | 0.4.0 |
