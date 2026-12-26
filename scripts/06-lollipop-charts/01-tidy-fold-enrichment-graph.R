# ~~~~~~ FDR PLOTS OF IMMUNE-RELATED ENRICHED TERMS ~~~~~
# This script makes the dispersion (lollipop) graphs of the false discovery rate (STRINGDB) of the immune-related
# ("immune+") enriched terms of the predicted targets of the DENV-2 responsive miRNAs of Aedes aegypti and Aedes albopictus.
# One graph per group; G1 is not used (the same enrichments appear in G2 and G3).
#   Main figures        : aae G2, aae G3, aae G4, aal G2, aal G3, aal-miR-87 (G6)
#   Supplementary figure: the weak enrichments (aal-miR-970-3p and aal-miR-998, G6), see `weak_mirnas` below
# The terms are the ones of the tab "paper immune enrich" of the document "STRINGdb parameters 05 Dic 2026" (24 terms):
# rows of the fused STRING tables with is_immune_non_domain == "yes" in groups G2, G3 and G4 (all-stringdb.csv)
# and G6 (per-mirna-stringdb.csv). The script stops if this does not give 24 terms.
# Run it from the repository root, because the paths are relative.
# Output: one .pdf per figure in path_fig, and results/05-lollipop-charts/fdr_plot_data.csv (every plotted value and the figure it is in)

# Source utils functions and import libraries
# library(ggplot2)
library(tidyplots)
library(scales)
library(dplyr)
library(stringr)

# ==== Paths ====
path_in <- "results/03-enrichment/03-fused-enrichments-by-species"
path_fig <- "figures/fdr-plots"
dir.create(path_fig, recursive = TRUE, showWarnings = FALSE)

# ==== Settings ====
groups_used <- c("G2", "G3", "G4") # groups of all-stringdb.csv (G1 is left out)
mirna_groups_used <- "G6" # groups of per-mirna-stringdb.csv
# Weak enrichments (very few nodes that are near-identical gene copies): they go in the supplementary figure
weak_mirnas <- c("aal-miR-970-3p", "aal-miR-998")
label_width <- 30 # characters per line of a term label

# ==== Load enrichment results ====
## Import .csv files
all <- read.csv(file.path(path_in, "all-stringdb.csv"))
per_mirna <- read.csv(file.path(path_in, "per-mirna-stringdb.csv"))

# ==== Add -LogFDR column ======
# -log(fdr)
all <- all |> mutate("neg_log_fdr" = -log(false_discovery_rate))
per_mirna <- per_mirna |> mutate("neg_log_fdr" = -log(false_discovery_rate))

# ======== FILTER DATA ========
# Immune-related terms (domain-only terms are not included), groups used
immune_all <- all |>
  dplyr::filter(group %in% groups_used, is_immune_non_domain == "yes")
immune_per_mirna <- per_mirna |>
  dplyr::filter(group %in% mirna_groups_used, is_immune_non_domain == "yes")

immune <- dplyr::bind_rows(immune_all, immune_per_mirna) |>
  mutate(
    weak = !is.na(mirna) & mirna %in% weak_mirnas,
    # "Mixed, incl." is removed from the term names, as in the network tables; per-miRNA terms start with the miRNA
    term_label = str_remove(term_description, "^Mixed, incl\\. "),
    term_label = if_else(is.na(mirna), term_label, paste0(mirna, ": ", term_label)),
    term_label = str_wrap(term_label, label_width)
  )
stopifnot(nrow(immune) == 24)


# ======== PLOTS ========
# Broken x-axis (optional, brk = c(a, b)): the axis is shown from 0 to a and from b to the largest value, the part
# between a and b is cut out and marked with "//". The two parts have different scales: 0-a is enlarged so that the
# smallest FDR values can be told apart from the axis (left_share = fraction of the axis used by 0-a).
broken_axis <- function(brk, xmax, left_share = 0.3, gap_share = 0.05) {
  a <- brk[1]; b <- brk[2]
  kl <- left_share * (xmax - b) / (1 - left_share - gap_share) / a # scale factor of the 0-a part
  w <- gap_share * (xmax - b) / (1 - left_share - gap_share) # visual width of the cut
  fwd <- function(x) ifelse(x <= a, kl * x, ifelse(x < b, kl * a + w * (x - a) / (b - a), kl * a + w + (x - b)))
  inv <- function(y) ifelse(y <= kl * a, y / kl, ifelse(y < kl * a + w, a + (y - kl * a) * (b - a) / w, b + (y - kl * a - w)))
  list(trans = scales::new_transform("broken", fwd, inv), a = a, b = b)
}

# One lollipop graph; terms are sorted by FDR (lowest on top)
plot_fdr <- function(data, title, file, brk = NULL, brk_ticks = NULL, x_ticks = NULL) {
  data <- data |>
    mutate(term_label = factor(term_label, levels = unique(term_label[order(false_discovery_rate, decreasing = TRUE)])))
  # Figure height grows with the number of terms (labels wrap onto several lines); width is the tidyplots default
  plot_height <- max(50, 9 * nrow(data)) # mm
  plt <- data |>
    tidyplot(x = false_discovery_rate, y = term_label, color = neg_log_fdr, height = plot_height) |>
    # thin grey stem and dark point outline below the coloured ones, so that near-white values (the middle of the
    # blue-to-red scale) stay visible; they have no mapped colour, so the legend is not affected
    add(ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = false_discovery_rate, y = term_label, yend = term_label),
      colour = "grey60", linewidth = 0.25
    )) |>
    add(ggplot2::geom_point(colour = "grey30", size = 1.9)) |>
    add_data_points() |>
    add_mean_bar(width = 0.01) |>
    add_title(title) |>
    adjust_x_axis(title = "False discovery rate") |>
    adjust_y_axis(title = "Term Description") |>
    adjust_legend_title("-log(FDR)") |>
    adjust_colors(colors_diverging_icefire,
      breaks = breaks_extended(6),
      labels = number_format(accuracy = 0.01)
    )
  if (!is.null(brk)) {
    ba <- broken_axis(brk, xmax = max(data$false_discovery_rate) * 1.05)
    ticks <- c(0, brk[1] * 2 / 3, pretty(c(brk[2], max(data$false_discovery_rate)), n = 2))
    ticks <- ticks[ticks <= max(data$false_discovery_rate) * 1.05 & !(ticks > brk[1] & ticks < brk[2])]
    if (!is.null(brk_ticks)) ticks <- brk_ticks # x-axis ticks set by hand for this figure
    plt <- plt |>
      adjust_x_axis(
        title = "False discovery rate", transform = ba$trans, breaks = ticks,
        labels = function(x) ifelse(x == 0, "0", ifelse(x < 1e-4, formatC(x, format = "f", digits = 5), formatC(x, format = "f", digits = 4)))
      ) |>
      # the x axis line is drawn by hand so that it is interrupted at the break, with "//" written on it
      add(ggplot2::theme(axis.line.x = ggplot2::element_blank())) |>
      add(ggplot2::coord_cartesian(clip = "off")) |>
      add(ggplot2::annotate("segment", x = -Inf, xend = brk[1] + 0.2 * diff(brk), y = -Inf, yend = -Inf, linewidth = 0.25)) |>
      add(ggplot2::annotate("segment", x = brk[1] + 0.8 * diff(brk), xend = Inf, y = -Inf, yend = -Inf, linewidth = 0.25)) |>
      add(ggplot2::annotate("text", x = mean(brk), y = -Inf, label = "//", vjust = 0.5, size = 3.5))
  }
  if (is.null(brk) && !is.null(x_ticks)) {
    # x-axis ticks set by hand (fewer ticks, so that the labels do not overlap)
    plt <- plt |> adjust_x_axis(
      title = "False discovery rate", breaks = x_ticks,
      labels = function(x) ifelse(x == 0, "0", formatC(x, format = "f", digits = 5))
    )
  }
  save_plot(plt, file.path(path_fig, paste0(file, ".pdf")))
}

# Main figures (G1 and the weak enrichments are not included)
figures <- list(
  list(
    file = "aae_g2_up_immune_fdr", species = "Aedes aegypti", group = "G2", mirna = NA,
    title = "Immune-related Enriched Terms from Aedes aegypti miRNA targets \nin up-regulated miRNAs (G2, all targets)"
  ),
  list(
    file = "aae_g3_down_immune_fdr", species = "Aedes aegypti", group = "G3", mirna = NA, brk = c(0.00055, 0.00065), brk_ticks = c(0, 0.0004, 0.002, 0.004),
    title = "Immune-related Enriched Terms from Aedes aegypti miRNA targets \nin down-regulated miRNAs (G3, all targets)"
  ),
  list(
    file = "aae_g4_common_immune_fdr", species = "Aedes aegypti", group = "G4", mirna = NA,
    title = "Immune-related Enriched Terms from Aedes aegypti miRNA targets \nin common miRNAs (G4, all down-regulated)"
  ),
  list(
    file = "aal_g2_up_immune_fdr", species = "Aedes albopictus", group = "G2", mirna = NA, brk = c(0.00003, 0.0009),
    title = "Immune-related Enriched Terms from Aedes albopictus miRNA targets \nin up-regulated miRNAs (G2, all targets)"
  ),
  list(
    file = "aal_g3_down_immune_fdr", species = "Aedes albopictus", group = "G3", mirna = NA,
    title = "Immune-related Enriched Terms from Aedes albopictus miRNA targets \nin down-regulated miRNAs (G3, all targets)"
  ),
  list(
    file = "aal_g6_miR-87_up_immune_fdr", species = "Aedes albopictus", group = "G6", mirna = "aal-miR-87", x_ticks = c(0, 0.00005, 0.0001),
    title = "Immune-related Enriched Terms from Aedes albopictus miRNA targets \nof aal-miR-87 (G6, up-regulated)"
  ),
  # Supplementary figure: weak enrichments
  list(
    file = "aal_g6_weak_supplementary_fdr", species = "Aedes albopictus", group = "G6", mirna = weak_mirnas,
    title = "Weak enrichments of Aedes albopictus miRNA targets \nof aal-miR-970-3p and aal-miR-998 (G6, up-regulated)"
  )
)

plotted <- list()
for (f in figures) {
  d <- immune |> dplyr::filter(species == f$species, group == f$group)
  if (!all(is.na(f$mirna))) d <- d |> dplyr::filter(mirna %in% f$mirna) else d <- d |> dplyr::filter(is.na(mirna))
  stopifnot(nrow(d) > 0)
  # the weak enrichments are only in the supplementary figure, and the supplementary figure only holds them
  stopifnot(all(d$weak == (f$file == "aal_g6_weak_supplementary_fdr")))
  plot_fdr(d, f$title, f$file, brk = f$brk, brk_ticks = f$brk_ticks, x_ticks = f$x_ticks) # f$brk is NULL when the figure has no broken axis
  plotted[[f$file]] <- d |> mutate(figure = f$file)
}

# Every plotted value, with the figure it is in
plotted <- dplyr::bind_rows(plotted) |>
  select(figure, species, group, mirna, term_ID, term_description, observed_gene_count, background_gene_count,
         false_discovery_rate, neg_log_fdr)
stopifnot(nrow(plotted) == nrow(immune)) # every term is in exactly one figure
path_res <- file.path("results", "05-lollipop-charts")
dir.create(path_res, recursive = TRUE, showWarnings = FALSE)
write.csv(plotted, file.path(path_res, "fdr_plot_data.csv"), row.names = FALSE)
