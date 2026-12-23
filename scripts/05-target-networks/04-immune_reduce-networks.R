# ~~~~ smaller networks for the paper: merge nested enriched terms and split the large aae G3 network into panels ~~~~~
# Input : results/04-target-networks/*_matching.csv and *_names.csv (script 01). They are not changed.
# Output: results/04-target-networks/reduced/  (same two-file format as script 01, so scripts 03 and 04 can read them)
#   <network>_merged_matching.csv / _names.csv   : networks where at least one term was merged into a broader one
#   <network>_<panel>_matching.csv / _names.csv  : the panels of the networks listed in `panels` below
#   statistics/reduced_term_groups.csv           : which terms were merged into which (and into which panel)
#   statistics/reduced_shared_proteins.csv       : proteins that appear in more than one panel of the same network
#   statistics/reduced_network_sizes.csv         : nodes and edges before and after
# Networks with nothing to merge and no panels (for example the per-miRNA networks, which have one term) are not written.
#
# Rule for merging terms: two terms are merged when at least `containment_cut` of the proteins of the smaller term are
# also in the other term (shared proteins / proteins of the smaller term). Terms linked this way are chained into one group
# (A inside B, B inside C -> one group). The group keeps the name of its term with the most proteins; its other term names are
# listed in reduced_term_groups.csv. Merging only removes term nodes and duplicate edges: no protein is removed.
# For the networks in `label_networks` the node of a merged group is labelled with the merged terms too
# ("kept term incl. merged term"), so that the broader term does not hide what the narrower one says.
# Panels: a manual grouping of the terms of one network by theme (settings below). A protein that belongs to terms of
# two panels is drawn in both panels.

# ==== LIBRARIES ====
library(dplyr)
library(readr)
library(stringr)

# ==== PATHS ====
# Relative to the project root (open the R project / run from the repo root), same as script 01.
path_in <- "results/04-target-networks"
path_out <- "results/04-target-networks/reduced"
path_stats <- file.path(path_out, "statistics")
dir.create(path_stats, recursive = TRUE, showWarnings = FALSE)

# ==== SETTINGS ====
containment_cut <- 0.8

# Networks whose merged term nodes show the merged term names in their label (others keep only the broader term's name)
label_networks <- c("aae_g2_up_immune")

# Panels per network: names of the panels (used in the file names) and the terms of each panel.
# Every term of the network must be listed once, and terms that get merged must be in the same panel.
panels <- list(
  aae_g3_down_immune = list(
    p1_mapk = c(
      "JNK cascade and Activated TAK1 mediates p38 MAPK activation", "MAPK cascade",
      "MAPK signaling pathway - fly", "Negative regulation of MAPK cascade"
    ),
    p2_apoptosis = c("Regulation of apoptotic process", "Positive regulation of apoptotic process"),
    p3_jakstat = c(
      "Regulation of receptor signaling pathway via STAT",
      "Positive regulation of receptor signaling pathway via JAK-STAT"
    ),
    p4_notch = c("Regulation of Notch signaling pathway"),
    p5_mrna = c("mRNA 3-UTR binding", "miRNA-mediated gene silencing by inhibition of translation")
  )
)

# ==== FUNCTIONS ====
# Group terms linked by containment >= containment_cut (connected components); returns a named vector term -> group id
group_terms <- function(term_prots, cut) {
  terms <- sort(names(term_prots))
  grp <- setNames(seq_along(terms), terms)
  for (i in seq_along(terms)) {
    for (j in seq_along(terms)) {
      if (j <= i) next
      a <- term_prots[[terms[i]]]
      b <- term_prots[[terms[j]]]
      if (length(intersect(a, b)) / min(length(a), length(b)) >= cut) {
        grp[grp == grp[[terms[j]]]] <- grp[[terms[i]]]
      }
    }
  }
  grp
}

# Label of a term node: the kept term, plus the merged terms if the network is in label_networks
term_label <- function(g, net) {
  if (net %in% label_networks && length(g$merged) > 0) {
    paste0(g$kept, " incl. ", paste(sort(g$merged), collapse = " and "))
  } else {
    g$kept
  }
}

# Edges (protein -> term label) and nodes for a set of groups
build_tables <- function(groups, term_prots, net) {
  edges <- bind_rows(lapply(groups, function(g) {
    prots <- sort(unique(unlist(term_prots[g$terms])))
    tibble(protein_name = prots, enriched_term = term_label(g, net))
  }))
  nodes <- bind_rows(
    tibble(name = sort(unique(edges$protein_name)), type = "protein"),
    tibble(name = sort(unique(edges$enriched_term)), type = "enriched term")
  )
  list(edges = edges, nodes = nodes)
}

# ==== RUN ====
matching_files <- sort(list.files(path_in, pattern = "_matching\\.csv$", full.names = TRUE))
stopifnot(length(matching_files) > 0)
group_log <- list()
shared_log <- list()
size_log <- list()

for (f in matching_files) {
  net <- str_remove(basename(f), "_matching\\.csv$")
  raw <- read_csv(f, col_types = cols(.default = "c"), na = character())
  names_tbl <- read_csv(file.path(path_in, paste0(net, "_names.csv")), col_types = cols(.default = "c"), na = character())
  # per-miRNA networks have the miRNA as a second kind of target: those networks have one term and are left as they are
  if (any(names_tbl$type == "miRNA")) next
  stopifnot(ncol(raw) == 2)
  term_prots <- split(raw[[1]], raw[[2]])
  term_prots <- lapply(term_prots, unique)
  if (length(term_prots) < 2) next

  grp <- group_terms(term_prots, containment_cut)
  # each group keeps the term with the most proteins (ties: alphabetical order)
  groups <- lapply(split(names(grp), grp), function(terms) {
    n_prot <- vapply(term_prots[terms], length, integer(1))
    kept <- terms[order(-n_prot, terms)][1]
    list(terms = terms, kept = kept, merged = setdiff(terms, kept))
  })
  groups <- unname(groups)
  n_merged <- sum(vapply(groups, function(g) length(g$merged), integer(1)))

  term_panel <- if (net %in% names(panels)) {
    p <- panels[[net]]
    listed <- unlist(p)
    stopifnot(!anyDuplicated(listed), setequal(listed, names(term_prots)))
    setNames(rep(names(p), lengths(p)), listed)
  } else {
    NULL
  }
  if (n_merged == 0 && is.null(term_panel)) next

  # no merged group may be split across panels
  if (!is.null(term_panel)) {
    for (g in groups) stopifnot(length(unique(term_panel[g$terms])) == 1)
  }

  group_log[[net]] <- bind_rows(lapply(groups, function(g) {
    tibble(
      network = net, kept_term = g$kept, node_label = term_label(g, net),
      merged_terms = if (length(g$merged)) paste(sort(g$merged), collapse = " | ") else "",
      panel = if (is.null(term_panel)) "" else unname(term_panel[g$kept])
    )
  }))

  before_nodes <- nrow(names_tbl)
  before_edges <- nrow(distinct(raw))

  if (is.null(term_panel)) {
    out <- build_tables(groups, term_prots, net)
    write_csv(out$edges, file.path(path_out, paste0(net, "_merged_matching.csv")), na = "")
    write_csv(out$nodes, file.path(path_out, paste0(net, "_merged_names.csv")), na = "")
    size_log[[length(size_log) + 1]] <- tibble(
      network = net, panel = "merged", nodes_before = before_nodes, edges_before = before_edges,
      nodes_after = nrow(out$nodes), edges_after = nrow(out$edges), terms_after = length(groups)
    )
  } else {
    panel_prots <- list()
    for (pn in names(panels[[net]])) {
      pg <- Filter(function(g) term_panel[[g$kept]] == pn, groups)
      out <- build_tables(pg, term_prots, net)
      write_csv(out$edges, file.path(path_out, paste0(net, "_", pn, "_matching.csv")), na = "")
      write_csv(out$nodes, file.path(path_out, paste0(net, "_", pn, "_names.csv")), na = "")
      panel_prots[[pn]] <- unique(out$edges$protein_name)
      size_log[[length(size_log) + 1]] <- tibble(
        network = net, panel = pn, nodes_before = before_nodes, edges_before = before_edges,
        nodes_after = nrow(out$nodes), edges_after = nrow(out$edges), terms_after = length(pg)
      )
    }
    all_prots <- sort(unique(unlist(panel_prots)))
    stopifnot(setequal(all_prots, unique(raw[[1]]))) # every protein is in at least one panel
    shared_log[[net]] <- bind_rows(lapply(all_prots, function(p) {
      in_panels <- names(panel_prots)[vapply(panel_prots, function(x) p %in% x, logical(1))]
      if (length(in_panels) > 1) tibble(network = net, protein = p, panels = paste(in_panels, collapse = " | ")) else NULL
    }))
  }
}

write_csv(bind_rows(group_log), file.path(path_stats, "reduced_term_groups.csv"), na = "")
write_csv(bind_rows(shared_log), file.path(path_stats, "reduced_shared_proteins.csv"), na = "")
write_csv(bind_rows(size_log), file.path(path_stats, "reduced_network_sizes.csv"), na = "")
print(bind_rows(size_log), n = Inf, width = Inf)
