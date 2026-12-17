# ~~~~ node categories for the Cytoscape immune networks ~~~~~
# Adds broad functional categories to the protein nodes of the *_names.csv files made by
# 01-immune_cytoscape-miRN-network.R, so Cytoscape can draw them (pie / ring nodes) instead of hand-placed stars.
# This script only makes TABLES. The pies and the image are made by Cytoscape after importing the new files.
#
# How the categories are decided (a node can have 1 to 4 categories; the first one is the primary):
#   1. node_categories_reviewed.csv (the table you reviewed) is the source of truth. Nodes in it are not touched.
#   2. Nodes of the networks that are NOT in the reviewed table (new nodes) are classified from their annotation columns
#      with keyword rules. Poorly annotated nodes (no rule hit, or fewer than min_fields informative annotation fields)
#      stay "Unknown / insufficient annotation".
#   3. New nodes are saved in node_categories_new_draft.csv and the script stops, so you can review them and append
#      them to node_categories_reviewed.csv before the final files are made (allow_unreviewed <- FALSE).
# With the reviewed table complete (all nodes already in it) nothing is classified.
#
# Run it from the project root (the folder with the .Rproj), e.g. source("scripts/05-target-networks/04-immune_node-categories.R").
# Output (path_out):
#   node_categories_final.csv        : node-to-category table (one row per node)
#   category_palette.csv             : category, Cytoscape column name, colour (same colours for Cytoscape and the legend)
#   <network>_names_categories.csv   : the *_names.csv files + category columns, to import in Cytoscape
#   node_categories_per_network.csv  : number of nodes per category in each network
#   node_categories_barplot.png      : nodes per category (unique nodes of each species)

# ==== LIBRARIES ====
library(dplyr)
library(ggplot2)
library(purrr)
library(readr)
library(stringr)
library(tidyr)
library(tidylog, warn.conflicts = FALSE)

# ==== PATHS ====
# Relative to the project root (open the R project / run from the repo root), same as script 01.
path_final <- "results/03-enrichment/06-tidying-results/02-final-enrichment/02-prot-final-exp-ann"
path_networks <- "results/04-target-networks" # *_names.csv from script 01
path_out <- "results/04-target-networks/node-categories"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

file_reviewed <- file.path(path_out, "node_categories_reviewed.csv") # the table you reviewed
file_new_draft <- file.path(path_out, "node_categories_new_draft.csv")

# ==== SETTINGS ====
max_categories <- 4 # a node can have at most this many categories
allow_unreviewed <- FALSE # FALSE: stop when there are new nodes, so they are reviewed first
min_fields <- 3 # a node with fewer informative annotation fields than this is "poorly annotated"

# ==== CATEGORIES ====
# column = column name in Cytoscape (short, numeric 0/1). colour = same colour in the Cytoscape pie and in the legend.
categories <- tribble(
  ~short, ~category, ~colour,
  "signaling", "Signaling cascades", "#F1C40F",
  "apoptosis_growth", "Apoptosis, cell cycle and growth", "#E74C3C",
  "transcription_rna", "Transcription, RNA binding and post-transcriptional regulation", "#E67E22",
  "protein_homeostasis", "Protein homeostasis and degradation", "#8E44AD",
  "cytoskeleton_adhesion", "Cytoskeleton, adhesion and trafficking", "#27AE60",
  "development", "Development and differentiation", "#2E5EAA",
  "metabolism", "Metabolism and mitochondria", "#795548",
  "retrotransposon", "Retrotransposon / mobile element", "#E91E9C",
  "unknown", "Unknown / insufficient annotation", "#9E9E9E"
) %>%
  mutate(column = paste0("cat_", short))
cat_retro <- "Retrotransposon / mobile element"
cat_unknown <- "Unknown / insufficient annotation"
write_csv(categories %>% select(category, column, colour), file.path(path_out, "category_palette.csv"))

# ==== NODES OF THE NETWORKS ====
# Protein nodes of every *_names.csv. The STRINGdb name added in parentheses to the weak aal nodes
# (e.g. "AKAP10 (RP20_CCG011501)") is removed to match the node with its category.
files_names <- list.files(path_networks, pattern = "_names\\.csv$", full.names = TRUE)
stopifnot(length(files_names) > 0)

nodes <- map_dfr(files_names, function(f) {
  read_csv(f, col_types = cols(.default = "c"), na = c("NA", "")) %>%
    mutate(
      network = str_remove(basename(f), "_names\\.csv$"),
      species = if_else(str_starts(basename(f), "aae_"), "Aedes aegypti", "Aedes albopictus")
    )
}) %>%
  filter(type == "protein") %>%
  mutate(node = str_remove(name, "\\s\\(RP20_[^)]*\\)$"))
nodes_unique <- nodes %>% distinct(species, node)

# ==== REVIEWED TABLE ====
# columns used: species, node, primary_category, all_categories ("cat A | cat B", the first one is the primary)
if (file.exists(file_reviewed)) {
  reviewed <- read_csv(file_reviewed, col_types = cols(.default = "c"), na = c("NA", "")) %>%
    mutate(method = "reviewed")
} else {
  reviewed <- tibble(species = character(), node = character(), primary_category = character(), all_categories = character(), method = character())
}
stopifnot(!anyDuplicated(reviewed[c("species", "node")]))

# ==== NEW NODES (not in the reviewed table) ====
new_nodes <- anti_join(nodes_unique, reviewed, by = c("species", "node"))

# annotation text per node, from the immune tables (all annotation columns)
ann_cols <- c(
  "annotation_string", "protein_name_uniprot", "cc_function_uniprot", "go_p_uniprot", "go_f_uniprot",
  "uniprot_keywords", "cc_similarity", "interpro_uniprot", "description_eggnog", "preferred_name_eggnog",
  "pfams_eggnog", "annotation_vb", paste0("annotation_vb_", 2:10), "gene_name_or_symbol_vb"
)
# fields that count as "informative" when deciding if a node is poorly annotated
info_cols <- c(
  "annotation_string", "go_p_uniprot", "go_f_uniprot", "uniprot_keywords", "interpro_uniprot",
  "description_eggnog", "annotation_vb"
)

# keyword rules (priority: the retrotransposon rule first; if it hits, the node is only retrotransposon)
rules <- tribble(
  ~category, ~pattern,
  cat_retro, "reverse transcriptase|retrotranspos|transposase|pol polyprotein|integrase|rnase h|\\bgag\\b|pao |rve\\b|rvt_|transposon|\\bdde\\b|endonuclease-reverse",
  "Signaling cascades", "kinase|phosphatase|signal transduction|signaling|signalling|gtpase activat|guanine nucleotide exchange|cytokine|notch|wnt|toll|jak|stat\\b|mapk|jnk|insulin|tgf|egf|ephrin|arrestin|innate immun|hippo",
  "Apoptosis, cell cycle and growth", "apopto|cell cycle|cyclin-dep|cyclin\\b|cell division|proliferation|cell death|growth regulation|tumor|mitosis|mitotic",
  "Transcription, RNA binding and post-transcriptional regulation", "rna-binding|rna binding|rna recognition|transcription|mrna|mirna|translation|splicing|helicase|polyadenyl|rna-mediated|dna-binding",
  "Protein homeostasis and degradation", "ubiquitin|ubl conjugation|proteasom|chaperone|autophag|f-box|cullin|heat shock|protein folding|mitophagy|neddyl",
  "Cytoskeleton, adhesion and trafficking", "actin|cytoskelet|septin|adhesion|cell junction|endocyt|exocyt|microtubul|small gtpase|rho family|lamellipod|migration|polarity|phagocyt|formin|profilin|cdc42|rac gtpase",
  "Development and differentiation", "development|differentiation|morphogenesis|developmental protein|axon|neuroblast|stem cell|embryo|cell fate",
  "Metabolism and mitochondria", "mitochond|metabol|carrier|transporter|glycosyltransferase|glycosyl transferase|lipid"
)

classify_rules <- function(text) {
  text <- str_to_lower(text)
  hits <- map_int(rules$pattern, ~ str_count(text, .x))
  names(hits) <- rules$category
  if (hits[[cat_retro]] > 0) {
    return(cat_retro)
  }
  hits <- hits[hits > 0]
  if (length(hits) == 0) {
    return(character(0))
  }
  names(sort(hits, decreasing = TRUE))[seq_len(min(max_categories, length(hits)))]
}

if (nrow(new_nodes) > 0) {
  message(nrow(new_nodes), " new node(s) not in ", basename(file_reviewed), ": classifying them (keyword rules)")

  immune_ann <- bind_rows(
    read_csv(file.path(path_final, "prot_final_exp_ann_all_immune.csv"), col_select = any_of(c("species", "protein_name", ann_cols)), col_types = cols(.default = "c"), na = c("NA", "")),
    read_csv(file.path(path_final, "prot_final_exp_ann_per_mirna_immune.csv"), col_select = any_of(c("species", "protein_name", ann_cols)), col_types = cols(.default = "c"), na = c("NA", ""))
  )
  ann_present <- intersect(ann_cols, names(immune_ann))
  info_present <- intersect(info_cols, names(immune_ann))
  node_text <- immune_ann %>%
    rename(node = protein_name) %>%
    semi_join(new_nodes, by = c("species", "node")) %>%
    group_by(species, node) %>%
    group_modify(function(d, k) {
      parts <- map_chr(ann_present, function(col) {
        v <- unique(na.omit(d[[col]]))
        if (length(v) == 0) NA_character_ else paste0(col, ": ", paste(v, collapse = " ; "))
      })
      tibble(
        n_fields = sum(map_lgl(info_present, ~ any(!is.na(d[[.x]])))),
        text = paste(na.omit(parts), collapse = "\n")
      )
    }) %>%
    ungroup()
  stopifnot(nrow(node_text) == nrow(new_nodes))

  new_nodes <- new_nodes %>%
    left_join(node_text, by = c("species", "node")) %>%
    mutate(
      rule_cats = map_chr(text, ~ paste(classify_rules(.x), collapse = " | ")),
      poor = rule_cats == "" | n_fields < min_fields
    )

  new_draft <- new_nodes %>%
    mutate(
      all_categories = if_else(poor, cat_unknown, rule_cats),
      method = if_else(poor, "rules: poorly annotated -> Unknown", "rules"),
      confidence = "low",
      note = NA_character_,
      primary_category = str_extract(all_categories, "^[^|]+") %>% str_trim()
    ) %>%
    select(species, node, primary_category, all_categories, method, confidence, note, n_fields)
  write_csv(new_draft, file_new_draft)

  if (!allow_unreviewed) {
    stop(
      nrow(new_draft), " new node(s) saved in ", file_new_draft, ". Review them, append the rows to ",
      file_reviewed, " (columns species, node, primary_category, all_categories) and run the script again."
    )
  }
  reviewed <- bind_rows(reviewed, new_draft %>% select(-n_fields))
}

# ==== FINAL TABLE ====
final <- nodes_unique %>%
  left_join(reviewed, by = c("species", "node")) %>%
  mutate(
    all_categories = str_squish(all_categories),
    n_categories = str_count(all_categories, "\\|") + 1,
    primary_category = str_squish(primary_category)
  )

# checks: all nodes have categories, names are valid, at most max_categories, primary = first category
cat_list <- str_split(final$all_categories, "\\s*\\|\\s*")
stopifnot(
  !anyNA(final$all_categories),
  all(unlist(cat_list) %in% categories$category),
  all(final$n_categories <= max_categories),
  identical(final$primary_category, map_chr(cat_list, 1)),
  !any(map_lgl(cat_list, ~ cat_unknown %in% .x && length(.x) > 1)) # Unknown is never combined with other categories
)

# 0/1 columns (numeric, one per category) for the Cytoscape pies
cat_flags <- map_dfc(set_names(categories$category, categories$column), function(cn) {
  as.integer(map_lgl(cat_list, ~ cn %in% .x))
})
final_wide <- bind_cols(final, cat_flags)
write_csv(final_wide, file.path(path_out, "node_categories_final.csv"))

# ==== NAMES FILES FOR CYTOSCAPE ====
# *_names.csv + primary_category, categories ("A | B": a list column if imported as "List of String" with delimiter |)
# and one 0/1 column per category (import them as Integer). Enriched-term and miRNA rows have empty category columns.
node_cols <- final_wide %>%
  select(species, node, primary_category, categories = all_categories, all_of(categories$column))

walk(files_names, function(f) {
  sp <- if_else(str_starts(basename(f), "aae_"), "Aedes aegypti", "Aedes albopictus")
  read_csv(f, col_types = cols(.default = "c"), na = c("NA", "")) %>%
    mutate(node = if_else(type == "protein", str_remove(name, "\\s\\(RP20_[^)]*\\)$"), NA_character_), species = sp) %>%
    left_join(node_cols, by = c("species", "node")) %>%
    select(-species, -node) %>%
    write_csv(file.path(path_out, str_replace(basename(f), "_names\\.csv$", "_names_categories.csv")), na = "")
})

# ==== SUMMARY ====
# nodes per category in each network (a node with several categories counts once in each)
per_network <- nodes %>%
  left_join(final_wide, by = c("species", "node")) %>%
  pivot_longer(all_of(categories$column), names_to = "column", values_to = "flag") %>%
  group_by(network, species, column) %>%
  summarise(n_nodes = sum(flag), .groups = "drop") %>%
  left_join(select(categories, column, category), by = "column") %>%
  select(network, species, category, n_nodes) %>%
  arrange(network, desc(n_nodes))
write_csv(per_network, file.path(path_out, "node_categories_per_network.csv"))

# bar chart: unique nodes per category in each species
plot_data <- final_wide %>%
  pivot_longer(all_of(categories$column), names_to = "column", values_to = "flag") %>%
  group_by(species, column) %>%
  summarise(n_nodes = sum(flag), .groups = "drop") %>%
  left_join(select(categories, column, category, colour), by = "column") %>%
  mutate(category = factor(str_wrap(category, 32), levels = rev(str_wrap(categories$category, 32))))

p <- ggplot(plot_data, aes(x = n_nodes, y = category, fill = colour)) +
  geom_col() +
  geom_text(aes(label = n_nodes), hjust = -0.2, size = 3) +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~species, scales = "free_x") +
  labs(x = "Number of nodes (a node can count in up to 4 categories)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank())
ggsave(file.path(path_out, "node_categories_barplot.png"), p, width = 10, height = 5, dpi = 300, bg = "white")
