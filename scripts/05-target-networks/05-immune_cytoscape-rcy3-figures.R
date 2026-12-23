# ~~~~ immune networks drawn in Cytoscape with RCy3 (no import dialogs) ~~~~~
# Builds the networks of 01-immune_cytoscape-miRN-network.R (and, with use_reduced = TRUE, the smaller versions made by
# 04-immune_reduce-networks.R) directly in a running Cytoscape through RCy3 (CyREST),
# applies the same style as the figures of the first run, and saves a Cytoscape session with the networks.
# No images are exported: look at the networks in Cytoscape and export them from there.
# It follows the steps of the tutorial used for the tables
# (https://medium.com/@snippetsbio/how-to-use-cytoscape-for-making-interaction-networks-6-simple-steps-176a1e147020):
#   *_names.csv    (name, type)         -> the nodes, with `type` as a node attribute   (tutorial step 3, name_type file)
#   *_matching.csv (protein, term/miRNA) -> the edges, first column = source, second = target (tutorial step 4, matching file)
#   style: fill colour, shape and size by `type`; arrow on the "interacts with" edges     (tutorial step 5)
# Instead of clicking through the import window, the tables are sent to Cytoscape by code, so the figures can be remade.
#
# Needs: Cytoscape open (3.10 or similar, with CyREST on, which is the default) and the RCy3 package
#   (install once with: BiocManager::install("RCy3")).
# Run it from the project root (the folder with the .Rproj), e.g. source("scripts/05-target-networks/05-immune_cytoscape-rcy3-figures.R").
#
# Style values (colours, shapes, sizes, label width, arrow) are the ones of the style used in the first run
# (session enrichment_and_target.cys, style "default"). Node labels = the `name` column, shown as text without quotes
# (long enriched terms are wrapped at the label width).
#
# Layout: the first-run figures were arranged by hand. Here a force-directed layout is used (layout_name below);
# nodes can still be moved by hand in Cytoscape afterwards, and the session is saved to open them there.
# use_reduced = FALSE : the 8 original networks of script 01 (session immune_networks_rcy3.cys)
# use_reduced = TRUE  : the reduced version of each network where script 04 made one (merged terms, aae G3 in 5 panels),
#                       and the original network where it did not (session immune_networks_reduced_rcy3.cys)
# Output (path_out):
#   <session_name>.cys : Cytoscape session with the networks (if save_session is TRUE)

# ==== LIBRARIES ====
library(dplyr)
library(readr)
library(stringr)
if (!requireNamespace("RCy3", quietly = TRUE)) {
  stop('RCy3 is not installed. Install it once with BiocManager::install("RCy3") and run the script again.')
}
library(RCy3)

# ==== PATHS ====
# Relative to the project root (open the R project / run from the repo root), same as script 01.
path_networks <- "results/04-target-networks" # *_matching.csv and *_names.csv from script 01
path_reduced <- "results/04-target-networks/reduced" # same files from script 04 (only used if use_reduced is TRUE)
path_out <- "results/04-target-networks/cytoscape-figures"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ==== SETTINGS ====
use_reduced <- TRUE # FALSE reproduces the original 8 networks of script 01
style_name <- "mirna-enrichment-immune"
collection_name <- if (use_reduced) "Immune networks (miRNA targets, reduced)" else "Immune networks (miRNA targets)"
layout_name <- "force-directed" # any layout of layoutNetwork(), e.g. "attribute-circle", "circular", "grid"
save_session <- TRUE
session_name <- if (use_reduced) "immune_networks_reduced_rcy3" else "immune_networks_rcy3"

# Style values of the first run
type_levels <- c("protein", "enriched term", "miRNA")
fill_colours <- c("#AEE0F4", "#F5C2E7", "#B3F7AF") # blue, pink, green
shapes <- c("ELLIPSE", "ROUND_RECTANGLE", "DIAMOND")
widths <- c(85, 200, 200) # nodes of the same type share the size
heights <- c(55, 55, 55)

# ==== CHECK CYTOSCAPE ====
cytoscapePing() # stops with a message if Cytoscape is not open
print(cytoscapeVersionInfo())

# ==== READ THE TABLES ====
list_ids <- function(folder) {
  str_remove(list.files(folder, pattern = "_matching\\.csv$"), "_matching\\.csv$")
}
original_ids <- list_ids(path_networks)
stopifnot(length(original_ids) > 0)
network_folder <- setNames(rep(path_networks, length(original_ids)), original_ids)
if (use_reduced) {
  # a network is replaced by its reduced version(s) when script 04 made them: <id>_merged or <id>_<panel>
  stopifnot(dir.exists(path_reduced))
  reduced_ids <- list_ids(path_reduced)
  stopifnot(length(reduced_ids) > 0)
  replaced <- original_ids[vapply(original_ids, function(id) any(startsWith(reduced_ids, paste0(id, "_"))), logical(1))]
  network_folder <- c(
    network_folder[setdiff(original_ids, replaced)],
    setNames(rep(path_reduced, length(reduced_ids)), reduced_ids)
  )
}
network_ids <- sort(names(network_folder))

read_network <- function(id) {
  names_file <- file.path(network_folder[[id]], paste0(id, "_names.csv"))
  matching_file <- file.path(network_folder[[id]], paste0(id, "_matching.csv"))
  stopifnot(file.exists(names_file), file.exists(matching_file))

  nodes <- read_csv(names_file, col_types = cols(.default = "c"), na = character())
  stopifnot(identical(names(nodes), c("name", "type")), all(nodes$type %in% type_levels), !anyDuplicated(nodes$name))
  nodes <- nodes %>% transmute(id = name, type)

  # first column = protein (source), second column = enriched term or miRNA (target)
  raw <- read_csv(matching_file, col_types = cols(.default = "c"), na = character())
  stopifnot(ncol(raw) == 2)
  edges <- tibble(source = raw[[1]], target = raw[[2]], interaction = "interacts with") %>% distinct()
  stopifnot(all(c(edges$source, edges$target) %in% nodes$id))

  list(nodes = as.data.frame(nodes), edges = as.data.frame(edges))
}
networks <- setNames(lapply(network_ids, read_network), network_ids)

# ==== STYLE ====
# Arrow of the "interacts with" edges: at the protein end (the source), as in the first run.
arrow_shapes <- getArrowShapes()
arrow_name <- "DELTA_SHORT_1"
if (!arrow_name %in% arrow_shapes) {
  stop("Arrow shape ", arrow_name, " is not in this Cytoscape. Available: ", paste(arrow_shapes, collapse = ", "))
}

# mapVisualProperty() reads the node table of a network in Cytoscape (to get the type of each column), so the style
# is made after the first network exists. The mappings use only `name` and `type`, which every network has.
make_style <- function() {
  if (style_name %in% getVisualStyleNames()) deleteVisualStyle(style_name)
  createVisualStyle(
    style_name,
    defaults = list(
      NETWORK_BACKGROUND_PAINT = "#FFFFFF",
      NODE_BORDER_WIDTH = 0,
      NODE_LABEL_COLOR = "#000000",
      NODE_LABEL_FONT_SIZE = 12,
      NODE_LABEL_WIDTH = 200,
      EDGE_WIDTH = 2,
      EDGE_STROKE_UNSELECTED_PAINT = "#848484",
      EDGE_SOURCE_ARROW_SHAPE = arrow_name,
      EDGE_SOURCE_ARROW_UNSELECTED_PAINT = "#000000",
      EDGE_SOURCE_ARROW_SIZE = 6,
      EDGE_TARGET_ARROW_SHAPE = "NONE"
    ),
    mappings = list(
      mapVisualProperty("NODE_LABEL", "name", "p"),
      mapVisualProperty("NODE_FILL_COLOR", "type", "d", type_levels, fill_colours),
      mapVisualProperty("NODE_SHAPE", "type", "d", type_levels, shapes),
      mapVisualProperty("NODE_WIDTH", "type", "d", type_levels, widths),
      mapVisualProperty("NODE_HEIGHT", "type", "d", type_levels, heights)
    )
  )
  lockNodeDimensions(FALSE, style_name) # width and height are set separately
}

# ==== BUILD AND DRAW ====
for (id in network_ids) {
  createNetworkFromDataFrames(
    nodes = networks[[id]]$nodes, edges = networks[[id]]$edges,
    title = id, collection = collection_name
  )
  if (id == network_ids[1]) make_style()
  setVisualStyle(style_name)
  layoutNetwork(layout_name)
  fitContent()
  message("done: ", id, " (", nrow(networks[[id]]$nodes), " nodes, ", nrow(networks[[id]]$edges), " edges)")
}

# make_style() replaces the style of the same name, and networks that were using the old one (for example those of a
# session opened before running the script) fall back to the default style. The style is therefore applied to every
# network of the session, so original and reduced networks look the same.
for (net_title in getNetworkList()) setVisualStyle(style_name, network = net_title)

if (save_session) {
  saveSession(file.path(path_out, session_name))
}
