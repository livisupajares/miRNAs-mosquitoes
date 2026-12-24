# ~~~~ immune networks drawn in Cytoscape with RCy3 (no import dialogs) ~~~~~
# Builds the networks of 01-immune_cytoscape-miRN-network.R and the smaller versions made by
# 04-immune_reduce-networks.R directly in a running Cytoscape through RCy3 (CyREST),
# applies the same style as the figures of the first run to all of them, and saves one Cytoscape session with the networks.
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
# (session enrichment_and_target.cys, style "default"). Node labels = the `label` column (the `name` with line breaks inside the RP20 identifiers), shown as text without quotes
# (long enriched terms are wrapped at the label width).
#
# Layout: the first-run figures were arranged by hand. Here a force-directed layout is used (layout_name below);
# nodes can still be moved by hand in Cytoscape afterwards, and the session is saved to open them there.
# Two groups (collections) are made in the same session:
#   "Immune networks (miRNA targets)"          : the 8 original networks of script 01
#   "Immune networks (miRNA targets, reduced)" : the reduced version of each network where script 04 made one
#                                                 (merged terms, aae G3 in 5 panels), and the original network where it did not
# Run it on an empty Cytoscape session (File > New > Session). The script stops if networks are already open, so that
# nothing is added twice, and stops if the session file already exists (overwrite_session below).
# Output (path_out):
#   <session_name>.cys : Cytoscape session with both groups (if save_session is TRUE)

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
path_reduced <- "results/04-target-networks/reduced" # same files from script 04
path_out <- "results/04-target-networks/cytoscape-figures"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ==== SETTINGS ====
style_name <- "mirna-enrichment-immune"
collection_original <- "Immune networks (miRNA targets)"
collection_reduced <- "Immune networks (miRNA targets, reduced)"
layout_name <- "force-directed" # any layout of layoutNetwork(), e.g. "attribute-circle", "circular", "grid"
save_session <- TRUE
session_name <- "immune_networks_rcy3"
overwrite_session <- FALSE # TRUE replaces a session file of the same name

# Style values of the first run
type_levels <- c("protein", "enriched term", "miRNA")
fill_colours <- c("#AEE0F4", "#F5C2E7", "#B3F7AF") # blue, pink, green
shapes <- c("ELLIPSE", "ROUND_RECTANGLE", "DIAMOND")
widths <- c(85, 200, 200) # nodes of the same type share the size
heights <- c(55, 55, 55)
label_widths <- c(80, 200, 200) # label wraps onto a second line at this width; protein labels such as "HSP90AB1 (RP20_CCG025714)" are wider than the node

# ==== CHECK CYTOSCAPE ====
cytoscapePing() # stops with a message if Cytoscape is not open
print(cytoscapeVersionInfo())

# Networks already open would be mixed with the new ones (and a style made below would replace the style they use)
open_networks <- tryCatch(getNetworkList(), error = function(e) character(0))
if (length(open_networks[nzchar(open_networks)]) > 0) {
  stop("Cytoscape already has networks open. Start an empty session (File > New > Session) and run the script again.")
}
session_file <- file.path(path_out, paste0(session_name, ".cys"))
if (save_session && file.exists(session_file) && !overwrite_session) {
  stop(session_file, " already exists. Move it, change session_name, or set overwrite_session <- TRUE.")
}

# ==== READ THE TABLES ====
list_ids <- function(folder) {
  str_remove(list.files(folder, pattern = "_matching\\.csv$"), "_matching\\.csv$")
}
original_ids <- list_ids(path_networks)
stopifnot(length(original_ids) > 0, dir.exists(path_reduced))
reduced_ids <- list_ids(path_reduced)
stopifnot(length(reduced_ids) > 0)
# a network is replaced by its reduced version(s) when script 04 made them: <id>_merged or <id>_<panel>
replaced <- original_ids[vapply(original_ids, function(id) any(startsWith(reduced_ids, paste0(id, "_"))), logical(1))]
kept_ids <- setdiff(original_ids, replaced)

# folder of the tables of each network, for each group
group_folder <- list(
  setNames(rep(path_networks, length(original_ids)), original_ids),
  c(setNames(rep(path_networks, length(kept_ids)), kept_ids), setNames(rep(path_reduced, length(reduced_ids)), reduced_ids))
)
names(group_folder) <- c(collection_original, collection_reduced)

read_network <- function(id, folder) {
  names_file <- file.path(folder, paste0(id, "_names.csv"))
  matching_file <- file.path(folder, paste0(id, "_matching.csv"))
  stopifnot(file.exists(names_file), file.exists(matching_file))

  nodes <- read_csv(names_file, col_types = cols(.default = "c"), na = character())
  stopifnot(identical(names(nodes), c("name", "type")), all(nodes$type %in% type_levels), !anyDuplicated(nodes$name))
  # `label` is the text shown on the node: the name, with line breaks inside protein names of the form "SYMBOL (RP20_ID)"
  # so that the identifier fits in the node ("SYMBOL", "(RP20_", "ID)"). The `name` column is not changed.
  nodes <- nodes %>% transmute(
    id = name, type,
    label = if_else(type == "protein", str_replace(name, " \\((RP20_)", "\n(\\1\n"), name)
  )

  # first column = protein (source), second column = enriched term or miRNA (target)
  raw <- read_csv(matching_file, col_types = cols(.default = "c"), na = character())
  stopifnot(ncol(raw) == 2)
  edges <- tibble(source = raw[[1]], target = raw[[2]], interaction = "interacts with") %>% distinct()
  stopifnot(all(c(edges$source, edges$target) %in% nodes$id))

  list(nodes = as.data.frame(nodes), edges = as.data.frame(edges))
}
networks <- lapply(group_folder, function(folder) {
  ids <- sort(names(folder))
  setNames(lapply(ids, function(id) read_network(id, folder[[id]])), ids)
})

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
      mapVisualProperty("NODE_LABEL", "label", "p"),
      mapVisualProperty("NODE_FILL_COLOR", "type", "d", type_levels, fill_colours),
      mapVisualProperty("NODE_SHAPE", "type", "d", type_levels, shapes),
      mapVisualProperty("NODE_WIDTH", "type", "d", type_levels, widths),
      mapVisualProperty("NODE_HEIGHT", "type", "d", type_levels, heights),
      mapVisualProperty("NODE_LABEL_WIDTH", "type", "d", type_levels, label_widths)
    )
  )
  lockNodeDimensions(FALSE, style_name) # width and height are set separately
}

# ==== BUILD AND DRAW ====
# Every call names the network by its SUID: titles are not unique (the networks without a reduced version are in both groups).
net_suids <- c()
for (collection in names(networks)) {
  for (id in names(networks[[collection]])) {
    net <- networks[[collection]][[id]]
    suid <- createNetworkFromDataFrames(nodes = net$nodes, edges = net$edges, title = id, collection = collection)
    if (length(net_suids) == 0) make_style()
    setVisualStyle(style_name, network = suid)
    layoutNetwork(layout_name, network = suid)
    fitContent(network = suid)
    net_suids <- c(net_suids, suid)
    message("done: ", collection, " / ", id, " (", nrow(net$nodes), " nodes, ", nrow(net$edges), " edges)")
  }
}

# The style is applied once more to every network of the session, so that all of them look the same.
for (suid in net_suids) setVisualStyle(style_name, network = suid)

if (save_session) {
  saveSession(session_file)
}
