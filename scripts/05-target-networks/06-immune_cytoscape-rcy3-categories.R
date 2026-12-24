# ~~~~ node categories as a ring around each protein node, in Cytoscape with RCy3 ~~~~~
# Adds the functional categories of the proteins (results/04-target-networks/node-categories/, scripts 02 and 03) to the
# networks that are open in Cytoscape. A protein with more than one category gets a ring with one equal segment per category;
# the segment colours are the ones of category_palette.csv (the colours of node_categories_barplot.png).
#   - the node table of every network gets the columns cat_* (1 = the protein is in that category, 0 = it is not)
#   - a copy of the style of 05-immune_cytoscape-rcy3-figures.R is made and a ring chart (custom graphics, slot 1) is set on it,
#     centred on the node and larger than the node, so that the node colour and the label stay visible inside the ring
#   - the new style is applied to all networks and a new session is saved. The open session and its file are not changed.
# Enriched terms and miRNAs have no categories, so they get no ring.
#
# Needs: Cytoscape open with the session made by 05-immune_cytoscape-rcy3-figures.R (the one with the networks arranged by
# hand can be used: node positions are not touched) and the RCy3 package.
# Run it from the project root (the folder with the .Rproj), e.g. source("scripts/05-target-networks/06-immune_cytoscape-rcy3-categories.R").
# Output (path_out):
#   <session_name>.cys : Cytoscape session with the networks and the rings (if save_session is TRUE)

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
path_categories <- "results/04-target-networks/node-categories" # *_names_categories.csv and category_palette.csv
path_out <- "results/04-target-networks/cytoscape-figures"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ==== SETTINGS ====
base_style <- "mirna-enrichment-immune" # style made by script 05; it is copied, not changed
category_style <- "mirna-enrichment-immune-categories"
ring_size <- 100 # diameter of the ring in Cytoscape units; must be larger than the width of the protein nodes (85)
ring_hole <- 0.88 # size of the empty centre as a fraction of the diameter (higher = thinner ring)
save_session <- TRUE
session_name <- "immune_networks_categories_rcy3"
overwrite_session <- TRUE # TRUE replaces a session file of the same name

# ==== CHECK CYTOSCAPE ====
cytoscapePing() # stops with a message if Cytoscape is not open
print(cytoscapeVersionInfo())

net_suids <- as.numeric(unlist(getNetworkList(getSUIDs = TRUE)))
if (length(net_suids) == 0) {
  stop("Cytoscape has no networks open. Open the session made by script 05 and run the script again.")
}
if (!base_style %in% getVisualStyleNames()) {
  stop('Style "', base_style, '" is not in this Cytoscape session. Open the session made by script 05.')
}
session_file <- file.path(path_out, paste0(session_name, ".cys"))
if (save_session && file.exists(session_file) && !overwrite_session) {
  stop(session_file, " already exists. Move it, change session_name, or set overwrite_session <- TRUE.")
}

# ==== READ THE CATEGORIES ====
palette <- read_csv(file.path(path_categories, "category_palette.csv"), col_types = cols(.default = "c"))
stopifnot(identical(names(palette), c("category", "column", "colour")), !anyDuplicated(palette$column))
cat_cols <- palette$column # the order of the slices

category_files <- list.files(path_categories, pattern = "_names_categories\\.csv$", full.names = TRUE)
stopifnot(length(category_files) > 0)
proteins <- bind_rows(lapply(category_files, function(f) {
  read_csv(f, col_types = cols(.default = "c"), na = character()) %>%
    filter(type == "protein") %>%
    select(name, all_of(cat_cols))
})) %>%
  distinct() %>%
  mutate(across(all_of(cat_cols), as.integer))
# the same protein name must have the same categories in every network
stopifnot(!anyDuplicated(proteins$name))
stopifnot(all(unlist(proteins[cat_cols]) %in% c(0L, 1L)), all(rowSums(proteins[cat_cols]) >= 1))
message(nrow(proteins), " proteins with categories (",
  paste(names(table(rowSums(proteins[cat_cols]))), "categories:", table(rowSums(proteins[cat_cols])), collapse = "; "), ")")
lookup <- as.data.frame(proteins)

# ==== ADD THE COLUMNS TO THE NODE TABLES ====
for (suid in net_suids) {
  loadTableData(lookup, data.key.column = "name", table = "node", table.key.column = "name", network = suid)
  nodes <- getTableColumns("node", columns = c("name", "type", cat_cols[1]), network = suid)
  n_missing <- sum(nodes$type == "protein" & is.na(nodes[[cat_cols[1]]]))
  if (n_missing > 0) {
    warning(n_missing, " protein node(s) of network ", getNetworkName(suid), " have no category: ",
      paste(nodes$name[nodes$type == "protein" & is.na(nodes[[cat_cols[1]]])], collapse = ", "))
  }
}

# ==== STYLE ====
# A copy of the style of script 05, so that the style of the first figures stays as it is.
if (category_style %in% getVisualStyleNames()) deleteVisualStyle(category_style)
copyVisualStyle(base_style, category_style)
# The chart is set while the style is in use by a network that has the columns.
setVisualStyle(category_style, network = net_suids[1])
# By default Cytoscape makes the chart as large as the node; the sync is switched off so that the ring can be larger.
# Cytoscape ring charts are always round.
syncNodeCustomGraphicsSize(FALSE, style.name = category_style)
setNodeCustomRingChart(columns = cat_cols, colors = palette$colour, startAngle = 90, holeSize = ring_hole, slot = 1, style.name = category_style)
setNodeCustomPosition(
  nodeAnchor = "C", graphicAnchor = "C", justification = "C",
  xOffset = 0, yOffset = 0, slot = 1, style.name = category_style
)
setVisualPropertyDefault(
  list(visualProperty = "NODE_CUSTOMGRAPHICS_SIZE_1", value = ring_size),
  style.name = category_style
)

# ==== APPLY AND SAVE ====
# Every network is named by its SUID: network titles are not unique (some networks are in both groups).
for (suid in net_suids) setVisualStyle(category_style, network = suid)
message("rings set on ", length(net_suids), " networks")

if (save_session) {
  saveSession(session_file)
}
