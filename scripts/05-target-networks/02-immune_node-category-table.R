# ~~~~ node categories: the curated (reviewed) table ~~~~~
# Makes node_categories_reviewed.csv, the input of 04-immune_node-categories.R.
# Run order: 01 (Cytoscape tables) -> 02 (this script) -> 03 (citations, Python, optional) -> 04 (categories for Cytoscape).
#
# IMPORTANT: this table is a CURATION, not a computation. Each node was assigned 1 to 4 categories by reading its
# annotation columns (annotation_string, UniProt, InterPro, eggNOG, VectorBase), using keyword rules as a first pass
# and then checking each node by hand. The decisions are stored below as data, so the table is reproducible:
# running this script always gives exactly the same file, and every decision can be seen and changed here.
#   - categories: " | "-separated, the first one is the primary category, at most 4 (Unknown is never combined).
#   - confidence: high / medium / low (low = gene name or family only, or annotation partly conflicting).
#   - knowledge_categories: categories that come from the biology of the gene (knowledge of the gene), NOT from a matching
#     annotation term. Report them as such (or remove them) in the manuscript.
#   - note: why a call was made. UBA1, Q17NA0 and Q17NA3 are Unknown because their annotation conflicts.
# The enriched term itself is never used as evidence.
#
# The script checks that every protein node of the *_names.csv files (script 01) is in the table, and nothing else.
# If script 01 is re-run and new nodes appear, this script stops and lists them: add them to the table below.
#
# Run it from the project root (the folder with the .Rproj).

# ==== LIBRARIES ====
library(dplyr)
library(readr)
library(stringr)
library(tibble)
library(tidylog, warn.conflicts = FALSE)

# ==== PATHS ====
path_networks <- "results/04-target-networks" # *_names.csv from script 01
path_out <- "results/04-target-networks/node-categories"
dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

# ==== CATEGORIES (same names as in 04-immune_node-categories.R) ====
valid_categories <- c(
  "Signaling cascades",
  "Apoptosis, cell cycle and growth",
  "Transcription, RNA binding and post-transcriptional regulation",
  "Protein homeostasis and degradation",
  "Cytoskeleton, adhesion and trafficking",
  "Development and differentiation",
  "Metabolism and mitochondria",
  "Retrotransposon / mobile element",
  "Unknown / insufficient annotation"
)
max_categories <- 4

# ==== CURATED TABLE ====
curated <- tribble(
  ~species, ~node, ~uniprot_id, ~categories, ~confidence, ~note, ~knowledge_categories,
  "Aedes aegypti", "BNIP3", "Q175B2", "Apoptosis, cell cycle and growth | Metabolism and mitochondria", "high", NA_character_, NA_character_,
  "Aedes aegypti", "BTG1", "Q17C29", "Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "CCND3", "Q16PG7", "Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "CDK2", "Q16JH7", "Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "DAXX", "Q0IFP2", "Apoptosis, cell cycle and growth", "low", NA_character_, NA_character_,
  "Aedes aegypti", "PA2G4", "Q16MG5", "Apoptosis, cell cycle and growth", "low", NA_character_, NA_character_,
  "Aedes aegypti", "Q16S45", "Q16S45", "Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q171M1", "Q171M1", "Apoptosis, cell cycle and growth | Transcription, RNA binding and post-transcriptional regulation", "low", NA_character_, NA_character_,
  "Aedes aegypti", "TNFAIP8", "Q16HN3", "Apoptosis, cell cycle and growth", "low", NA_character_, NA_character_,
  "Aedes aegypti", "ACTB", "Q16VS2 ; Q6QNY2", "Cytoskeleton, adhesion and trafficking | Development and differentiation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "DBNL", "Q17M42", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "EPN2", "Q16WV9", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "FHDC1", "Q16U10", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "LIMS2", "Q17I99", "Cytoskeleton, adhesion and trafficking | Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "LLGL1", "Q16UF4", "Cytoskeleton, adhesion and trafficking | Apoptosis, cell cycle and growth", "low", NA_character_, NA_character_,
  "Aedes aegypti", "NF2", "Q16F39 ; Q177U9", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16JE9", "Q16JE9", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16N45", "Q16N45", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16PW1", "Q16PW1", "Cytoskeleton, adhesion and trafficking", "low", NA_character_, NA_character_,
  "Aedes aegypti", "Q1DH30", "Q1DH30", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "RAC2", "Q16V02", "Cytoskeleton, adhesion and trafficking | Signaling cascades | Development and differentiation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "RSU1", "Q17HI9", "Cytoskeleton, adhesion and trafficking", "low", NA_character_, "Cytoskeleton, adhesion and trafficking",
  "Aedes aegypti", "SEPT2", "Q179W2", "Cytoskeleton, adhesion and trafficking | Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "SEPT7", "Q17KS9", "Cytoskeleton, adhesion and trafficking | Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "igcm-1", "Q17DL2 ; Q17G69 ; Q17G70", "Cytoskeleton, adhesion and trafficking", "high", NA_character_, NA_character_,
  "Aedes aegypti", "EFNB2", "Q0IFP7", "Development and differentiation | Signaling cascades", "low", "ephrin signaling and axon guidance", NA_character_,
  "Aedes aegypti", "NUMB", "Q17L41", "Development and differentiation", "low", "Notch regulator and neural developmental protein", NA_character_,
  "Aedes aegypti", "MTCH2", "Q16ES8", "Metabolism and mitochondria", "high", NA_character_, NA_character_,
  "Aedes aegypti", "OPA1", "Q17EC7", "Metabolism and mitochondria | Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "XXYLT1", "Q16WK8 ; Q17KT8", "Metabolism and mitochondria", "low", NA_character_, NA_character_,
  "Aedes aegypti", "slc25a4", "Q16RN6 ; Q1HRU0", "Metabolism and mitochondria | Apoptosis, cell cycle and growth", "high", NA_character_, NA_character_,
  "Aedes aegypti", "ATG13", "Q177Z0", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "BTRC", "Q17FK5", "Protein homeostasis and degradation | Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "CBLB", "Q16G52 ; Q16UZ9", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "DCUN1D3", "Q16FK0 ; Q16HN1", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "FBXO11", "Q17BQ9", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "NEDD4", "Q16Z11 ; Q17HX3", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q17N97", "Q17N97", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "UBR3", "Q16LM2 ; Q16LM4 ; Q16LM5", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "ULK2", "J9HFC1 ; Q17EE6", "Protein homeostasis and degradation | Signaling cascades", "low", NA_character_, NA_character_,
  "Aedes aegypti", "USP10", "Q16LB3 ; Q17EP1", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "morgue", "Q0IF72", "Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "AKAP1", "Q16YU5", "Signaling cascades | Transcription, RNA binding and post-transcriptional regulation", "low", NA_character_, NA_character_,
  "Aedes aegypti", "ARHGAP1", "Q16WV5", "Signaling cascades | Cytoskeleton, adhesion and trafficking", "high", "GTPase regulator; kept with signaling (Rho-family GTPases themselves are under cytoskeleton)", NA_character_,
  "Aedes aegypti", "ARRB1", "Q16ID9 ; Q16NE5", "Signaling cascades", "low", NA_character_, NA_character_,
  "Aedes aegypti", "DUSP3", "Q176D4", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "ERBB2", "Q17D67", "Signaling cascades | Development and differentiation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "GPRBOS1", "Q173V0", "Signaling cascades", "high", NA_character_, "Signaling cascades",
  "Aedes aegypti", "MAP2K1", "Q16L96", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MAP2K7", "Q17FJ2 ; Q1DH08", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MAP3K11", "Q16KG9 ; Q16KH0", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MAP3K13", "Q16RU6", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MAP3K4", "Q16SX1", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MAPK10", "Q16Y83", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Mkk4", "Q17GI1", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "NLK", "Q16MK9 ; Q17BW3", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PAK3", "Q16SB0 ; Q17HS6", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PPP6R2", "Q17KC1", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PTEN", "J9HY36", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PTPN11", "Q16YG3 ; Q16YG8", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PTPN2", "Q17JS6", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Pak3", "Q17P09", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16G89", "Q16G89", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16QQ8", "Q16QQ8", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q17C93", "Q17C93", "Signaling cascades", "low", NA_character_, "Signaling cascades",
  "Aedes aegypti", "RASA2", "Q0C7B1", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "SARM1", "Q16F20", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "SOCS5", "Q0IGF1", "Signaling cascades | Apoptosis, cell cycle and growth | Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "SPHK1", "Q16YK7", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "SPRED2", "Q0IG47", "Signaling cascades", "high", NA_character_, "Signaling cascades",
  "Aedes aegypti", "SPRY2", "Q16G62", "Signaling cascades", "high", NA_character_, "Signaling cascades",
  "Aedes aegypti", "STK17B", "Q16H82", "Signaling cascades", "low", NA_character_, NA_character_,
  "Aedes aegypti", "STRN", "Q16E95", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "TNK2", "Q16FU4 ; Q16UV1", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Tak1", "Q173R9 ; Q173S0", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "grk-2", "Q174J8", "Signaling cascades", "high", NA_character_, NA_character_,
  "Aedes aegypti", "sem-5", "Q16GF8", "Signaling cascades", "high", NA_character_, "Signaling cascades",
  "Aedes aegypti", "CNOT4", "Q16VT5 ; Q175E6", "Transcription, RNA binding and post-transcriptional regulation | Protein homeostasis and degradation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "CPEB2", "Q16N83", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "CSDE1", "Q16U47", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "DAZAP1", "Q1HR40", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "DDX6", "Q16YL3", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "ETS1", "Q17EH0", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "IGF2BP3", "Q174K3", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "LIN28A", "Q17DB8", "Transcription, RNA binding and post-transcriptional regulation | Development and differentiation", "high", NA_character_, "Development and differentiation",
  "Aedes aegypti", "MEF2C", "Q17KU1", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "MEN1", "Q179C2 ; Q179R0", "Transcription, RNA binding and post-transcriptional regulation", "low", NA_character_, "Transcription, RNA binding and post-transcriptional regulation",
  "Aedes aegypti", "MSI1", "Q177R3 ; Q17NC1", "Transcription, RNA binding and post-transcriptional regulation | Development and differentiation", "high", NA_character_, "Development and differentiation",
  "Aedes aegypti", "MYC", "J9HTL1", "Transcription, RNA binding and post-transcriptional regulation", "low", NA_character_, NA_character_,
  "Aedes aegypti", "PTBP2", "Q16IC1", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "PUM2", "Q16M53", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16M54", "Q16M54", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q16RU8", "Q16RU8", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q170V1", "Q170V1", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q173T7", "Q173T7", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q17FE8", "Q17FE8", "Transcription, RNA binding and post-transcriptional regulation | Development and differentiation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q17FE9", "Q17FE9", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "Q17H53", "Q17H53", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "RBFOX2", "J9HZV2 ; Q175T7", "Transcription, RNA binding and post-transcriptional regulation | Development and differentiation", "high", NA_character_, "Development and differentiation",
  "Aedes aegypti", "TFDP1", "Q17LN7", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "TIAL1", "Q175B9", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "TNRC6C", "Q172C6 ; Q172C7 ; Q172C8", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "WWC1", "Q172V0", "Transcription, RNA binding and post-transcriptional regulation | Signaling cascades", "low", "annotation says transcription regulation; also Hippo-pathway protein", NA_character_,
  "Aedes aegypti", "ZFP36L2", "Q17IM8", "Transcription, RNA binding and post-transcriptional regulation", "high", NA_character_, NA_character_,
  "Aedes aegypti", "brat", "Q17BL6", "Transcription, RNA binding and post-transcriptional regulation | Development and differentiation", "high", NA_character_, "Development and differentiation",
  "Aedes aegypti", "J9I002", "J9I002", "Unknown / insufficient annotation", "low", NA_character_, NA_character_,
  "Aedes aegypti", "Q16M89", "Q16M89", "Unknown / insufficient annotation", "low", NA_character_, NA_character_,
  "Aedes aegypti", "Q17NA0", "Q17NA0", "Unknown / insufficient annotation", "low", "annotation conflicts: 'basement membrane proteoglycan' vs DNA-binding/nucleus", NA_character_,
  "Aedes aegypti", "Q17NA3", "Q17NA3", "Unknown / insufficient annotation", "low", "annotation conflicts: 'basement membrane proteoglycan' vs DNA-binding/nucleus", NA_character_,
  "Aedes aegypti", "TM2D2", "Q16RN1", "Unknown / insufficient annotation", "low", NA_character_, NA_character_,
  "Aedes albopictus", "HSP90AB1", "A0A182G5M6 ; A0A182HB57", "Protein homeostasis and degradation", "high", "aal-miR-970-3p weak term (duplicated HSP90 copies)", NA_character_,
  "Aedes albopictus", "A0A182G1A8", "A0A182G1A8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G1V5", "A0A182G1V5", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G284", "A0A182G284", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G4I0", "A0A182G4I0", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G632", "A0A182G632", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G6A9", "A0A182G6A9", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G6N9", "A0A182G6N9", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G7M8", "A0A182G7M8", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182G8D9", "A0A182G8D9", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GAW7", "A0A182GAW7", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GB00", "A0A182GB00", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GB50", "A0A182GB50", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GBH8", "A0A182GBH8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GBY5", "A0A182GBY5", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GBY9", "A0A182GBY9", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GBZ5", "A0A182GBZ5", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GC69", "A0A182GC69", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GD37", "A0A182GD37", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GEG1", "A0A182GEG1", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GEI8", "A0A182GEI8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GGQ6", "A0A182GGQ6", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GGV5", "A0A182GGV5", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GGW7", "A0A182GGW7", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GJT3", "A0A182GJT3", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GM03", "A0A182GM03", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GM52", "A0A182GM52", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GM87", "A0A182GM87", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GP18", "A0A182GP18", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GPS6", "A0A182GPS6", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GQQ4", "A0A182GQQ4", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GRU8", "A0A182GRU8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GRW5", "A0A182GRW5", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GSH6", "A0A182GSH6", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GT83", "A0A182GT83", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GUG3", "A0A182GUG3", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GWT3", "A0A182GWT3", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GZD8", "A0A182GZD8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182GZX4", "A0A182GZX4", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H060", "A0A182H060", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H373", "A0A182H373", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H3K8", "A0A182H3K8", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H3T1", "A0A182H3T1", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H3V6", "A0A182H3V6", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H3Z5", "A0A182H3Z5", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H530", "A0A182H530", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H5P7", "A0A182H5P7", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H637", "A0A182H637", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H681", "A0A182H681", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H7E8", "A0A182H7E8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H869", "A0A182H869", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H8T5", "A0A182H8T5", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182H9B0", "A0A182H9B0", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HA07", "A0A182HA07", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HB25", "A0A182HB25", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HB39", "A0A182HB39", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HDC0", "A0A182HDC0", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HDI8", "A0A182HDI8", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HDJ1", "A0A182HDJ1", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HDN6", "A0A182HDN6", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HE13", "A0A182HE13", "Retrotransposon / mobile element", "high", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HEF9", "A0A182HEF9", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HEI5", "A0A182HEI5", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "A0A182HF73", "A0A182HF73", "Retrotransposon / mobile element", "medium", NA_character_, NA_character_,
  "Aedes albopictus", "AKAP10", "A0A182GKJ0 ; A0A182GTR5", "Signaling cascades | Metabolism and mitochondria", "low", "aal-miR-998 weak term (two near-identical copies)", NA_character_,
  "Aedes albopictus", "PPP5C", "A0A182G5Y8", "Signaling cascades", "low", "aal-miR-970-3p weak term; also Hsp90 co-chaperone", NA_character_,
  "Aedes albopictus", "UBA1", "A0A182GI84", "Unknown / insufficient annotation", "low", "eggNOG says E1 enzyme (UBA1) domains; InterPro/UniProt/VectorBase say reverse transcriptase. Conflicting, so Unknown", NA_character_
)

# ==== CHECKS ====
cat_list <- str_split(curated$categories, "\\s*\\|\\s*")
stopifnot(
  !anyDuplicated(curated[c("species", "node")]),
  all(unlist(cat_list) %in% valid_categories),
  all(lengths(cat_list) <= max_categories),
  !any(vapply(cat_list, function(x) "Unknown / insufficient annotation" %in% x && length(x) > 1, logical(1)))
)

# Same nodes as the networks (the STRINGdb name in parentheses of the weak aal nodes is removed, as in script 04)
files_names <- list.files(path_networks, pattern = "_names\\.csv$", full.names = TRUE)
stopifnot(length(files_names) > 0)
net_nodes <- lapply(files_names, function(f) {
  read_csv(f, col_types = cols(.default = "c"), na = c("NA", "")) %>%
    mutate(species = if_else(str_starts(basename(f), "aae_"), "Aedes aegypti", "Aedes albopictus")) %>%
    filter(type == "protein") %>%
    mutate(node = str_remove(name, "\\s\\(RP20_[^)]*\\)$")) %>%
    select(species, node)
}) %>%
  bind_rows() %>%
  distinct()

missing_in_table <- anti_join(net_nodes, curated, by = c("species", "node"))
not_in_networks <- anti_join(curated, net_nodes, by = c("species", "node"))
if (nrow(missing_in_table) > 0 || nrow(not_in_networks) > 0) {
  print(missing_in_table)
  print(not_in_networks)
  stop("The curated table and the networks do not have the same nodes (see above): ",
       nrow(missing_in_table), " node(s) missing in the table, ", nrow(not_in_networks), " not in the networks.")
}

# ==== SAVE ====
reviewed <- curated %>%
  mutate(
    all_categories = str_squish(categories),
    primary_category = str_trim(str_extract(all_categories, "^[^|]+")),
    n_categories = str_count(all_categories, "\\|") + 1
  ) %>%
  select(species, node, uniprot_id, primary_category, all_categories, n_categories, confidence, note, knowledge_categories)
write_csv(reviewed, file.path(path_out, "node_categories_reviewed.csv"))
