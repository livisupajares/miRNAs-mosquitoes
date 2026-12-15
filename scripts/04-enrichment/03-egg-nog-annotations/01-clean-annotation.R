# ~~~~~ CLEAN ANNOTATION ~~~~~
# Tidies the four tables made by 03-annotation-uniprot.py (output_uniprot_annotation/):
#   1. removes gene_primary (UniProt "Gene Names (primary)"). In these proteins it is
#      almost empty (391 of 2,820 ids) and 365 of those values are just NCBI Gene IDs
#      (e.g. 109415541), not gene symbols, so it does not help to read a term. The
#      VectorBase columns (annotation_vb, gene_name_or_symbol_vb) are the gene
#      annotation to use.
#   2. merges protein_name (UniProtKB) and prot_name_uniprot (UniParc, only filled for ids
#      UniProtKB deleted) into ONE column, protein_name_uniprot. No id has both, so
#      nothing is overwritten. Because the name no longer says where it came from,
#      annotation_from_uniparc is set to "yes" for every id whose name came from UniParc
#      (the python script only sets it when keywords, InterPro or similarity were found too).
#   3. moves every annotation column made by the python script (UniProt, UniParc and
#      VectorBase) next to annotation_string, so a protein's annotation is read in one
#      place instead of after the STRING metadata columns.
# The files are overwritten with the same name, as before. The script can be run
# again on files that were already cleaned.

# ===== Add libraries =====
library(readr)
library(dplyr)
library(tidylog, warn.conflicts = FALSE)

# ===== Import data =====
annotation_dir <- "results/03-enrichment/04-enrich-full-anotation/output_uniprot_annotation"

annotated_files <- c(
  full_expanded_all = "full-expanded-all-stringdb_annotated.csv",
  full_expanded_per_mirna = "full-expanded-per-mirna-stringdb_annotated.csv",
  immune_expanded_all = "immune-expanded-all-stringdb_annotated.csv",
  immune_expanded_per_mirna = "immune-expanded-per-mirna-stringdb_annotated.csv"
)

annotated <- lapply(
  annotated_files,
  function(file) read_csv(file.path(annotation_dir, file), guess_max = Inf, show_col_types = FALSE)
)

# ===== Clean annotation =====
# Annotation columns added by 03-annotation-uniprot.py, in the order they are read
uniprot_cols <- c(
  "protein_name_uniprot", "cc_function", "go_p", "go_f", "uniprot_keywords", "cc_similarity",
  "interpro_uniprot", "annotation_from_uniparc",
  "uniprot_status", "uniparc_id", "uniprot_id_current"
)

merge_protein_names <- function(df) {
  # Already merged (the script was run before): nothing to do
  if (!"protein_name" %in% names(df)) {
    return(df)
  }
  df %>%
    dplyr::mutate(
      annotation_from_uniparc = if_else(
        !is.na(prot_name_uniprot), "yes", as.character(annotation_from_uniparc)
      ),
      protein_name_uniprot = coalesce(as.character(protein_name), as.character(prot_name_uniprot))
    ) %>%
    dplyr::select(-protein_name, -prot_name_uniprot)
}

clean_annotation <- function(df) {
  df %>%
    # any_of(): no error if gene_primary was already removed
    dplyr::select(-any_of("gene_primary")) %>%
    merge_protein_names() %>%
    # VectorBase columns: annotation_vb, gene_name_or_symbol_vb, then _2, _3 ... as they come
    dplyr::relocate(
      any_of(uniprot_cols),
      matches("^(annotation_vb|gene_name_or_symbol_vb)"),
      .after = annotation_string
    )
}

annotated <- lapply(annotated, clean_annotation)

# ===== Save data =====
for (name in names(annotated)) {
  write.csv(annotated[[name]], file = file.path(annotation_dir, annotated_files[[name]]), row.names = FALSE)
}
