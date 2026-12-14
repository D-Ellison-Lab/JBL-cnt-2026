# Mouse-human one-to-one orthologs (Ensembl)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Makes data/orthologs/mouse_human_one2one_ensembl_jun2026.csv, used by the human comparisons.


# ============================================================================
# Ortholog table
# ============================================================================

# Genome-wide mouse->human orthologs from the pinned Ensembl archive.
attrs <- c("external_gene_name", "ensembl_gene_id", "hsapiens_homolog_ensembl_gene",
           "hsapiens_homolog_associated_gene_name", "hsapiens_homolog_orthology_type",
           "hsapiens_homolog_orthology_confidence")
xml <- paste0('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>',
  '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6">',
  '<Dataset name="mmusculus_gene_ensembl" interface="default">',
  paste0('<Attribute name="', attrs, '"/>', collapse = ""), '</Dataset></Query>')
url <- paste0("https://jun2026.archive.ensembl.org/biomart/martservice?query=", utils::URLencode(xml, reserved = TRUE))
tmp <- tempfile(fileext = ".tsv")
utils::download.file(url, tmp, method = "libcurl", quiet = TRUE)
o <- utils::read.delim(tmp, header = FALSE, sep = "\t", quote = "", stringsAsFactors = FALSE,
  col.names = c("mouse_symbol", "mouse_ensembl", "human_ensembl", "human_symbol", "orthology_type", "orthology_confidence"))
o <- o[o$human_symbol != "" & o$mouse_symbol != "" & o$orthology_type == "ortholog_one2one" & o$orthology_confidence == 1, ]
o <- unique(o[, c("mouse_symbol", "human_symbol", "mouse_ensembl", "human_ensembl")])
# keep strict 1:1 at the symbol level
o <- o[!(o$mouse_symbol %in% o$mouse_symbol[duplicated(o$mouse_symbol)]) &
       !(o$human_symbol %in% o$human_symbol[duplicated(o$human_symbol)]), ]
utils::write.csv(o, "data/orthologs/mouse_human_one2one_ensembl_jun2026.csv", row.names = FALSE)
cat("one-to-one pairs:", nrow(o), "\n")
