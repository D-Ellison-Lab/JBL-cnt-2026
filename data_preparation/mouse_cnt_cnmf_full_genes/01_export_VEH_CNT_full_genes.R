# Step 1. Export the CALB1-INTACT VEH CNT nuclei with all genes for cNMF
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Used by Fig. 3E, Fig. 5, Supplemental Figs. 17, 18 and 20.

library(Seurat)
library(Matrix)

# ============================================================================
# Export counts
# ============================================================================

# Export the CALB1-INTACT VEH CNT nuclei (CNT1 / CNTt / CNT2; 6,892) with ALL genes for cNMF.
# Same cells, labels and counts as data/CALB1_INTACT_VEH_CNT_only_cNMF.rds, but
# taken from the whole-dataset object so genes are not limited to the Xenium panel.
# Genes with zero counts in these cells are dropped.
out <- "cnmf/full_genes"
full <- readRDS("data/05_CALB1_INTACT_cNMF_Programs.rds")
cells <- colnames(full)[full$Treatment == "VEH" & full$final_annotations %in% c("CNT1", "CNTt", "CNT2")]
counts <- LayerData(full, assay = "RNA", layer = "counts")[, cells]
counts <- counts[Matrix::rowSums(counts) > 0, ]
cat("cells:", ncol(counts), " genes:", nrow(counts), "\n")
Matrix::writeMM(t(counts), file.path(out, "cnt_full_counts.mtx"))
writeLines(colnames(counts), file.path(out, "cnt_full_barcodes.tsv"))
writeLines(rownames(counts), file.path(out, "cnt_full_genes.tsv"))
write.csv(data.frame(cell = cells, state = as.character(full$final_annotations[match(cells, colnames(full))]),
                     Rep = as.character(full$Rep[match(cells, colnames(full))])),
          file.path(out, "cnt_full_cell_states.csv"), row.names = FALSE)
