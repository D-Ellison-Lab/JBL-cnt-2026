# Step 3. Full-gene mouse reference for the human comparisons
# Paper: https://doi.org/10.64898/2026.11.13.766571

library(Seurat)
library(Matrix)
library(dplyr)

# ============================================================================
# Mouse reference
# ============================================================================

# Full-gene mouse reference for the HUMAN snRNA-seq comparisons.
# Cells: CALB1-INTACT VEH, from the whole-dataset object with all genes,
# instead of the Xenium-panel-restricted CNT-only object (4,761 genes).
# Genes: all strict one-to-one mouse->human orthologs (no panel restriction).
# Outputs (results/mouse_reference_full_genes/):
#   ref_celltype_logmeans.csv, ref_celltype_markers.csv   (VEH distal cell types)
#   ref_cnt_logmeans.csv, ref_cnt_pairwise_markers.csv     (VEH CNT1 / CNTt / CNT2)

out_dir <- "results/mouse_reference_full_genes"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
orth <- read.csv("data/orthologs/mouse_human_one2one_ensembl_jun2026.csv")

cp10k <- function(cm) { o <- cm %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(cm), 1)); dimnames(o) <- dimnames(cm); o }
group_logmeans <- function(norm, groups) sapply(split(colnames(norm), groups), function(cc) log2(Matrix::rowMeans(norm[, cc, drop = FALSE]) + 1))
to_human <- function(m) { m <- m[intersect(rownames(m), orth$mouse_symbol), , drop = FALSE]
  rownames(m) <- orth$human_symbol[match(rownames(m), orth$mouse_symbol)]; m }

full <- readRDS("data/05_CALB1_INTACT_cNMF_Programs.rds")

# ---- Distal cell types --------------------------------------------------------
types <- c("DCT1", "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD", "PC-IMCD", "ICA", "ICB")
ref <- subset(full, cells = colnames(full)[full$Treatment == "VEH" & full$final_annotations %in% types])
ref <- ref[intersect(rownames(ref), orth$mouse_symbol), ]
ref$type <- factor(as.character(ref$final_annotations), levels = types)
ref <- NormalizeData(ref, verbose = FALSE); Idents(ref) <- ref$type
cat("cell types:", ncol(ref), "cells x", nrow(ref), "ortholog genes\n")
lm_types <- to_human(group_logmeans(cp10k(LayerData(ref[["RNA"]], layer = "counts")), ref$type))
write.csv(data.frame(human_symbol = rownames(lm_types), lm_types, check.names = FALSE),
          file.path(out_dir, "ref_celltype_logmeans.csv"), row.names = FALSE)
mk <- FindAllMarkers(ref, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.5, test.use = "wilcox",
                     max.cells.per.ident = 2000, random.seed = 1, verbose = FALSE)
mk <- mk[mk$p_val_adj < 0.05, ]; mk$human_symbol <- orth$human_symbol[match(mk$gene, orth$mouse_symbol)]
write.csv(mk, file.path(out_dir, "ref_celltype_markers.csv"), row.names = FALSE)
cat("cell-type markers:\n"); print(table(mk$cluster))
rm(ref); invisible(gc())

# ---- CNT1 / CNTt / CNT2 ----------------------------------------------------------
states <- c("CNT1", "CNTt", "CNT2")
cnt <- subset(full, cells = colnames(full)[full$Treatment == "VEH" & full$final_annotations %in% states])
rm(full); invisible(gc())
cnt <- cnt[intersect(rownames(cnt), orth$mouse_symbol), ]
cnt$state <- factor(as.character(cnt$final_annotations), levels = states)
cnt <- NormalizeData(cnt, verbose = FALSE); Idents(cnt) <- cnt$state
cat("CNT states:", ncol(cnt), "cells x", nrow(cnt), "ortholog genes\n"); print(table(cnt$state))
lm_cnt <- to_human(group_logmeans(cp10k(LayerData(cnt[["RNA"]], layer = "counts")), cnt$state))
write.csv(data.frame(human_symbol = rownames(lm_cnt), lm_cnt, check.names = FALSE),
          file.path(out_dir, "ref_cnt_logmeans.csv"), row.names = FALSE)
pm <- bind_rows(lapply(list(c("CNT1", "CNTt"), c("CNTt", "CNT2"), c("CNT1", "CNT2")), function(p) {
  r <- FindMarkers(cnt, ident.1 = p[1], ident.2 = p[2], min.pct = 0.10, logfc.threshold = 0.25, test.use = "wilcox", verbose = FALSE)
  r$gene <- rownames(r); r$contrast <- paste(p, collapse = " vs "); r[r$p_val_adj < 0.05, ]
}))
pm$human_symbol <- orth$human_symbol[match(pm$gene, orth$mouse_symbol)]
write.csv(pm, file.path(out_dir, "ref_cnt_pairwise_markers.csv"), row.names = FALSE)
cat("CNT pairwise markers:\n"); print(table(pm$contrast))
up <- function(ct, first) pm$human_symbol[pm$contrast == ct & (if (first) pm$avg_log2FC > 0 else pm$avg_log2FC < 0)]
cat("state-specific (up vs both others): CNT1", length(intersect(up("CNT1 vs CNTt", TRUE), up("CNT1 vs CNT2", TRUE))),
    "| CNTt", length(intersect(up("CNT1 vs CNTt", FALSE), up("CNTt vs CNT2", TRUE))),
    "| CNT2", length(intersect(up("CNTt vs CNT2", FALSE), up("CNT1 vs CNT2", FALSE))), "\n")
