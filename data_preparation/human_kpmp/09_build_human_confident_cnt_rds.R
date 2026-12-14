# Step 9. Package the confident human CNT nuclei as one Seurat object
# Paper: https://doi.org/10.64898/2026.11.13.766571

library(Seurat)
library(Matrix)

# ============================================================================
# Seurat object
# ============================================================================

# Package the 12,559 confident human CNT nuclei as one Seurat object for the Figure 5 code.
# No re-clustering: raw counts + cell information + the round-2 UMAP from step 8.
# Output: data/human_atlas/human_confident_cnt.rds.
sc  <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv")
obs <- read.csv("data/human_atlas/healthy_distal_obs.csv", check.names = FALSE); rownames(obs) <- obs$cell
X <- as(readMM("data/human_atlas/healthy_distal_counts.mtx"), "CsparseMatrix")
g <- readLines("data/human_atlas/healthy_distal_genes.tsv"); keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]
colnames(X) <- readLines("data/human_atlas/healthy_distal_barcodes.tsv")
stopifnot(all(sc$cell %in% colnames(X)))
so <- CreateSeuratObject(X[, sc$cell], meta.data = obs[sc$cell, ])
so$seurat_clusters <- factor(sc$cluster)
emb <- as.matrix(sc[, c("UMAP_1", "UMAP_2")]); rownames(emb) <- sc$cell; colnames(emb) <- c("umap_1", "umap_2")
so[["umap"]] <- CreateDimReducObject(embeddings = emb, key = "umap_", assay = "RNA")
stopifnot(all(so$SubclassLevel3 == sc$atlas))
print(so); print(table(so$SubclassLevel3)); cat("donors:", length(unique(so$donor_id)), "\n")
saveRDS(so, "data/human_atlas/human_confident_cnt.rds")
