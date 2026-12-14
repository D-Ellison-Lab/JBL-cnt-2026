# Step 2. Marker transfer: VEH CNT -> mouse whole-kidney atlas
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Used by Supplemental Figs. 18G-I and 20.

library(ggplot2)
library(patchwork)

# ============================================================================
# Mouse transfer
# ============================================================================

# Transfer method (final): Seurat CCA label transfer restricted to reference CNT1/CNTt/CNT2 pairwise marker genes,
# default 30 CCA dims; prediction scores smoothed over each query nucleus's 30 nearest neighbors (query integrated
# space, elbow dims); call = highest smoothed score. Sensitivity: 10 and 20 dims.
# Control: two-fold VEH1 <-> VEH2. Target: all VEH CNT -> mouse whole-kidney atlas (2,149 CNT nuclei).
source("data_preparation/transfer_method/strict_transfer_functions.R")
out <- "results/transfer_method/mouse"; cache <- file.path(out, "cache"); dir.create(cache, recursive = TRUE, showWarnings = FALSE)
DIMS <- c(10, 20, 30); K <- 30
cached <- function(f, expr) { p <- file.path(cache, f); if (file.exists(p)) return(readRDS(p)); v <- expr; saveRDS(v, p); v }

R <- Matrix::readMM("cnmf/full_genes/cnt_full_counts.mtx"); R <- as(t(R), "CsparseMatrix")
rownames(R) <- readLines("cnmf/full_genes/cnt_full_genes.tsv"); colnames(R) <- readLines("cnmf/full_genes/cnt_full_barcodes.tsv")
rs <- read.csv("cnmf/full_genes/cnt_full_cell_states.csv"); rstate <- setNames(rs$state, rs$cell); rrep <- setNames(rs$Rep, rs$cell)
remb <- readRDS("results/transfer_method/veh_cnt_integrated_cca_1to30.rds")[, 1:17]   # reference elbow = 17

transfer_scores <- function(Rc, rst, Qc, tag) cached(paste0("scores_", tag, ".rds"), {
  genes <- intersect(rownames(Rc), rownames(Qc)); Rc <- Rc[genes, ]; Qc <- Qc[genes, ]
  mk <- cached(paste0("markers_", tag, ".rds"), ref_markers(Rc, rst))
  det <- Matrix::rowMeans(Qc > 0); feats <- intersect(mk, names(det)[det >= 0.05])
  list(features = length(feats), S = setNames(lapply(DIMS, function(d) seurat_scores(Rc, rst, Qc, feats, d)), DIMS)) })
smooth_call <- function(S, emb) { idx <- FindNeighbors(emb[rownames(S), ], k.param = K + 1, return.neighbor = TRUE, verbose = FALSE)@nn.idx
  M <- smooth_mat(S, idx); list(scores = M, call = STATES[max.col(M, ties.method = "first")]) }
raw_call <- function(S) STATES[max.col(S, ties.method = "first")]

# ---- control: two-fold
ctrl <- bind_rows(lapply(list(c("VEH1", "VEH2"), c("VEH2", "VEH1")), function(p) {
  rc <- names(rrep)[rrep == p[1]]; qc <- names(rrep)[rrep == p[2]]
  ts <- transfer_scores(R[, rc], rstate[rc], R[, qc], paste0("ctrl_", p[1], "_to_", p[2]))
  bind_rows(lapply(names(ts$S), function(d) { S <- ts$S[[d]]; tru <- rstate[rownames(S)]
    bind_rows(lapply(list(raw = raw_call(S), smoothed = smooth_call(S, remb)$call), function(cl) {
      rec <- sapply(STATES, function(s) mean(cl[tru == s] == s))
      data.frame(direction = paste(p, collapse = " -> "), dims = as.integer(d),
                 balanced_accuracy = round(100 * mean(rec), 1), CNTt_recall = round(100 * rec[["CNTt"]], 1),
                 CNTt_precision = round(100 * mean(tru[cl == "CNTt"] == "CNTt"), 1)) }), .id = "track") }))
}))
write.csv(ctrl, file.path(out, "control_marker_transfer_by_dims.csv"), row.names = FALSE)
cat("=== Control (two-fold VEH1 <-> VEH2)\n"); print(ctrl)

# ---- atlas
X <- Matrix::readMM("data/mouse_atlas/normal_distal_counts.mtx"); X <- as(X, "CsparseMatrix")
g <- readLines("data/mouse_atlas/normal_distal_genes.tsv"); keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]
colnames(X) <- readLines("data/mouse_atlas/normal_distal_barcodes.tsv")
obs <- read.csv("data/mouse_atlas/normal_distal_obs.csv", check.names = FALSE); rownames(obs) <- obs$cell
qc <- obs$cell[obs$SubclassLevel3 %in% c("CNT", "CNT-PC")]
emb <- cached("atlas_embedding.rds", {
  so <- CreateSeuratObject(X[, qc], meta.data = obs[qc, ]); n <- table(so$donor_id)
  so$layer <- ifelse(n[so$donor_id] >= 150, as.character(so$donor_id), paste0("pooled_", gsub("[^A-Za-z0-9]", "", so$source), "_", gsub("[^A-Za-z0-9]", "", so$assay)))
  so[["RNA"]] <- split(so[["RNA"]], f = so$layer)
  so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |> ScaleData(verbose = FALSE) |> RunPCA(npcs = 50, verbose = FALSE)
  so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated", k.weight = min(50, min(table(so$layer)) - 1), dims = 1:50, verbose = FALSE)
  so <- RunUMAP(so, reduction = "integrated", dims = 1:20, seed.use = 1, verbose = FALSE)
  list(integrated = Embeddings(so, "integrated")[qc, ], umap = Embeddings(so, "umap")[qc, ]) })
qemb <- emb$integrated[, 1:6]                                # atlas elbow = 6
ta <- transfer_scores(R, rstate, X[, qc], "atlas_allVEH")
atl <- bind_rows(lapply(names(ta$S), function(d) { S <- ta$S[[d]]
  bind_rows(lapply(list(raw = raw_call(S), smoothed = smooth_call(S, qemb)$call), function(cl)
    data.frame(dims = as.integer(d), CNT1 = round(100 * mean(cl == "CNT1"), 1), CNTt = round(100 * mean(cl == "CNTt"), 1), CNT2 = round(100 * mean(cl == "CNT2"), 1))), .id = "track") }))
write.csv(atl, file.path(out, "atlas_marker_transfer_by_dims.csv"), row.names = FALSE)
cat("=== Atlas call shares (%)\n"); print(atl); cat("features:", ta$features, "\n")

# ---- UMAPs at default 30 dims
S30 <- ta$S[["30"]]; sm <- smooth_call(S30, qemb)
d <- data.frame(UMAP_1 = emb$umap[, 1], UMAP_2 = emb$umap[, 2], atlas = obs[qc, "SubclassLevel3"],
                raw = raw_call(S30), smoothed = sm$call, axis = sm$scores[, "CNT2"] - sm$scores[, "CNT1"], cntt = sm$scores[, "CNTt"])
write.csv(cbind(cell = qc, d, sm$scores), file.path(out, "atlas_marker_transfer_30dims_per_nucleus.csv"), row.names = FALSE)
cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00")
um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
set.seed(1); dd <- d[sample(nrow(d)), ]
pc <- function(v, t) ggplot(dd, aes(UMAP_1, UMAP_2, colour = factor(.data[[v]], STATES))) + geom_point(size = 1) +
  scale_colour_manual(values = cols, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = t)
pa <- ggplot(dd, aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = 1) + scale_colour_manual(values = c(CNT = "#009E73", `CNT-PC` = "#E6AB02"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "Atlas label")
pax <- ggplot(d[order(abs(d$axis)), ], aes(UMAP_1, UMAP_2, colour = axis)) + geom_point(size = 1) +
  scale_colour_gradient2(low = "#0072B2", mid = "grey88", high = "#D55E00", midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("CNT1", "0", "CNT2"), name = NULL) +
  um + labs(title = "Smoothed CNT2 − CNT1 score")
pt <- ggplot(d[order(d$cntt), ], aes(UMAP_1, UMAP_2, colour = cntt)) + geom_point(size = 1) +
  scale_colour_gradient(low = "grey88", high = "#009E73", limits = c(0, 1), name = NULL) + um + labs(title = "Smoothed CNTt score")
sh <- round(100 * prop.table(table(factor(d$smoothed, STATES))), 1)
p <- (pa | pc("raw", "Marker transfer, raw") | pc("smoothed", sprintf("Marker transfer + smoothing\nCNT1 %.0f%% / CNTt %.0f%% / CNT2 %.0f%%", sh[["CNT1"]], sh[["CNTt"]], sh[["CNT2"]]))) /
  (plot_spacer() | pax | pt) +
  plot_annotation(title = "Mouse whole-kidney atlas (2,149 CNT nuclei): CALB1-INTACT VEH transfer",
                  subtitle = "Seurat CCA label transfer, default 30 dims, reference CNT1/CNTt/CNT2 marker genes; smoothing = scores averaged over 30 nearest neighbours (atlas space, 6 dims)")
ggsave(file.path(out, "atlas_marker_transfer_30dims_umap.png"), p, width = 18, height = 12, dpi = 230, bg = "white")
ggsave(file.path(out, "atlas_marker_transfer_30dims_umap.pdf"), p, width = 18, height = 12, bg = "white", useDingbats = FALSE)
cat("done\n")
