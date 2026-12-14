# Step 1. Mouse controls; makes the integrated VEH CNT embedding
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Writes results/transfer_method/veh_cnt_integrated_cca_1to30.rds, used by steps 2 and 3.

library(ggplot2)
library(patchwork)

# ============================================================================
# Strict transfer
# ============================================================================

# Strict transfer method: (A) positive control VEH1 -> VEH2 within CALB1-INTACT; (B) all VEH -> mouse whole-kidney atlas;
# plus mixing control and metacell composition check on the atlas.
source("data_preparation/transfer_method/strict_transfer_functions.R")
out <- "results/transfer_method/mouse"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(20261110)

# reference: CALB1-INTACT VEH CNT (all genes) + its integrated embedding (elbow = 17 dims)
R <- Matrix::readMM("cnmf/full_genes/cnt_full_counts.mtx"); R <- as(t(R), "CsparseMatrix")
rownames(R) <- readLines("cnmf/full_genes/cnt_full_genes.tsv"); colnames(R) <- readLines("cnmf/full_genes/cnt_full_barcodes.tsv")
rs <- read.csv("cnmf/full_genes/cnt_full_cell_states.csv"); rstate <- setNames(rs$state, rs$cell); rrep <- setNames(rs$Rep, rs$cell)
emb_file <- "results/transfer_method/veh_cnt_integrated_cca_1to30.rds"
if (!file.exists(emb_file)) {
  x <- readRDS("data/05_CALB1_INTACT_cNMF_Programs.rds")
  saveRDS(Embeddings(x, "integrated.cca")[colnames(R), 1:30], emb_file); rm(x); invisible(gc())
}
remb <- readRDS(emb_file)[, 1:17]
rgroup <- setNames(paste(rstate, rrep, sep = "_"), names(rstate))

# ---------------- (A) positive control: VEH1 -> VEH2 ----------------
c1 <- names(rrep)[rrep == "VEH1"]; c2 <- names(rrep)[rrep == "VEH2"]
A <- run_transfer(R[, c1], rstate[c1], R[, c2], q_emb = remb[c2, ], q_group = setNames(rep("VEH2", length(c2)), c2),
                  r_emb = remb[c1, ], r_group = rgroup[c1])
truth <- rstate[c2]
mc_truth <- sapply(A$qmc$members, function(cc) { t <- table(truth[cc]); names(t)[which.max(t)] })
mc_purity <- sapply(A$qmc$members, function(cc) max(table(truth[cc])) / length(cc))
acc <- function(call, tru) { k <- call != "uncertain"
  data.frame(`% called` = round(100 * mean(k), 1), `accuracy of calls` = round(100 * mean(call[k] == tru[k]), 1),
             `CNTt recall` = round(100 * mean(call[tru == "CNTt"] == "CNTt"), 1),
             `CNTt precision` = round(100 * mean(tru[call == "CNTt"] == "CNTt"), 1), check.names = FALSE) }
pc <- bind_rows(single = acc(A$single$call, truth[rownames(A$single)]), smoothed = acc(A$smoothed$call, truth[rownames(A$smoothed)]),
                metacell = acc(A$metacell$call, mc_truth[rownames(A$metacell)]), .id = "track")
pc$`median metacell purity` <- c(NA, NA, round(100 * median(mc_purity), 1))
write.csv(pc, file.path(out, "positive_control_VEH1_to_VEH2.csv"), row.names = FALSE)
conf <- lapply(list(single = A$single$call, smoothed = A$smoothed$call), function(v) table(truth = truth[c2], call = factor(v, c(STATES, "uncertain"))))
conf$metacell <- table(truth = mc_truth[rownames(A$metacell)], call = factor(A$metacell$call, c(STATES, "uncertain")))
capture.output(print(conf), file = file.path(out, "positive_control_confusion.txt"))
cat("=== Positive control (VEH1 -> VEH2)\n"); print(pc); print(conf)

# ---------------- (B) all VEH -> mouse atlas ----------------
X <- Matrix::readMM("data/mouse_atlas/normal_distal_counts.mtx"); X <- as(X, "CsparseMatrix")
g <- readLines("data/mouse_atlas/normal_distal_genes.tsv"); keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]
colnames(X) <- readLines("data/mouse_atlas/normal_distal_barcodes.tsv")
obs <- read.csv("data/mouse_atlas/normal_distal_obs.csv", check.names = FALSE); rownames(obs) <- obs$cell
qc <- obs$cell[obs$SubclassLevel3 %in% c("CNT", "CNT-PC")]
so <- CreateSeuratObject(X[, qc], meta.data = obs[qc, ]); n <- table(so$donor_id)
so$layer <- ifelse(n[so$donor_id] >= 150, as.character(so$donor_id), paste0("pooled_", gsub("[^A-Za-z0-9]", "", so$source), "_", gsub("[^A-Za-z0-9]", "", so$assay)))
so[["RNA"]] <- split(so[["RNA"]], f = so$layer)
so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |> ScaleData(verbose = FALSE) |> RunPCA(npcs = 50, verbose = FALSE)
so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated", k.weight = min(50, min(table(so$layer)) - 1), dims = 1:50, verbose = FALSE)
so <- RunUMAP(so, reduction = "integrated", dims = 1:20, seed.use = 1, verbose = FALSE)
qemb <- Embeddings(so, "integrated")[qc, 1:6]          # atlas elbow = 6 dims
umap <- Embeddings(so, "umap")[qc, ]
B <- run_transfer(R, rstate, X[, qc], q_emb = qemb, q_group = setNames(obs[qc, "donor_id"], qc), r_emb = remb, r_group = rgroup)
sh <- rbind(single = share(B$single$call), smoothed = share(B$smoothed$call), metacell = share(B$metacell$call))
write.csv(sh, file.path(out, "atlas_call_shares.csv")); cat("=== Mouse atlas call shares (%)\n"); print(sh)
cat("features:", B$features, "| metacell features:", B$features_mc, "| query metacells:", length(B$qmc$members), "\n")
fail <- with(B$single, c(`dims disagree` = mean(!dims_agree), `top < 0.5` = mean(min_top_score < 0.5), `methods disagree` = mean(cor_top != seurat_top),
                         `cor margin < 0.05` = mean(cor_margin < 0.05)))
cat("single-nucleus failure reasons (% of nuclei, not exclusive):\n"); print(round(100 * fail, 1))

# metacell composition: spread of single-nucleus raw axis (Seurat 20 dims, CNT2 - CNT1) inside metacells, by metacell call
ax <- B$raw_scores_20[, "CNT2"] - B$raw_scores_20[, "CNT1"]
comp <- bind_rows(lapply(names(B$qmc$members), function(id) { m <- B$qmc$members[[id]]
  data.frame(metacell = id, call = B$metacell[id, "call"], n = length(m), median_axis = median(ax[m]), iqr_axis = IQR(ax[m])) }))
comp_s <- comp |> group_by(call) |> summarise(metacells = n(), `median of member axis` = round(median(median_axis), 2),
                                              `median within-metacell IQR` = round(median(iqr_axis), 2), .groups = "drop")
write.csv(comp_s, file.path(out, "atlas_metacell_composition.csv"), row.names = FALSE); cat("=== Metacell composition\n"); print(comp_s)

# mixing control: artificial metacells of 10 CNT1-end + 10 CNT2-end nuclei (bottom / top quartile of raw axis)
lo <- names(ax)[ax <= quantile(ax, 0.25)]; hi <- names(ax)[ax >= quantile(ax, 0.75)]
mixM <- sapply(1:100, function(i) Matrix::rowSums(X[rownames(R)[rownames(R) %in% rownames(X)], c(sample(lo, 10), sample(hi, 10))]))
mixM <- as(mixM, "CsparseMatrix"); colnames(mixM) <- paste0("mix_", 1:100)
genes <- intersect(rownames(R), rownames(mixM)); feats <- intersect(B$markers, genes)
Smix <- lapply(c(10, 20, 30), function(d) seurat_scores(B$rmc$counts[genes, ], B$rmc_state, cbind(B$qmc$counts[genes, ], mixM[genes, ]), feats, d))
Cmix <- cor_scores(B$rmc$counts[genes, ], B$rmc_state, cbind(B$qmc$counts[genes, ], mixM[genes, ]), feats)
mixcall <- strict_call(lapply(Smix, function(S) S[colnames(mixM), ]), Cmix[colnames(mixM), ])
cat("=== Mixing control (artificial CNT1-end + CNT2-end metacells):\n"); print(share(mixcall$call))
write.csv(as.data.frame(t(as.matrix(share(mixcall$call)))), file.path(out, "atlas_mixing_control.csv"), row.names = FALSE)

# figures
cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00", uncertain = "grey85"); lev <- names(cols)
mc_of <- setNames(rep(names(B$qmc$members), lengths(B$qmc$members)), unlist(B$qmc$members))
d <- data.frame(UMAP_1 = umap[, 1], UMAP_2 = umap[, 2], single = B$single[qc, "call"], smoothed = B$smoothed[qc, "call"],
                metacell = B$metacell[mc_of[qc], "call"], atlas = obs[qc, "SubclassLevel3"])
write.csv(cbind(cell = qc, d), file.path(out, "atlas_per_nucleus_calls.csv"), row.names = FALSE)
um <- theme_void(base_size = 13) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
pcat <- function(v, title) { dd <- d; dd$v <- factor(dd[[v]], lev); dd <- dd[order(dd$v != "uncertain"), ]
  ggplot(dd, aes(UMAP_1, UMAP_2, colour = v)) + geom_point(size = 0.8) + scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3.5))) + um + labs(title = title) }
p <- (pcat("single", sprintf("Single nuclei (%.0f%% called)", 100 - sh["single", "uncertain"])) |
        pcat("smoothed", sprintf("Single nuclei, smoothed (%.0f%% called)", 100 - sh["smoothed", "uncertain"])) |
        pcat("metacell", sprintf("Metacells, members coloured (%.0f%% called)", 100 - sh["metacell", "uncertain"]))) +
  plot_annotation(title = "Mouse whole-kidney atlas: strict transfer method (no clustering)",
                  subtitle = "Calls require: same state at 10/20/30 CCA dims, top score \u2265 0.5 at all, agreement with correlation method (margin \u2265 0.05)")
ggsave(file.path(out, "atlas_strict_calls.png"), p, width = 18, height = 6, dpi = 230, bg = "white")
saveRDS(list(A = A[c("single", "smoothed", "metacell", "features")], B = B[c("single", "smoothed", "metacell", "features", "features_mc")]), file.path(out, "results.rds"))
cat("done\n")
