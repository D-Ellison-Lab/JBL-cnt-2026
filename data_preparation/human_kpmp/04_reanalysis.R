# Step 4. Human CNT and CNT-PC re-analysis
# Paper: https://doi.org/10.64898/2026.11.13.766571

library(Seurat)
library(SeuratObject)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(DT)

# ============================================================================
# Settings
# ============================================================================

params <- list(
  project_root = ".",
  human_dir = "data/human_atlas",
  reference_dir = "results/mouse_reference_full_genes",
  mouse_full_rds = "data/05_CALB1_INTACT_cNMF_Programs.rds",
  orthologs = "data/orthologs/mouse_human_one2one_ensembl_jun2026.csv",
  resolution = 0.4,
  min_donor_nuclei_own_layer = 150,
  rule_dct_slc12a3 = 0.50,
  rule_cd_slc8a1 = 0.40,
  rule_ic_markers = 0.30,
  rule_other_markers = 0.20,
  rule_other_relative = 1.5,
  rule_medulla_papilla = 0.50,
  rule_single_donor = 0.50,
  rule_low_umi_ratio = 0.50,
  assign_margin = 0.05,
  min_detect = 0.05,
  min_donor_nuclei_test = 20
)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Setup
# ============================================================================

options(stringsAsFactors = FALSE)
project_root <- params$project_root
knitr::opts_knit$set(root.dir = project_root)
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.align = "center", dpi = 160, out.width = "100%")
set.seed(20261109)
out_dir <- file.path(project_root, "results", "human_atlas_CNT", "reanalysis")
figure_dir <- file.path(out_dir, "figures"); table_dir <- file.path(out_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE); dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
ref_dir <- file.path(project_root, params$reference_dir)

cnt_colors <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00", unassigned = "grey70")
atlas_colors <- c(CNT = "#009E73", `CNT-PC` = "#E6AB02")
datatable_compact <- function(x, caption = NULL, page_length = 10) {
  DT::datatable(x, rownames = FALSE, filter = "top", caption = caption,
                options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE))
}
zrow <- function(x) { z <- t(scale(t(x))); z[!is.finite(z)] <- 0; z }
save_fig <- function(p, name, w, h) ggsave(file.path(figure_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
ut <- theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold"))

# ============================================================================
# Human CNT and CNT-PC re-analysis: Starting population
# ============================================================================

X <- Matrix::readMM(file.path(params$human_dir, "healthy_distal_counts.mtx")); X <- as(X, "CsparseMatrix")
genes <- readLines(file.path(params$human_dir, "healthy_distal_genes.tsv"))
obs <- read.csv(file.path(params$human_dir, "healthy_distal_obs.csv"), check.names = FALSE)
keep <- !duplicated(genes); X <- X[keep, ]; rownames(X) <- genes[keep]; colnames(X) <- obs$cell; rownames(obs) <- obs$cell
start_cells <- obs$cell[obs$SubclassLevel3 %in% c("CNT", "CNT-PC")]
obs <- obs[start_cells, ]; X <- X[, start_cells]

datatable_compact(
  obs |> group_by(atlas_label = SubclassLevel3) |>
    summarise(nuclei = n(), donors = n_distinct(donor_id), median_UMIs = median(nCount_RNA), .groups = "drop"),
  caption = "Healthy reference, reference-state CNT and CNT-PC nuclei (KPMP Atlas v2)", page_length = 5)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Starting population
# ============================================================================

layer_key <- function(meta) {
  n <- table(meta$donor_id)
  ifelse(n[meta$donor_id] >= params$min_donor_nuclei_own_layer, as.character(meta$donor_id),
         paste0("pooled_small_donors_", gsub("[^A-Za-z0-9]", "", meta$assay)))
}
cluster_cells <- function(cells) {
  so <- CreateSeuratObject(X[, cells], meta.data = obs[cells, ])
  so$layer <- layer_key(so@meta.data)
  so[["RNA"]] <- split(so[["RNA"]], f = so$layer)
  so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
    ScaleData(verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE)
  so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated",
                        k.weight = 50, verbose = FALSE)
  so <- FindNeighbors(so, reduction = "integrated", dims = 1:20, verbose = FALSE)
  so <- FindClusters(so, resolution = params$resolution, random.seed = 1, verbose = FALSE)
  so <- RunUMAP(so, reduction = "integrated", dims = 1:20, seed.use = 1, verbose = FALSE)
  JoinLayers(so)
}
other_genes <- intersect(c("LRP2", "UMOD", "PTPRC", "PECAM1"), rownames(X))
pop_other_det <- Matrix::rowMeans(X[other_genes, start_cells, drop = FALSE] > 0)
rule_markers <- c("SLC12A3", "SLC8A1", "FOXI1", "ATP6V1G3", "LRP2", "UMOD", "PTPRC", "PECAM1",
                  "CALB1", "TRPV5", "KLK1", "SCNN1G", "AQP2", "AQP3", "AVPR2", "ELF5")
evaluate_clusters <- function(so) {
  k <- as.character(so$seurat_clusters)
  counts <- LayerData(so, layer = "counts")
  detc <- sapply(split(colnames(so), k), function(cc) Matrix::rowMeans(counts[intersect(rule_markers, rownames(counts)), cc, drop = FALSE] > 0))
  pop_median <- median(so$nCount_RNA)
  ev <- data.frame(cluster = colnames(detc), n = as.integer(table(k)[colnames(detc)])) |>
    mutate(
      pct_atlas_CNT_PC = round(100 * as.numeric(tapply(so$SubclassLevel3 == "CNT-PC", k, mean)[cluster]), 1),
      donors = as.integer(tapply(so$donor_id, k, function(x) length(unique(x)))[cluster]),
      top_donor_share = round(as.numeric(tapply(so$donor_id, k, function(x) max(table(x)) / length(x))[cluster]), 2),
      medulla_papilla_share = round(as.numeric(tapply(so$region %in% c("Medulla", "Papilla"), k, mean)[cluster]), 2),
      median_UMIs = as.numeric(tapply(so$nCount_RNA, k, median)[cluster]),
      SLC12A3 = detc["SLC12A3", cluster], SLC8A1 = detc["SLC8A1", cluster],
      IC_max = pmax(detc["FOXI1", cluster], detc["ATP6V1G3", cluster]),
      other_max = apply(detc[intersect(c("LRP2", "UMOD", "PTPRC", "PECAM1"), rownames(detc)), cluster, drop = FALSE], 2, max),
      other_flag = apply(detc[other_genes, cluster, drop = FALSE] >= params$rule_other_markers &
                           detc[other_genes, cluster, drop = FALSE] >= params$rule_other_relative * pop_other_det[other_genes], 2, any))
  reasons <- with(ev, cbind(
    `1 DCT (SLC12A3)` = SLC12A3 >= params$rule_dct_slc12a3,
    `2 collecting duct (SLC8A1 low)` = SLC8A1 < params$rule_cd_slc8a1,
    `3 intercalated` = IC_max >= params$rule_ic_markers,
    `4 other contamination` = other_flag,
    `5 not cortical` = medulla_papilla_share >= params$rule_medulla_papilla,
    `6 single donor` = top_donor_share > params$rule_single_donor,
    `7 low quality` = median_UMIs < params$rule_low_umi_ratio * pop_median))
  ev$removal_reason <- apply(reasons, 1, function(r) if (any(r)) paste(colnames(reasons)[r], collapse = "; ") else "")
  ev$decision <- ifelse(ev$removal_reason == "", "keep", "remove")
  list(table = ev, detection = detc)
}
show_eval <- function(ev, caption) {
  datatable_compact(ev |> dplyr::select(-other_flag) |> mutate(across(c(SLC12A3, SLC8A1, IC_max, other_max), ~ round(100 * .x))) |>
                      dplyr::rename(`SLC12A3 %` = SLC12A3, `SLC8A1 %` = SLC8A1, `FOXI1/ATP6V1G3 max %` = IC_max,
                                    `LRP2/UMOD/PTPRC/PECAM1 max %` = other_max),
                    caption = caption, page_length = 20)
}

# ============================================================================
# Human CNT and CNT-PC re-analysis: Round 1: re-cluster all CNT + CNT-PC
# ============================================================================

so1 <- cluster_cells(start_cells)
ev1 <- evaluate_clusters(so1)
utils::write.csv(ev1$table, file.path(table_dir, "round1_cluster_evaluation.csv"), row.names = FALSE)
show_eval(ev1$table, "Round 1 sub-clusters and rule evaluation (detections in %)")

# ============================================================================
# Human CNT and CNT-PC re-analysis: Round 1: re-cluster all CNT + CNT-PC
# ============================================================================

d1 <- data.frame(Embeddings(so1, "umap")[, 1:2], atlas = so1$SubclassLevel3, cluster = as.character(so1$seurat_clusters))
colnames(d1)[1:2] <- c("UMAP_1", "UMAP_2")
d1$decision <- ev1$table$decision[match(d1$cluster, ev1$table$cluster)]
cent1 <- d1 |> group_by(cluster) |> summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
p1 <- (ggplot(d1, aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = 0.15, alpha = 0.6) +
         scale_colour_manual(values = atlas_colors) + guides(colour = guide_legend(override.aes = list(size = 3))) +
         ut + labs(title = "Atlas label", colour = NULL)) |
  (ggplot(d1, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = 0.15, alpha = 0.6) +
     geom_label(data = cent1, aes(label = cluster), colour = "black", size = 3, label.size = 0, fill = "white", alpha = 0.8) +
     ut + theme(legend.position = "none") + labs(title = "Round 1 sub-clusters")) |
  (ggplot(d1, aes(UMAP_1, UMAP_2, colour = decision)) + geom_point(size = 0.15, alpha = 0.6) +
     scale_colour_manual(values = c(keep = "#2C7FB8", remove = "#D7301F")) +
     guides(colour = guide_legend(override.aes = list(size = 3))) + ut + labs(title = "Kept vs removed", colour = NULL))
print(p1); save_fig(p1, "round1_umap.png", 15, 5.5)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Removed in round 1
# ============================================================================

removed1 <- ev1$table |> filter(decision == "remove")
removed_cells1 <- colnames(so1)[as.character(so1$seurat_clusters) %in% removed1$cluster]
kept_cells1 <- setdiff(colnames(so1), removed_cells1)
datatable_compact(removed1 |> dplyr::select(cluster, n, pct_atlas_CNT_PC, donors, top_donor_share, medulla_papilla_share,
                                            median_UMIs, removal_reason) |>
                    mutate(top_donor_share = round(100 * top_donor_share), medulla_papilla_share = round(100 * medulla_papilla_share)),
                  caption = "Round 1 removals (shares in %)", page_length = 20)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Round 2: re-cluster the kept nuclei
# ============================================================================

so2 <- cluster_cells(kept_cells1)
ev2 <- evaluate_clusters(so2)
utils::write.csv(ev2$table, file.path(table_dir, "round2_cluster_evaluation.csv"), row.names = FALSE)
show_eval(ev2$table, "Round 2 (final) sub-clusters and rule evaluation (detections in %)")
removed2 <- ev2$table |> filter(decision == "remove")
removed_cells2 <- colnames(so2)[as.character(so2$seurat_clusters) %in% removed2$cluster]
final_cells <- setdiff(colnames(so2), removed_cells2)
so_final <- subset(so2, cells = final_cells)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Full removal log
# ============================================================================

log_df <- bind_rows(
  removed1 |> mutate(round = 1),
  removed2 |> mutate(round = 2)
) |> dplyr::select(round, cluster, n, pct_atlas_CNT_PC, donors, removal_reason)
summary_log <- data.frame(
  step = c("Start: healthy CNT + CNT-PC", "Removed in round 1", "Removed in round 2", "Final confident CNT"),
  nuclei = c(length(start_cells), length(removed_cells1), length(removed_cells2), length(final_cells)),
  atlas_CNT = c(sum(obs[start_cells, "SubclassLevel3"] == "CNT"), sum(obs[removed_cells1, "SubclassLevel3"] == "CNT"),
                sum(obs[removed_cells2, "SubclassLevel3"] == "CNT"), sum(obs[final_cells, "SubclassLevel3"] == "CNT")),
  atlas_CNT_PC = c(sum(obs[start_cells, "SubclassLevel3"] == "CNT-PC"), sum(obs[removed_cells1, "SubclassLevel3"] == "CNT-PC"),
                   sum(obs[removed_cells2, "SubclassLevel3"] == "CNT-PC"), sum(obs[final_cells, "SubclassLevel3"] == "CNT-PC")))
reason_counts <- bind_rows(lapply(seq_len(nrow(log_df)), function(i)
  data.frame(reason = strsplit(log_df$removal_reason[i], "; ")[[1]], nuclei = log_df$n[i]))) |>
  group_by(reason) |> summarise(clusters = n(), nuclei = sum(nuclei), .groups = "drop")
utils::write.csv(log_df, file.path(table_dir, "removal_log.csv"), row.names = FALSE)
utils::write.csv(summary_log, file.path(table_dir, "removal_summary.csv"), row.names = FALSE)
utils::write.csv(data.frame(cell = c(removed_cells1, removed_cells2),
                            round = c(rep(1, length(removed_cells1)), rep(2, length(removed_cells2)))),
                 file.path(table_dir, "removed_nuclei.csv"), row.names = FALSE)
datatable_compact(summary_log, caption = "Nuclei at each step (by atlas label)", page_length = 5)
datatable_compact(log_df, caption = "Every removed sub-cluster and why", page_length = 20)
datatable_compact(reason_counts, caption = "Nuclei removed per rule (a cluster can meet more than one rule)", page_length = 10)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Final confident CNT
# ============================================================================

k_final <- as.character(so_final$seurat_clusters)
counts_f <- LayerData(so_final, layer = "counts")
mk_show <- intersect(c("SLC12A3", "CALB1", "SLC8A1", "TRPV5", "KLK1", "SCNN1G", "AQP2", "AQP3", "AVPR2", "FXYD4", "GATA3", "ELF5"), rownames(counts_f))
det_f <- sapply(split(colnames(so_final), k_final), function(cc) Matrix::rowMeans(counts_f[mk_show, cc, drop = FALSE] > 0))
p_mk <- as.data.frame(as.table(det_f)) |> setNames(c("gene", "cluster", "detection")) |>
  mutate(gene = factor(gene, mk_show)) |>
  ggplot(aes(gene, cluster, fill = detection)) + geom_tile(colour = "white") +
  geom_text(aes(label = round(100 * detection)), size = 3) +
  scale_fill_gradient(low = "white", high = "#08306B", limits = c(0, 1), labels = scales::percent) +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic")) +
  labs(title = "Final clusters: marker detection (%)", x = NULL, y = "Cluster", fill = "Detected")
print(p_mk); save_fig(p_mk, "final_cluster_markers.png", 12, 6)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Cluster level
# ============================================================================

pm <- read.csv(file.path(ref_dir, "ref_cnt_pairwise_markers.csv"))
lm_cnt <- read.csv(file.path(ref_dir, "ref_cnt_logmeans.csv"), row.names = 1, check.names = FALSE)
norm_f <- counts_f %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(counts_f), 1)); dimnames(norm_f) <- dimnames(counts_f)
det_all <- Matrix::rowMeans(counts_f > 0)
gP <- intersect(intersect(unique(pm$human_symbol), names(det_all)[det_all >= params$min_detect]), rownames(lm_cnt))
cl_lm <- sapply(split(colnames(so_final), k_final), function(cc) log2(Matrix::rowMeans(norm_f[gP, cc, drop = FALSE]) + 1))
rP <- cor(zrow(cl_lm), zrow(as.matrix(lm_cnt[gP, c("CNT1", "CNTt", "CNT2")])), method = "spearman")
proj <- data.frame(cluster = rownames(rP), n = as.integer(table(k_final)[rownames(rP)]),
                   rho_CNT1 = rP[, "CNT1"], rho_CNTt = rP[, "CNTt"], rho_CNT2 = rP[, "CNT2"]) |>
  mutate(best = colnames(rP)[apply(rP, 1, which.max)],
         margin = apply(rP, 1, function(v) { s <- sort(v, decreasing = TRUE); s[1] - s[2] }),
         state = ifelse(margin >= params$assign_margin, best, "unassigned"),
         axis_CNT2_minus_CNT1 = rho_CNT2 - rho_CNT1,
         pct_atlas_CNT_PC = round(100 * as.numeric(tapply(so_final$SubclassLevel3 == "CNT-PC", k_final, mean)[cluster]), 1)) |>
  arrange(axis_CNT2_minus_CNT1)
utils::write.csv(proj, file.path(table_dir, "final_cluster_projection.csv"), row.names = FALSE)
datatable_compact(proj |> mutate(across(c(rho_CNT1, rho_CNTt, rho_CNT2, margin, axis_CNT2_minus_CNT1), ~ round(.x, 2))),
                  caption = paste0("Cluster-level projection (", length(gP), " genes), ordered CNT1-like to CNT2-like"), page_length = 20)

p_proj <- proj |> dplyr::select(cluster, rho_CNT1, rho_CNTt, rho_CNT2) |>
  pivot_longer(-cluster, names_to = "mouse", values_to = "rho") |>
  mutate(mouse = factor(sub("rho_", "", mouse), c("CNT1", "CNTt", "CNT2")), cluster = factor(cluster, rev(proj$cluster))) |>
  ggplot(aes(mouse, cluster, fill = rho)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  theme_classic(base_size = 12) +
  labs(title = "Final clusters vs mouse CNT states", x = "Mouse state", y = "Human cluster", fill = "rho")
print(p_proj); save_fig(p_proj, "final_cluster_projection.png", 8, 5)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Cell level: label transfer from mouse
# ============================================================================

orth <- read.csv(file.path(project_root, params$orthologs))
mref <- readRDS(params$mouse_full_rds)
mref <- subset(mref, cells = colnames(mref)[mref$Treatment == "VEH" & mref$final_annotations %in% c("CNT1", "CNTt", "CNT2")])
mcounts <- LayerData(mref[["RNA"]], layer = "counts")
mcounts <- mcounts[intersect(rownames(mcounts), orth$mouse_symbol), ]
rownames(mcounts) <- orth$human_symbol[match(rownames(mcounts), orth$mouse_symbol)]
shared <- intersect(rownames(mcounts), rownames(counts_f))
mso <- CreateSeuratObject(mcounts[shared, ], meta.data = data.frame(state = as.character(mref$final_annotations), row.names = colnames(mref)))
rm(mref); invisible(gc())
mso <- NormalizeData(mso, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
hso <- CreateSeuratObject(counts_f[shared, ], meta.data = so_final@meta.data)
hso <- NormalizeData(hso, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
features <- intersect(VariableFeatures(mso), VariableFeatures(hso))
anchors <- FindTransferAnchors(reference = mso, query = hso, features = features, reduction = "cca",
                               dims = 1:20, verbose = FALSE)
pred <- TransferData(anchorset = anchors, refdata = mso$state, weight.reduction = "cca", dims = 1:20, verbose = FALSE)
so_final$pred_state <- factor(pred$predicted.id, c("CNT1", "CNTt", "CNT2"))
so_final$pred_score <- pred$prediction.score.max
for (s in c("CNT1", "CNTt", "CNT2")) so_final[[paste0("score_", s)]] <- pred[[paste0("prediction.score.", s)]]
utils::write.csv(data.frame(cell = colnames(so_final), cluster = k_final, atlas = so_final$SubclassLevel3,
                            donor = so_final$donor_id, pred_state = so_final$pred_state, pred_score = so_final$pred_score,
                            so_final@meta.data[, paste0("score_", c("CNT1", "CNTt", "CNT2"))]),
                 file.path(table_dir, "final_nuclei_label_transfer.csv"), row.names = FALSE)

lt <- as.data.frame.matrix(table(cluster = k_final, predicted = so_final$pred_state))
lt <- data.frame(cluster = rownames(lt), lt, check.names = FALSE) |>
  mutate(n = CNT1 + CNTt + CNT2, across(c(CNT1, CNTt, CNT2), ~ round(100 * .x / n, 1)),
         median_max_score = round(as.numeric(tapply(so_final$pred_score, k_final, median)[cluster]), 2)) |>
  left_join(proj |> dplyr::select(cluster, state), by = "cluster") |>
  arrange(match(cluster, proj$cluster))
datatable_compact(lt, caption = sprintf("Label transfer per cluster (%% of nuclei; %d anchor features)", length(features)), page_length = 20)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Cell level: label transfer from mouse
# ============================================================================

df <- data.frame(Embeddings(so_final, "umap")[, 1:2], cluster = k_final, atlas = so_final$SubclassLevel3,
                 state = proj$state[match(k_final, proj$cluster)], pred = so_final$pred_state,
                 axis = so_final$score_CNT2 - so_final$score_CNT1, score_CNTt = so_final$score_CNTt)
colnames(df)[1:2] <- c("UMAP_1", "UMAP_2")
centf <- df |> group_by(cluster) |> summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
pa <- ggplot(df, aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = 0.15, alpha = 0.6) +
  scale_colour_manual(values = atlas_colors) + guides(colour = guide_legend(override.aes = list(size = 3))) + ut + labs(title = "Atlas label", colour = NULL)
pb <- ggplot(df, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = 0.15, alpha = 0.6) +
  geom_label(data = centf, aes(label = cluster), colour = "black", size = 3, label.size = 0, fill = "white", alpha = 0.8) +
  ut + theme(legend.position = "none") + labs(title = "Final clusters")
pc <- ggplot(df, aes(UMAP_1, UMAP_2, colour = state)) + geom_point(size = 0.15, alpha = 0.6) +
  scale_colour_manual(values = cnt_colors) + guides(colour = guide_legend(override.aes = list(size = 3))) + ut +
  labs(title = "Cluster-level mouse state", colour = NULL)
pd <- ggplot(df, aes(UMAP_1, UMAP_2, colour = pred)) + geom_point(size = 0.15, alpha = 0.6) +
  scale_colour_manual(values = cnt_colors) + guides(colour = guide_legend(override.aes = list(size = 3))) + ut +
  labs(title = "Cell-level label transfer", colour = NULL)
pe <- ggplot(df[order(abs(df$axis)), ], aes(UMAP_1, UMAP_2, colour = axis)) + geom_point(size = 0.15) +
  scale_colour_gradient2(low = cnt_colors[["CNT1"]], mid = "grey85", high = cnt_colors[["CNT2"]], midpoint = 0, limits = c(-1, 1)) +
  ut + labs(title = "Transfer score: CNT2 - CNT1", colour = NULL)
pf <- ggplot(df[order(df$score_CNTt), ], aes(UMAP_1, UMAP_2, colour = score_CNTt)) + geom_point(size = 0.15) +
  scale_colour_gradient(low = "grey88", high = cnt_colors[["CNTt"]], limits = c(0, 1)) +
  ut + labs(title = "Transfer score: CNTt", colour = NULL)
p_u <- (pa | pb | pc) / (pd | pe | pf)
print(p_u); save_fig(p_u, "final_projection_umaps.png", 16, 10)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Pairwise tests between assigned states
# ============================================================================

state_of <- setNames(proj$state[match(k_final, proj$cluster)], colnames(so_final))
mouse_lfc <- list(`CNT1 vs CNTt` = lm_cnt$CNT1 - lm_cnt$CNTt, `CNTt vs CNT2` = lm_cnt$CNTt - lm_cnt$CNT2,
                  `CNT1 vs CNT2` = lm_cnt$CNT1 - lm_cnt$CNT2)
mouse_lfc <- lapply(mouse_lfc, function(v) setNames(v, rownames(lm_cnt)))
lfc_h <- function(a, b) log2(Matrix::rowMeans(norm_f[, a, drop = FALSE]) + 1) - log2(Matrix::rowMeans(norm_f[, b, drop = FALSE]) + 1)
conc <- function(a, b, mc) {
  g <- intersect(intersect(pm$human_symbol[pm$contrast == mc], names(det_all)[det_all >= params$min_detect]), names(mouse_lfc[[mc]]))
  hl <- lfc_h(a, b); cor(hl[g], mouse_lfc[[mc]][g], method = "spearman")
}
pairs <- list(c("CNT1", "CNTt"), c("CNTt", "CNT2"), c("CNT1", "CNT2"))
present <- unique(state_of[state_of != "unassigned"])
tests <- Filter(function(p) all(p %in% present), pairs)
if (length(tests) == 0) {
  pw <- data.frame(note = "Fewer than two states were assigned, so no pairwise test is possible.")
} else {
  pw <- bind_rows(lapply(tests, function(p) {
    mc <- paste(p, collapse = " vs ")
    a <- names(state_of)[state_of == p[1]]; b <- names(state_of)[state_of == p[2]]
    tab <- table(so_final$donor_id, state_of)
    ds <- rownames(tab)[tab[, p[1]] >= params$min_donor_nuclei_test & tab[, p[2]] >= params$min_donor_nuclei_test]
    dr <- vapply(ds, function(d) { dc <- colnames(so_final)[so_final$donor_id == d]; conc(intersect(a, dc), intersect(b, dc), mc) }, numeric(1))
    data.frame(contrast = mc, nuclei_first = length(a), nuclei_second = length(b), pooled_rho = conc(a, b, mc),
               donors = length(ds), median_donor_rho = if (length(dr)) median(dr) else NA,
               positive_donors = sum(dr > 0))
  }))
}
utils::write.csv(pw, file.path(table_dir, "final_pairwise_tests.csv"), row.names = FALSE)
datatable_compact(pw |> mutate(across(where(is.double), ~ round(.x, 2))), caption = "Pairwise tests between assigned states", page_length = 5)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Distinct state or midpoint?
# ============================================================================

assigned <- names(state_of)[state_of %in% c("CNT1", "CNTt", "CNT2")]
if (length(unique(state_of[assigned])) < 3) {
  ss <- data.frame(note = "Not all three states were assigned, so this test is not possible.")
} else {
  hm <- sapply(split(assigned, state_of[assigned]), function(cc) log2(Matrix::rowMeans(norm_f[names(det_all)[det_all >= params$min_detect], cc, drop = FALSE]) + 1))
  okg <- rownames(hm)
  up <- function(contrast, first_up) pm$human_symbol[pm$contrast == contrast & (if (first_up) pm$avg_log2FC > 0 else pm$avg_log2FC < 0)]
  specific <- list(CNT1 = intersect(up("CNT1 vs CNTt", TRUE), up("CNT1 vs CNT2", TRUE)),
                   CNTt = intersect(up("CNT1 vs CNTt", FALSE), up("CNTt vs CNT2", TRUE)),
                   CNT2 = intersect(up("CNTt vs CNT2", FALSE), up("CNT1 vs CNT2", FALSE)))
  specific <- lapply(specific, function(g) intersect(unique(g), okg))
  top_in <- function(g, s) { o <- setdiff(c("CNT1", "CNTt", "CNT2"), s); mean(hm[g, s] > hm[g, o[1]] & hm[g, s] > hm[g, o[2]]) }
  set.seed(1)
  ss <- bind_rows(lapply(names(specific), function(s) {
    g <- specific[[s]]; null <- replicate(1000, top_in(sample(okg, length(g)), s))
    data.frame(state = s, specific_genes = length(g), highest_in_matching_human_group = top_in(g, s),
               all_genes_baseline = top_in(okg, s), random_sets_95th_pct = unname(quantile(null, 0.95)),
               empirical_p = (1 + sum(null >= top_in(g, s))) / 1001)
  }))
  cntt_genes <- data.frame(gene = specific$CNTt, round(hm[specific$CNTt, c("CNT1", "CNTt", "CNT2")], 2))
  utils::write.csv(cntt_genes, file.path(table_dir, "cntt_specific_genes_in_human.csv"), row.names = FALSE)
}
utils::write.csv(ss, file.path(table_dir, "state_specific_gene_test.csv"), row.names = FALSE)
datatable_compact(ss |> mutate(across(where(is.double), ~ round(.x, 3))), caption = "State-specific gene test", page_length = 5)
if (exists("cntt_genes")) datatable_compact(cntt_genes, caption = "Mouse CNTt-specific genes: human log2 mean expression by group", page_length = 15)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Reverse test: human group-specific genes in mouse
# ============================================================================

states3 <- c("CNT1", "CNTt", "CNT2")
if (length(unique(state_of[assigned])) < 3) {
  rev <- data.frame(note = "Not all three states were assigned, so the reverse test is not possible.")
} else {
  hs <- subset(so_final, cells = assigned)
  hs$state <- state_of[colnames(hs)]
  Idents(hs) <- hs$state
  human_specific <- lapply(setNames(states3, states3), function(s) {
    Reduce(intersect, lapply(setdiff(states3, s), function(o) {
      m <- FindMarkers(hs, ident.1 = s, ident.2 = o, only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.25,
                       test.use = "wilcox", max.cells.per.ident = 3000, random.seed = 1, verbose = FALSE)
      rownames(m)[m$p_val_adj < 0.05]
    }))
  })
  tabd <- table(hs$donor_id, hs$state)
  dons <- rownames(tabd)[apply(tabd[, states3, drop = FALSE] >= params$min_donor_nuclei_test, 1, all)]
  donor_consistent <- lapply(setNames(states3, states3), function(s) {
    g <- human_specific[[s]]; if (length(g) == 0 || length(dons) == 0) return(character(0))
    wins <- sapply(dons, function(d) {
      dm <- sapply(states3, function(t) { cc <- colnames(hs)[hs$donor_id == d & hs$state == t]
        log2(Matrix::rowMeans(norm_f[g, cc, drop = FALSE]) + 1) })
      if (is.null(dim(dm))) dm <- matrix(dm, nrow = 1, dimnames = list(g, states3))
      dm[, s] > apply(dm[, setdiff(states3, s), drop = FALSE], 1, max)
    })
    if (is.null(dim(wins))) wins <- matrix(wins, nrow = length(g), dimnames = list(g, dons))
    g[rowMeans(wins) >= 0.6]
  })
  mouse_expr <- rownames(lm_cnt)[apply(lm_cnt[, states3], 1, max) > 0.1]
  mouse_spec <- list(CNT1 = intersect(up("CNT1 vs CNTt", TRUE), up("CNT1 vs CNT2", TRUE)),
                     CNTt = intersect(up("CNT1 vs CNTt", FALSE), up("CNTt vs CNT2", TRUE)),
                     CNT2 = intersect(up("CNTt vs CNT2", FALSE), up("CNT1 vs CNT2", FALSE)))
  top_m <- function(g, s) { o <- setdiff(states3, s); mean(lm_cnt[g, s] > lm_cnt[g, o[1]] & lm_cnt[g, s] > lm_cnt[g, o[2]]) }
  run_rev <- function(sets, label) bind_rows(lapply(states3, function(s) {
    g <- intersect(sets[[s]], mouse_expr)
    if (length(g) < 3) return(data.frame(set = label, state = s, human_genes = length(sets[[s]]), testable_in_mouse = length(g)))
    set.seed(1); null <- replicate(1000, top_m(sample(mouse_expr, length(g)), s))
    data.frame(set = label, state = s, human_genes = length(sets[[s]]), testable_in_mouse = length(g),
               highest_in_matching_mouse_state = top_m(g, s), all_genes_baseline = top_m(mouse_expr, s),
               random_95th_pct = unname(quantile(null, 0.95)), empirical_p = (1 + sum(null >= top_m(g, s))) / 1001,
               significant_mouse_specific = mean(g %in% mouse_spec[[s]]), significant_baseline = mean(mouse_expr %in% mouse_spec[[s]]))
  }))
  rev <- bind_rows(run_rev(human_specific, "pooled"), run_rev(donor_consistent, "donor-consistent"))
  rev_genes <- bind_rows(lapply(states3, function(s) if (length(human_specific[[s]])) data.frame(state = s, gene = human_specific[[s]],
                                                                donor_consistent = human_specific[[s]] %in% donor_consistent[[s]]))) |>
    left_join(data.frame(gene = rownames(lm_cnt), mouse_CNT1 = lm_cnt$CNT1, mouse_CNTt = lm_cnt$CNTt, mouse_CNT2 = lm_cnt$CNT2), by = "gene")
  utils::write.csv(rev_genes, file.path(table_dir, "reverse_state_test_genes.csv"), row.names = FALSE)
}
utils::write.csv(rev, file.path(table_dir, "reverse_state_test.csv"), row.names = FALSE)
datatable_compact(rev |> mutate(across(where(is.double), ~ round(.x, 3))), caption = "Reverse test", page_length = 6)

# ============================================================================
# Human CNT and CNT-PC re-analysis: Reverse test: human group-specific genes in mouse
# ============================================================================

if (exists("rev_genes")) {
  datatable_compact(rev_genes |> filter(state == "CNTt") |> mutate(across(where(is.double), ~ round(.x, 2))),
                    caption = "Genes specific to the human CNTt-like group, with mouse expression (log2 mean CP10K + 1)", page_length = 25)
}

# ============================================================================
# Human CNT and CNT-PC re-analysis: Summary
# ============================================================================

n_state <- table(factor(proj$state, c("CNT1", "CNTt", "CNT2", "unassigned")))
cells_state <- tapply(proj$n, factor(proj$state, c("CNT1", "CNTt", "CNT2", "unassigned")), sum)
cells_state[is.na(cells_state)] <- 0
