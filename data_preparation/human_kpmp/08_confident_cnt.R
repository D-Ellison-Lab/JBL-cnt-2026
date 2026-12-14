# Step 8. Human confident CNT (12,559 nuclei): clean-up, UMAP, cluster-level state, programs
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Writes per_nucleus_scores.csv (UMAP and labels) used by Fig. 5 and Supplemental Figs. 17-21.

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
  mouse_cnt_rds = "data/CALB1_INTACT_VEH_CNT_only_cNMF.rds",
  orthologs = "data/orthologs/mouse_human_one2one_ensembl_jun2026.csv",
  previous_final_csv = "results/human_atlas_CNT/reanalysis/tables/final_nuclei_label_transfer.csv",
  stability_table = "results/human_atlas_CNT/resolution_stability/tables/stability_by_resolution.csv",
  program_k = 5,
  program_map = c(P2 = "CNT1-like program", P1 = "CNTt-like program", P3 = "CNT2-like program", P4 = "Ambient proximal-tubule program", P5 = "Immune program"),
  resolution = 0.4,
  n_hvg = 2000,
  n_pcs_computed = 30,
  dims = 20,
  rpca_k_weight = 50,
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
  n_module_genes = 100,
  n_stability_reps = 20,
  stability_fraction = 0.8
)

# ============================================================================
# Confident CNT: Setup
# ============================================================================

options(stringsAsFactors = FALSE)
project_root <- params$project_root
knitr::opts_knit$set(root.dir = project_root)
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.align = "center", dpi = 160, out.width = "100%")
set.seed(20261110)
out_dir <- file.path(project_root, "results", "human_atlas_CNT", "confident_cnt_figures")
figure_dir <- file.path(out_dir, "figures"); table_dir <- file.path(out_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE); dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
ref_dir <- file.path(project_root, params$reference_dir)

atlas_colors <- c(CNT = "#009E73", `CNT-PC` = "#E6AB02")
mouse_colors <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00")
human_state_colors <- c(CNT1 = "#0072B2", `CNT1/CNT2 intermediate` = "#8E6BBF", CNT2 = "#D55E00", unassigned = "grey70")
prog_colors <- c(`CNT1-like program` = "#0072B2", `CNTt-like program` = "#009E73", `CNT2-like program` = "#D55E00")
datatable_compact <- function(x, caption = NULL, page_length = 10) {
  DT::datatable(x, rownames = FALSE, caption = caption,
                options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE, dom = "tip"))
}
zrow <- function(x) { z <- t(scale(t(x))); z[!is.finite(z)] <- 0; z }
save_fig <- function(p, name, w, h) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", useDingbats = FALSE)
}
umap_theme <- theme_classic(base_size = 12) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        panel.border = element_rect(colour = "grey80", fill = NA), plot.title = element_text(face = "bold"))
fmt <- function(x) format(x, big.mark = ",")

# ============================================================================
# Confident CNT: Removal rules (set in advance)
# ============================================================================

X <- Matrix::readMM(file.path(params$human_dir, "healthy_distal_counts.mtx")); X <- as(X, "CsparseMatrix")
genes <- readLines(file.path(params$human_dir, "healthy_distal_genes.tsv"))
obs <- read.csv(file.path(params$human_dir, "healthy_distal_obs.csv"), check.names = FALSE)
keep <- !duplicated(genes); X <- X[keep, ]; rownames(X) <- genes[keep]; colnames(X) <- obs$cell; rownames(obs) <- obs$cell
start_cells <- obs$cell[obs$SubclassLevel3 %in% c("CNT", "CNT-PC")]
obs <- obs[start_cells, ]; X <- X[, start_cells]

layer_key <- function(meta) {
  n <- table(meta$donor_id)
  ifelse(n[meta$donor_id] >= params$min_donor_nuclei_own_layer, as.character(meta$donor_id),
         paste0("pooled_small_donors_", gsub("[^A-Za-z0-9]", "", meta$assay)))
}
cluster_cells <- function(cells) {
  so <- CreateSeuratObject(X[, cells], meta.data = obs[cells, ])
  so$layer <- layer_key(so@meta.data)
  so[["RNA"]] <- split(so[["RNA"]], f = so$layer)
  so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = params$n_hvg, verbose = FALSE) |>
    ScaleData(verbose = FALSE) |> RunPCA(npcs = params$n_pcs_computed, verbose = FALSE)
  so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated",
                        k.weight = params$rpca_k_weight, verbose = FALSE)
  so <- FindNeighbors(so, reduction = "integrated", dims = 1:params$dims, verbose = FALSE)
  so <- FindClusters(so, resolution = params$resolution, random.seed = 1, verbose = FALSE)
  so <- RunUMAP(so, reduction = "integrated", dims = 1:params$dims, seed.use = 1, verbose = FALSE)
  JoinLayers(so)
}
other_genes <- intersect(c("LRP2", "UMOD", "PTPRC", "PECAM1"), rownames(X))
pop_other_det <- Matrix::rowMeans(X[other_genes, start_cells, drop = FALSE] > 0)
rule_markers <- c("SLC12A3", "SLC8A1", "FOXI1", "ATP6V1G3", "LRP2", "UMOD", "PTPRC", "PECAM1")
evaluate_clusters <- function(so) {
  k <- as.character(so$seurat_clusters)
  counts <- LayerData(so, layer = "counts")
  detc <- sapply(split(colnames(so), k), function(cc) Matrix::rowMeans(counts[intersect(rule_markers, rownames(counts)), cc, drop = FALSE] > 0))
  pop_median <- median(so$nCount_RNA)
  ev <- data.frame(cluster = colnames(detc), n = as.integer(table(k)[colnames(detc)])) |>
    mutate(pct_atlas_CNT_PC = round(100 * as.numeric(tapply(so$SubclassLevel3 == "CNT-PC", k, mean)[cluster]), 1),
           donors = as.integer(tapply(so$donor_id, k, function(x) length(unique(x)))[cluster]),
           top_donor_share = round(as.numeric(tapply(so$donor_id, k, function(x) max(table(x)) / length(x))[cluster]), 2),
           medulla_papilla_share = round(as.numeric(tapply(so$region %in% c("Medulla", "Papilla"), k, mean)[cluster]), 2),
           median_UMIs = as.numeric(tapply(so$nCount_RNA, k, median)[cluster]),
           SLC12A3 = detc["SLC12A3", cluster], SLC8A1 = detc["SLC8A1", cluster],
           IC_max = pmax(detc["FOXI1", cluster], detc["ATP6V1G3", cluster]),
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
  ev
}

# ============================================================================
# Confident CNT: Round 1: re-cluster all CNT + CNT-PC
# ============================================================================

so1 <- cluster_cells(start_cells)
ev1 <- evaluate_clusters(so1)
removed1 <- ev1 |> filter(decision == "remove")
removed_cells1 <- colnames(so1)[as.character(so1$seurat_clusters) %in% removed1$cluster]
kept_cells1 <- setdiff(colnames(so1), removed_cells1)
show_rm <- function(ev) ev |> dplyr::select(cluster, n, pct_atlas_CNT_PC, donors, top_donor_share, medulla_papilla_share,
                                            median_UMIs, SLC12A3, SLC8A1, decision, removal_reason) |>
  mutate(across(c(top_donor_share, medulla_papilla_share, SLC12A3, SLC8A1), ~ round(100 * .x)))
datatable_compact(show_rm(ev1), "Round 1 sub-clusters (shares and detections in %)", 20)

# ============================================================================
# Confident CNT: Round 2: re-cluster the kept nuclei
# ============================================================================

so2 <- cluster_cells(kept_cells1)
ev2 <- evaluate_clusters(so2)
removed2 <- ev2 |> filter(decision == "remove")
removed_cells2 <- colnames(so2)[as.character(so2$seurat_clusters) %in% removed2$cluster]
final_cells <- setdiff(colnames(so2), removed_cells2)
so_final <- subset(so2, cells = final_cells)
k_final <- as.character(so_final$seurat_clusters)
datatable_compact(show_rm(ev2), "Round 2 sub-clusters (shares and detections in %). These are the final clusters.", 20)

# ============================================================================
# Confident CNT: What was removed, and why
# ============================================================================

log_df <- bind_rows(removed1 |> mutate(round = 1), removed2 |> mutate(round = 2)) |>
  dplyr::select(round, cluster, n, pct_atlas_CNT_PC, donors, removal_reason)
summary_log <- data.frame(
  step = c("Start: healthy CNT + CNT-PC", "Removed in round 1", "Removed in round 2", "Final confident CNT"),
  nuclei = c(length(start_cells), length(removed_cells1), length(removed_cells2), length(final_cells)),
  atlas_CNT = sapply(list(start_cells, removed_cells1, removed_cells2, final_cells), function(cc) sum(obs[cc, "SubclassLevel3"] == "CNT")),
  atlas_CNT_PC = sapply(list(start_cells, removed_cells1, removed_cells2, final_cells), function(cc) sum(obs[cc, "SubclassLevel3"] == "CNT-PC")))
write.csv(log_df, file.path(table_dir, "removal_log.csv"), row.names = FALSE)
write.csv(summary_log, file.path(table_dir, "removal_summary.csv"), row.names = FALSE)
datatable_compact(summary_log, "Nuclei at each step, by atlas label", 5)
datatable_compact(log_df, "Every removed sub-cluster and the rule(s) it met", 20)

# reproducibility check against the step 4 re-analysis
prev <- read.csv(file.path(project_root, params$previous_final_csv))
same_cells <- setequal(prev$cell, final_cells)
same_clusters <- same_cells && all(as.character(prev$cluster) == k_final[match(prev$cell, colnames(so_final))])

# ============================================================================
# Confident CNT: 2. The four UMAPs
# ============================================================================

emb <- Embeddings(so_final, "umap")[, 1:2]; colnames(emb) <- c("UMAP_1", "UMAP_2")
df <- data.frame(emb, cell = colnames(so_final), cluster = k_final, atlas = so_final$SubclassLevel3,
                 donor = so_final$donor_id, nCount = so_final$nCount_RNA, nFeature = so_final$nFeature_RNA)
centers <- df |> group_by(cluster) |> summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
pt <- 0.25

# ============================================================================
# Confident CNT: 2.1 Atlas label
# ============================================================================

p_atlas <- ggplot(df[sample(nrow(df)), ], aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = pt, alpha = 0.7) +
  scale_colour_manual(values = atlas_colors) + guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  umap_theme + labs(title = "Atlas label", colour = NULL)
save_fig(p_atlas, "umap_1_atlas_label", 7.5, 6); p_atlas

# ============================================================================
# Confident CNT: 2.1 Atlas label
# ============================================================================

n_cnt <- sum(df$atlas == "CNT"); n_cntpc <- sum(df$atlas == "CNT-PC")

# ============================================================================
# Confident CNT: 2.2 Final clusters
# ============================================================================

p_clusters <- ggplot(df, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = pt, alpha = 0.7) +
  geom_label(data = centers, aes(label = cluster), colour = "black", size = 3.6, label.size = 0, fill = "white", alpha = 0.85) +
  umap_theme + theme(legend.position = "none") + labs(title = "Final clusters")
save_fig(p_clusters, "umap_2_final_clusters", 7.5, 6); p_clusters
cl_tab <- df |> group_by(cluster) |> summarise(nuclei = n(), donors = n_distinct(donor), `% atlas CNT-PC` = round(100 * mean(atlas == "CNT-PC"), 1),
                                               `median UMIs` = median(nCount), .groups = "drop")
datatable_compact(cl_tab, "Final clusters", 10)

# ============================================================================
# Confident CNT: 2.3 Cluster-level mouse state
# ============================================================================

pm <- read.csv(file.path(ref_dir, "ref_cnt_pairwise_markers.csv"))
lm_cnt <- read.csv(file.path(ref_dir, "ref_cnt_logmeans.csv"), row.names = 1, check.names = FALSE)
counts_f <- LayerData(so_final, layer = "counts")
norm_f <- counts_f %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(counts_f), 1)); dimnames(norm_f) <- dimnames(counts_f)
det_all <- Matrix::rowMeans(counts_f > 0)
gP <- intersect(intersect(unique(pm$human_symbol), names(det_all)[det_all >= params$min_detect]), rownames(lm_cnt))
cl_lm <- sapply(split(colnames(so_final), k_final), function(cc) log2(Matrix::rowMeans(norm_f[gP, cc, drop = FALSE]) + 1))
rP <- cor(zrow(cl_lm), zrow(as.matrix(lm_cnt[gP, c("CNT1", "CNTt", "CNT2")])), method = "spearman")
proj <- data.frame(cluster = rownames(rP), n = as.integer(table(k_final)[rownames(rP)]),
                   rho_CNT1 = rP[, "CNT1"], rho_CNTt = rP[, "CNTt"], rho_CNT2 = rP[, "CNT2"]) |>
  mutate(best = colnames(rP)[apply(rP, 1, which.max)],
         margin = apply(rP, 1, function(v) { s <- sort(v, decreasing = TRUE); s[1] - s[2] }),
         winner_rule = ifelse(margin >= params$assign_margin, best, "unassigned"),
         axis_rho = rho_CNT2 - rho_CNT1) |>
  arrange(axis_rho)
# Label used here: the winner-rule "CNTt" is shown as the CNT1/CNT2 intermediate
proj$label <- recode(proj$winner_rule, CNTt = "CNT1/CNT2 intermediate")
write.csv(proj, file.path(table_dir, "cluster_level_projection.csv"), row.names = FALSE)
df$state <- factor(proj$label[match(df$cluster, proj$cluster)], names(human_state_colors))
cluster_order <- proj$cluster
datatable_compact(proj |> mutate(across(c(rho_CNT1, rho_CNTt, rho_CNT2, margin, axis_rho), ~ round(.x, 3))) |>
                    dplyr::select(cluster, n, rho_CNT1, rho_CNTt, rho_CNT2, best, margin, winner_rule, label),
                  sprintf("Cluster-level match to mouse states (%d genes), ordered from most CNT1-like to most CNT2-like", length(gP)), 10)

# ============================================================================
# Confident CNT: 2.3 Cluster-level mouse state
# ============================================================================

p_state <- ggplot(df[sample(nrow(df)), ], aes(UMAP_1, UMAP_2, colour = state)) + geom_point(size = pt, alpha = 0.7) +
  scale_colour_manual(values = human_state_colors, drop = TRUE) +
  guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  umap_theme + labs(title = "Cluster-level mouse state", colour = NULL)
save_fig(p_state, "umap_3_cluster_level_state", 7.5, 6); p_state
c0 <- proj[proj$winner_rule == "CNTt", ]

# ============================================================================
# Confident CNT: 2.4 Label-transfer score: CNT2 − CNT1
# ============================================================================

orth <- read.csv(file.path(project_root, params$orthologs))
mref <- readRDS(params$mouse_full_rds)
mref <- subset(mref, cells = colnames(mref)[mref$Treatment == "VEH" & mref$final_annotations %in% c("CNT1", "CNTt", "CNT2")])
mcounts <- LayerData(mref[["RNA"]], layer = "counts")
mcounts <- mcounts[intersect(rownames(mcounts), orth$mouse_symbol), ]
rownames(mcounts) <- orth$human_symbol[match(rownames(mcounts), orth$mouse_symbol)]
shared <- intersect(rownames(mcounts), rownames(counts_f))
mso <- CreateSeuratObject(mcounts[shared, ], meta.data = data.frame(state = as.character(mref$final_annotations), row.names = colnames(mref)))
rm(mref, mcounts); invisible(gc())
mso <- NormalizeData(mso, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
hso <- CreateSeuratObject(counts_f[shared, ], meta.data = so_final@meta.data)
hso <- NormalizeData(hso, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
features <- intersect(VariableFeatures(mso), VariableFeatures(hso))
anchors <- FindTransferAnchors(reference = mso, query = hso, features = features, reduction = "cca", dims = 1:20, verbose = FALSE)
pred <- TransferData(anchorset = anchors, refdata = mso$state, weight.reduction = "cca", dims = 1:20, verbose = FALSE)
rm(mso, hso, anchors); invisible(gc())
df$lt_CNT1 <- pred[df$cell, "prediction.score.CNT1"]; df$lt_CNTt <- pred[df$cell, "prediction.score.CNTt"]
df$lt_CNT2 <- pred[df$cell, "prediction.score.CNT2"]; df$lt_axis <- df$lt_CNT2 - df$lt_CNT1
df$lt_pred <- pred[df$cell, "predicted.id"]

# ============================================================================
# Confident CNT: 2.4 Label-transfer score: CNT2 − CNT1
# ============================================================================

axis_scale <- scale_colour_gradient2(low = mouse_colors[["CNT1"]], mid = "grey85", high = mouse_colors[["CNT2"]], midpoint = 0,
                                     limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("-1 (CNT1)", "0", "+1 (CNT2)"))
p_transfer <- ggplot(df[order(abs(df$lt_axis)), ], aes(UMAP_1, UMAP_2, colour = lt_axis)) + geom_point(size = pt) +
  axis_scale + umap_theme + labs(title = "Transfer score: CNT2 \u2212 CNT1", colour = NULL)
save_fig(p_transfer, "umap_4_transfer_cnt2_minus_cnt1", 7.5, 6); p_transfer

# ============================================================================
# Confident CNT: 2.5 Marker genes: CALB1, SCNN1G, AQP2, TRPV5, HSD11B2
# ============================================================================

feat_genes <- c("CALB1", "SCNN1G", "AQP2", "TRPV5", "HSD11B2")
feat_genes <- feat_genes[feat_genes %in% rownames(so_final)]
ex <- LayerData(so_final, layer = "data")[feat_genes, df$cell, drop = FALSE]
feature_panel <- function(g) {
  d <- data.frame(df[, c("UMAP_1", "UMAP_2")], expr = as.numeric(ex[g, ]))
  cap <- max(quantile(d$expr[d$expr > 0], 0.99), 0.1)   # cap at the 99th percentile of expressing nuclei
  ggplot(d[order(d$expr), ], aes(UMAP_1, UMAP_2, colour = pmin(expr, cap))) + geom_point(size = pt) +
    scale_colour_gradient(low = "grey88", high = "#7A0177", limits = c(0, cap), name = "log-norm\nexpression") +
    umap_theme + labs(title = g)
}
feat_plots <- lapply(feat_genes, feature_panel)
for (i in seq_along(feat_genes)) save_fig(feat_plots[[i]], paste0("feature_", feat_genes[i]), 6.5, 5.5)
p_feat <- wrap_plots(feat_plots, ncol = 3) + plot_annotation(title = "Marker genes on the confident-CNT UMAP")
save_fig(p_feat, "feature_plots_markers", 16, 9.5); p_feat
det_feat <- sapply(split(df$cell, factor(df$cluster, cluster_order)), function(cc) round(100 * Matrix::rowMeans(ex[, cc, drop = FALSE] > 0), 1))
det_feat <- data.frame(gene = feat_genes, if (is.matrix(det_feat)) det_feat else t(det_feat), check.names = FALSE)
colnames(det_feat)[-1] <- paste0("cluster ", cluster_order, " (", proj$label[match(cluster_order, proj$cluster)], ")")
write.csv(det_feat, file.path(table_dir, "marker_detection_by_cluster.csv"), row.names = FALSE)
datatable_compact(det_feat, "% of nuclei with ≥ 1 count, by cluster (ordered CNT1 → CNT2)", 10)

# ============================================================================
# Confident CNT: 2.5 Marker genes: CALB1, SCNN1G, AQP2, TRPV5, HSD11B2
# ============================================================================

dtop <- function(g) { v <- unlist(det_feat[det_feat$gene == g, -1]); names(v) <- cluster_order; v }
feat_line <- function(g) { v <- dtop(g); sprintf("*%s*: highest in cluster %s (%.0f%%), lowest in cluster %s (%.0f%%)",
                                                  g, names(which.max(v)), max(v), names(which.min(v)), min(v)) }

# ============================================================================
# Confident CNT: 2.6 Figure: 2 × 2 panel for publication
# ============================================================================

pub <- function(p) p + theme(plot.title = element_text(size = 12.5, face = "bold"), legend.text = element_text(size = 10),
                             legend.key.size = unit(0.45, "cm"))
fig1 <- (pub(p_atlas) | pub(p_clusters)) / (pub(p_state) | pub(p_transfer)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 15))
save_fig(fig1, "Figure_human_confident_CNT_2x2", 11, 9.6); fig1

# ============================================================================
# Confident CNT: 3. How stable is this clustering?
# ============================================================================

emb_int <- Embeddings(so2, "integrated")[, 1:params$dims]
full_k <- setNames(as.character(so2$seurat_clusters), colnames(so2))
ari <- function(x, y) {
  tab <- table(x, y); c2 <- function(n) n * (n - 1) / 2
  a <- sum(c2(rowSums(tab))); b <- sum(c2(colSums(tab))); e <- a * b / c2(sum(tab))
  if (((a + b) / 2 - e) == 0) return(1); (sum(c2(tab)) - e) / ((a + b) / 2 - e)
}
cluster_on <- function(cells, res) {
  g <- FindNeighbors(emb_int[cells, ], k.param = 20, compute.SNN = TRUE, verbose = FALSE)$snn
  setNames(as.character(FindClusters(g, resolution = res, random.seed = 1, verbose = FALSE)[[1]]), cells)
}
c0_id <- c0$cluster
set.seed(7)
stab <- bind_rows(lapply(seq_len(params$n_stability_reps), function(i) {
  cells <- sample(rownames(emb_int), round(params$stability_fraction * nrow(emb_int)))
  sub <- cluster_on(cells, params$resolution)
  fc <- intersect(cells, final_cells)
  a <- full_k[fc] == c0_id
  jac <- max(sapply(unique(sub[fc]), function(s) { b <- sub[fc] == s; sum(a & b) / sum(a | b) }))
  data.frame(rep = i, ARI = ari(full_k[fc], sub[fc]), n_clusters = length(unique(sub)), jaccard_intermediate = jac)
}))
write.csv(stab, file.path(table_dir, "stability_subsampling.csv"), row.names = FALSE)
k01 <- cluster_on(rownames(emb_int), 0.1)
fate <- data.frame(r04 = full_k[final_cells], r01 = k01[final_cells]) |> count(r04, r01, name = "Freq") |>
  group_by(r04) |> mutate(pct = round(100 * Freq / sum(Freq), 1)) |> ungroup()
c0_fate <- fate |> filter(r04 == c0_id) |> arrange(desc(pct))
c0_fate[["res 0.1 cluster"]] <- c0_fate$r01
# what else is in the res-0.1 cluster that receives most of the intermediate cluster
partners <- fate |> filter(r01 == c0_fate$r01[1], r04 != c0_id) |> arrange(desc(Freq))
fate <- fate |> rename(`res 0.4 cluster` = r04, `res 0.1 cluster` = r01)
stab_ref <- read.csv(file.path(project_root, params$stability_table))
datatable_compact(stab |> mutate(across(c(ARI, jaccard_intermediate), ~ round(.x, 3))),
                  sprintf("%d subsamples of %d%% of nuclei, re-clustered at resolution %s", params$n_stability_reps, 100 * params$stability_fraction, params$resolution), 10)
datatable_compact(fate |> tidyr::pivot_wider(id_cols = `res 0.4 cluster`, names_from = `res 0.1 cluster`, values_from = pct, values_fill = 0),
                  "Where each resolution-0.4 cluster goes at resolution 0.1 (% of its nuclei)", 10)

# ============================================================================
# Confident CNT: 4.1 Gene level: CNT1 and CNT2 gene modules
# ============================================================================

up12 <- pm |> filter(contrast == "CNT1 vs CNT2", p_val_adj < 0.05, !is.na(human_symbol), human_symbol %in% names(det_all)[det_all >= params$min_detect])
cnt1_genes <- up12 |> filter(avg_log2FC > 0) |> arrange(desc(avg_log2FC)) |> slice_head(n = params$n_module_genes) |> pull(human_symbol) |> unique()
cnt2_genes <- up12 |> filter(avg_log2FC < 0) |> arrange(avg_log2FC) |> slice_head(n = params$n_module_genes) |> pull(human_symbol) |> unique()
set.seed(11)
so_final <- AddModuleScore(so_final, features = list(cnt1_genes, cnt2_genes), name = "mod", seed = 11)
df$mod_CNT1 <- so_final$mod1[df$cell]; df$mod_CNT2 <- so_final$mod2[df$cell]
df$gene_axis <- df$mod_CNT2 - df$mod_CNT1
write.csv(data.frame(module = rep(c("CNT1 (mouse CNT1 > CNT2)", "CNT2 (mouse CNT2 > CNT1)"), c(length(cnt1_genes), length(cnt2_genes))),
                     gene = c(cnt1_genes, cnt2_genes)), file.path(table_dir, "module_genes.csv"), row.names = FALSE)
df$cluster_o <- factor(df$cluster, cluster_order)

# ============================================================================
# Confident CNT: 4.1 Gene level: CNT1 and CNT2 gene modules
# ============================================================================

mlong <- df |> dplyr::select(cluster_o, state, mod_CNT1, mod_CNT2) |>
  pivot_longer(c(mod_CNT1, mod_CNT2), names_to = "module", values_to = "score") |>
  mutate(module = recode(module, mod_CNT1 = "CNT1 gene module", mod_CNT2 = "CNT2 gene module"))
pa <- ggplot(mlong, aes(cluster_o, score, fill = state)) + geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", linewidth = 0.3) +
  scale_fill_manual(values = human_state_colors) + facet_wrap(~module, scales = "free_y") +
  theme_classic(base_size = 12) + labs(x = "Cluster (ordered CNT1 → CNT2)", y = "Module score", fill = NULL)
set.seed(3)
pb <- ggplot(df[sample(nrow(df)), ], aes(mod_CNT1, mod_CNT2, colour = state)) + geom_point(size = 0.35, alpha = 0.45) +
  stat_density_2d(data = subset(df, cluster == c0_id), colour = "black", linewidth = 0.4, bins = 6) +
  scale_colour_manual(values = human_state_colors) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_classic(base_size = 12) + labs(x = "CNT1 gene module", y = "CNT2 gene module", colour = NULL,
                                       subtitle = sprintf("Black contours: cluster %s", c0_id))
p_mod <- pa + pb + plot_layout(widths = c(1.5, 1)); save_fig(p_mod, "intermediate_gene_modules", 13, 5); p_mod

# ============================================================================
# Confident CNT: 4.1 Gene level: CNT1 and CNT2 gene modules
# ============================================================================

top_show <- c(head(cnt1_genes, 25), head(cnt2_genes, 25))
hm <- sapply(split(colnames(so_final), k_final), function(cc) Matrix::rowMeans(log1p(norm_f[top_show, cc, drop = FALSE])))
hmz <- zrow(hm)[, cluster_order]
hml <- as.data.frame(as.table(hmz)) |> setNames(c("gene", "cluster", "z")) |>
  mutate(gene = factor(gene, rev(top_show)), module = ifelse(gene %in% head(cnt1_genes, 25), "CNT1 module", "CNT2 module"))
p_hm <- ggplot(hml, aes(cluster, gene, fill = z)) + geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-2.5, 2.5), oob = scales::squish) +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") + theme_classic(base_size = 10) +
  theme(axis.text.y = element_text(face = "italic", size = 7.5)) +
  labs(x = "Cluster (ordered CNT1 → CNT2)", y = NULL, fill = "z (row)", title = "Top 25 genes per module, mean expression per cluster")
save_fig(p_hm, "intermediate_graded_heatmap", 9, 9); p_hm

# ============================================================================
# Confident CNT: 4.1 Gene level: CNT1 and CNT2 gene modules
# ============================================================================

ms <- df |> group_by(cluster) |> summarise(n = n(), CNT1_mod = median(mod_CNT1), CNT2_mod = median(mod_CNT2), .groups = "drop")
ms <- ms[match(cluster_order, ms$cluster), ]
# pre-set rule: the "main arc" = clusters with >= 1,000 nuclei, in cluster-level (CNT1 -> CNT2) order
big <- ms$cluster[ms$n >= 1000]; small <- setdiff(ms$cluster, big)
msb <- ms[ms$cluster %in% big, ]
mono1 <- all(diff(msb$CNT1_mod) <= 0); mono2 <- all(diff(msb$CNT2_mod) >= 0)
c2_side <- msb$cluster[1]; cnt2_side <- msb$cluster[-(1:which(msb$cluster == c0_id))]
c0_between_mod <- with(ms, CNT1_mod[cluster == c0_id] < CNT1_mod[cluster == c2_side] &
                             CNT1_mod[cluster == c0_id] > max(CNT1_mod[cluster %in% cnt2_side]) &
                             CNT2_mod[cluster == c0_id] > CNT2_mod[cluster == c2_side] &
                             CNT2_mod[cluster == c0_id] < min(CNT2_mod[cluster %in% cnt2_side]))
fmt_ms <- function(col) paste(sprintf("%s: %.2f", ms$cluster, ms[[col]]), collapse = "; ")

# ============================================================================
# Confident CNT: 4.2 Program level: single nuclei use both programs
# ============================================================================

K <- params$program_k
pmap <- params$program_map
hu <- read.csv(file.path(project_root, sprintf("cnmf/full_genes/results/human_projection_k%d_analysis/human_usage_per_nucleus.csv", K)),
               row.names = 1, check.names = FALSE)
df$prog_CNT1 <- hu[df$cell, "CNT1_prog"]; df$prog_CNTt <- hu[df$cell, "CNTt_prog"]; df$prog_CNT2 <- hu[df$cell, "CNT2_prog"]
df$prog_axis <- df$prog_CNT2 - df$prog_CNT1
mu <- read.csv(file.path(project_root, sprintf("cnmf/full_genes/results/human_projection_k%d_analysis/mouse_calibration_usage_per_cell.csv", K)),
               row.names = 1, check.names = FALSE)
both <- function(a, b) 100 * mean(a >= 0.25 & b >= 0.25)
co <- bind_rows(
  df |> group_by(group = paste("human cluster", cluster), label = as.character(state)) |>
    summarise(n = n(), `% using both CNT1-like and CNT2-like (each >= 0.25)` = both(prog_CNT1, prog_CNT2),
              `mean CNT1-like` = mean(prog_CNT1), `mean CNTt-like` = mean(prog_CNTt), `mean CNT2-like` = mean(prog_CNT2), .groups = "drop") |>
    arrange(match(sub("human cluster ", "", group), cluster_order)),
  mu |> group_by(group = paste("mouse", state), label = state) |>
    summarise(n = n(), `% using both CNT1-like and CNT2-like (each >= 0.25)` = both(CNT1_prog, CNT2_prog),
              `mean CNT1-like` = mean(CNT1_prog), `mean CNTt-like` = mean(CNTt_prog), `mean CNT2-like` = mean(CNT2_prog), .groups = "drop"))
write.csv(co, file.path(table_dir, "program_co_usage.csv"), row.names = FALSE)
datatable_compact(co |> mutate(across(c(starts_with("%"), starts_with("mean")), ~ round(.x, 2))), "Program usage per nucleus (renormalized over the three CNT programs)", 15)

# ============================================================================
# Confident CNT: 4.2 Program level: single nuclei use both programs
# ============================================================================

set.seed(4)
sc <- bind_rows(mu |> transmute(prog_CNT1 = CNT1_prog, prog_CNT2 = CNT2_prog, group = state, panel = "Mouse VEH CNT"),
                df |> transmute(prog_CNT1, prog_CNT2, group = as.character(state), panel = "Human confident CNT")) |>
  mutate(panel = factor(panel, c("Mouse VEH CNT", "Human confident CNT")))
p_co <- ggplot(sc[sample(nrow(sc)), ], aes(prog_CNT1, prog_CNT2, colour = group)) + geom_point(size = 0.35, alpha = 0.4) +
  annotate("rect", xmin = 0.25, xmax = 1, ymin = 0.25, ymax = 1, fill = NA, colour = "black", linetype = 2) +
  scale_colour_manual(values = c(mouse_colors, human_state_colors[c("CNT1/CNT2 intermediate", "unassigned")])) + facet_wrap(~panel) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) + theme_bw(base_size = 12) +
  labs(x = "CNT1-like program usage", y = "CNT2-like program usage", colour = NULL,
       subtitle = "Dashed box: nucleus uses both programs at >= 0.25")
save_fig(p_co, "intermediate_program_co_usage", 12, 5); p_co
c0_both <- co$`% using both CNT1-like and CNT2-like (each >= 0.25)`[co$group == paste("human cluster", c0_id)]
mouse_both <- co$`% using both CNT1-like and CNT2-like (each >= 0.25)`[grepl("^mouse", co$group)]

# ============================================================================
# Confident CNT: 4.3 Not a mix of two populations, and not doublets
# ============================================================================

cA <- cluster_order[1]  # most CNT1-like cluster
cB_candidates <- proj$cluster[proj$label == "CNT2"]
cB <- cB_candidates[1]  # CNT2 cluster nearest the middle (first in CNT1->CNT2 order)
mix_test <- function(v, label, a = cA, b = cB, nsim = 1000) {
  v0 <- v[df$cluster == c0_id]; vA <- v[df$cluster == a]; vB <- v[df$cluster == b]
  p <- min(max((mean(v0) - mean(vB)) / (mean(vA) - mean(vB)), 0), 1)
  sims <- replicate(nsim, { fromA <- runif(length(v0)) < p
    sd(c(sample(vA, sum(fromA), TRUE), sample(vB, sum(!fromA), TRUE))) })
  data.frame(measure = label, `mix of clusters` = paste(a, "+", b), `share from CNT1 side` = round(p, 2),
             `observed SD` = round(sd(v0), 3), `mixture SD, median` = round(median(sims), 3),
             `mixture SD, 2.5%` = round(quantile(sims, 0.025), 3),
             `p (mixture SD <= observed)` = mean(sims <= sd(v0)), check.names = FALSE)
}
set.seed(21)
mt <- bind_rows(mix_test(df$lt_axis, "label-transfer axis (CNT2 - CNT1)"),
                mix_test(df$gene_axis, "gene-module axis (CNT2 - CNT1)"),
                mix_test(df$prog_axis, "program axis (CNT2-like - CNT1-like)"),
                mix_test(df$prog_axis, "program axis, vs most CNT2-like cluster", b = tail(cluster_order, 1)))
write.csv(mt, file.path(table_dir, "mixture_test.csv"), row.names = FALSE)
datatable_compact(mt, "Observed spread of cluster 0 vs simulated mixes of real nuclei from the flanking clusters", 10)
axes_by_cluster <- df |> group_by(cluster) |>
  summarise(n = n(), label = as.character(first(state)), `label-transfer axis` = median(lt_axis),
            `gene-module axis` = median(gene_axis), `program axis` = median(prog_axis), .groups = "drop")
axes_by_cluster <- axes_by_cluster[match(cluster_order, axes_by_cluster$cluster), ]
write.csv(axes_by_cluster, file.path(table_dir, "axes_by_cluster.csv"), row.names = FALSE)
write.csv(df, file.path(table_dir, "per_nucleus_scores.csv"), row.names = FALSE)
datatable_compact(axes_by_cluster |> mutate(across(where(is.double), ~ round(.x, 2))),
                  "Median of each CNT1 → CNT2 measure per cluster (ordered by the cluster-level match)", 10)
lt_out <- mt$`share from CNT1 side`[1] %in% c(0, 1)

umi <- df |> group_by(cluster) |> summarise(`median UMIs` = median(nCount), `median genes` = median(nFeature), .groups = "drop")
umi <- umi[match(cluster_order, umi$cluster), ]
datatable_compact(umi, "Depth by cluster (doublets of two nuclei would have about twice the UMIs)", 10)
depth_q <- df |> mutate(depth = ifelse(nCount >= quantile(nCount, 0.8), "top 20% UMIs", "other")) |>
  filter(cluster == c0_id) |> group_by(depth) |>
  summarise(n = n(), `% both programs >= 0.25` = round(both(prog_CNT1, prog_CNT2), 1), `SD program axis` = round(sd(prog_axis), 3), .groups = "drop")
datatable_compact(depth_q, sprintf("Cluster %s: does blending hold in the deepest nuclei?", c0_id), 5)

# ============================================================================
# Confident CNT: 4.3 Not a mix of two populations, and not doublets
# ============================================================================

mix_all_narrow <- all(mt[["observed SD"]] < mt[["mixture SD, 2.5%"]])
mix_max_p <- max(mt[["p (mixture SD <= observed)"]])
mix_pass <- mt$measure[mt[["observed SD"]] < mt[["mixture SD, 2.5%"]]]
mix_fail <- mt$measure[!(mt[["observed SD"]] < mt[["mixture SD, 2.5%"]])]
ltv <- setNames(axes_by_cluster[["label-transfer axis"]], axes_by_cluster$cluster)
lt_text <- if (lt_out) sprintf(paste(
  "- **Why the label-transfer axis fails:** cluster %s's median on that axis (%.2f) lies outside the range of",
  "the two flanking clusters (%s: %.2f; %s: %.2f). A mix of them cannot reproduce it at any proportion, so the",
  "test is not informative for this measure. Per-nucleus label-transfer scores are also very noisy (SD %.2f)."),
  c0_id, ltv[[c0_id]], cA, ltv[[cA]], cB, ltv[[cB]], sd(df$lt_axis[df$cluster == c0_id])) else ""
umi_c0 <- umi$`median UMIs`[umi$cluster == c0_id]; umi_others <- median(df$nCount[df$cluster != c0_id])
doublet_like <- umi_c0 > 1.5 * umi_others
deep_both <- depth_q$`% both programs >= 0.25`[depth_q$depth == "top 20% UMIs"]
other_both <- depth_q$`% both programs >= 0.25`[depth_q$depth == "other"]

# ============================================================================
# Confident CNT: 4.4 The whole population: continuous, no gap
# ============================================================================

cont <- bind_rows(
  df |> transmute(value = lt_axis, measure = "Label transfer: CNT2 \u2212 CNT1", dataset = "Human confident CNT"),
  df |> transmute(value = prog_axis, measure = "Program axis: CNT2-like \u2212 CNT1-like", dataset = "Human confident CNT"),
  mu |> transmute(value = CNT2_prog - CNT1_prog, measure = "Program axis: CNT2-like \u2212 CNT1-like", dataset = "Mouse VEH CNT"))
p_cont <- ggplot(cont, aes(value, fill = dataset, colour = dataset)) + geom_density(alpha = 0.3, adjust = 0.8) +
  facet_wrap(~measure) + scale_fill_manual(values = c(`Human confident CNT` = "#8E6BBF", `Mouse VEH CNT` = "grey40")) +
  scale_colour_manual(values = c(`Human confident CNT` = "#8E6BBF", `Mouse VEH CNT` = "grey40")) +
  theme_classic(base_size = 12) + labs(x = "CNT1 (-1) to CNT2 (+1)", y = "Density", fill = NULL, colour = NULL)
save_fig(p_cont, "continuum_density", 12, 4.2); p_cont

# ============================================================================
# Confident CNT: 5.1 Which program is which
# ============================================================================

cdir <- file.path(project_root, "cnmf/full_genes/results/cnt_full_cnmf")
ubs <- read.csv(file.path(cdir, sprintf("program_usage_by_state_and_rep_k%d.csv", K)), check.names = FALSE)
tg <- read.csv(file.path(cdir, sprintf("program_top_genes_k%d.csv", K)))
ident <- data.frame(program = names(pmap), name = unname(pmap)) |>
  mutate(`mouse CNT1 usage` = sapply(program, function(p) round(mean(ubs[[p]][ubs$state == "CNT1"]), 2)),
         `mouse CNTt usage` = sapply(program, function(p) round(mean(ubs[[p]][ubs$state == "CNTt"]), 2)),
         `mouse CNT2 usage` = sapply(program, function(p) round(mean(ubs[[p]][ubs$state == "CNT2"]), 2)),
         `top 12 genes` = sapply(program, function(p) paste(head(tg[[p]], 12), collapse = ", ")))
write.csv(ident, file.path(table_dir, "program_identity.csv"), row.names = FALSE)
datatable_compact(ident, sprintf("Full-gene CNT-only cNMF, K = %d: mean usage by mouse state (mean of VEH1 and VEH2) and top genes", K), 10)

# ============================================================================
# Confident CNT: 5.2 Programs on mouse CNT (same 1,206 ortholog genes as human)
# ============================================================================

mobj <- readRDS(file.path(project_root, params$mouse_cnt_rds))
memb <- Embeddings(mobj, "umap")[rownames(mu), 1:2]; colnames(memb) <- c("UMAP_1", "UMAP_2"); rm(mobj); invisible(gc())
mdf <- data.frame(memb, state = factor(mu$state, c("CNT1", "CNTt", "CNT2")),
                  `CNT1-like program` = mu$CNT1_prog, `CNTt-like program` = mu$CNTt_prog, `CNT2-like program` = mu$CNT2_prog,
                  axis = mu$CNT2_prog - mu$CNT1_prog, check.names = FALSE)
usage_panel <- function(d, prog, size) ggplot(d[order(d[[prog]]), ], aes(UMAP_1, UMAP_2, colour = .data[[prog]])) +
  geom_point(size = size) + scale_colour_gradient(low = "grey88", high = prog_colors[[prog]], limits = c(0, 1), name = "Usage") +
  umap_theme + labs(title = prog)
annot_panel <- function(d, col, values, title, size) ggplot(d[sample(nrow(d)), ], aes(UMAP_1, UMAP_2, colour = .data[[col]])) +
  geom_point(size = size, alpha = 0.8) + scale_colour_manual(values = values, drop = TRUE) +
  guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) + umap_theme + labs(title = title, colour = NULL)
pm_row <- annot_panel(mdf, "state", mouse_colors, "Mouse annotation", 0.3) +
  usage_panel(mdf, "CNT1-like program", 0.3) + usage_panel(mdf, "CNTt-like program", 0.3) + usage_panel(mdf, "CNT2-like program", 0.3) +
  plot_layout(nrow = 1)
save_fig(pm_row, "programs_mouse_umap", 17, 4.6); pm_row

# ============================================================================
# Confident CNT: 5.3 Programs projected into human confident CNT
# ============================================================================

hdf <- df |> transmute(UMAP_1, UMAP_2, state, `CNT1-like program` = prog_CNT1, `CNTt-like program` = prog_CNTt,
                       `CNT2-like program` = prog_CNT2, axis = prog_axis, cluster)
ph_row <- annot_panel(hdf, "state", human_state_colors, "Human cluster-level state", pt) +
  usage_panel(hdf, "CNT1-like program", pt) + usage_panel(hdf, "CNTt-like program", pt) + usage_panel(hdf, "CNT2-like program", pt) +
  plot_layout(nrow = 1)
save_fig(ph_row, "programs_human_umap", 17, 4.6); ph_row
p_both_rows <- (pm_row / ph_row) + plot_annotation(title = "CNT program usage on CNT cells only",
  subtitle = "Usage rescaled over the three CNT programs (sum = 1); same colour and 0–1 scale in mouse and human")
save_fig(p_both_rows, "programs_mouse_and_human_umap", 17, 9.4)

# ============================================================================
# Confident CNT: 5.4 CNT1-like → CNT2-like program axis
# ============================================================================

axis_fill <- scale_colour_gradient2(low = mouse_colors[["CNT1"]], mid = "grey85", high = mouse_colors[["CNT2"]], midpoint = 0,
                                    limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("-1 (CNT1-like)", "0", "+1 (CNT2-like)"), name = NULL)
axis_umap <- function(d, size) ggplot(d[order(abs(d$axis)), ], aes(UMAP_1, UMAP_2, colour = axis)) + geom_point(size = size) +
  axis_fill + umap_theme + labs(title = "CNT2-like \u2212 CNT1-like program")
axis_box <- function(d, col, values) ggplot(d, aes(.data[[col]], axis, fill = .data[[col]])) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + geom_boxplot(outlier.shape = NA, width = 0.6) +
  scale_fill_manual(values = values, guide = "none") + coord_cartesian(ylim = c(-1, 1)) +
  theme_classic(base_size = 12) + theme(axis.text.x = element_text(angle = 25, hjust = 1), plot.title = element_text(face = "bold")) +
  labs(x = NULL, y = "CNT2-like \u2212 CNT1-like", title = "By annotation")
hdf$cluster_lab <- factor(paste0(hdf$cluster, " (", hdf$state, ")"), unique(paste0(cluster_order, " (", proj$label, ")")))
clu_cols <- setNames(human_state_colors[as.character(proj$label)], levels(hdf$cluster_lab))
p_axis <- (annot_panel(mdf, "state", mouse_colors, "Mouse annotation", 0.3) | axis_umap(mdf, 0.3) | axis_box(mdf, "state", mouse_colors)) /
  (annot_panel(hdf, "state", human_state_colors, "Human cluster-level state", pt) | axis_umap(hdf, pt) |
     (axis_box(hdf, "cluster_lab", clu_cols) + labs(title = "By cluster (ordered CNT1 → CNT2)"))) +
  plot_annotation(title = "CNT1-like to CNT2-like program axis on CNT cells only",
                  subtitle = "CNT2-like minus CNT1-like usage (rescaled over the three CNT programs); same colour scale in mouse and human")
save_fig(p_axis, "program_axis_mouse_and_human", 15, 9.5); p_axis
ax_sum <- hdf |> group_by(cluster) |> summarise(med = median(axis), .groups = "drop")
ax_sum <- ax_sum[match(cluster_order, ax_sum$cluster), ]

# ============================================================================
# Confident CNT: 6. Summary
# ============================================================================

mt_min_p <- max(mt[["p (mixture SD <= observed)"]])
