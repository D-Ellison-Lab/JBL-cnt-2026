# Figure 5D-I. Human CNT (KPMP Atlas v2): atlas labels, transfer score, mixture model, TAL/DCT1 control, classes, dot plot
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: KPMP Atlas v2 human snRNA-seq (healthy reference) and the CALB1-INTACT mouse CNT nuclei.

library(Seurat)
library(ggplot2)
library(Matrix)
library(dplyr)

# ============================================================================
# Data
# ============================================================================

# Folder with the input data
data_dir <- "."

# Made by data_preparation/human_kpmp/09_build_human_confident_cnt_rds.R (run that first)
human_cnt <- readRDS(file.path(data_dir, "data/human_atlas/human_confident_cnt.rds"))

out_dir <- "."

# ============================================================================
# Colors and plot style
# ============================================================================

atlas_colors <- c("CNT"    = "#009E73",
                  "CNT-PC" = "#E6AB02")

state_colors <- c("CNT1"      = "#0072B2",
                  "CNTt"      = "#009E73",
                  "CNT2"      = "#D55E00",
                  "uncertain" = "grey70")

# Labels for the states in plots: CNTt is written as CNT with a subscript T
state_labels <- c(expression(CNT1), expression(CNT[T]), expression(CNT2), expression(uncertain))

tal_dct1_colors <- c("TAL"          = "#0072B2",
                     "transitional" = "#009E73",
                     "DCT1"         = "#D55E00",
                     "uncertain"    = "grey70")

expression_colors <- c("low"  = "grey88",
                       "high" = "#2B1D8F")

# UMAP axis arrows in the bottom left corner
add_umap_arrows <- function(umap_data) {
  x_range <- diff(range(umap_data$umap_1))
  y_range <- diff(range(umap_data$umap_2))
  x0 <- min(umap_data$umap_1) - 0.08 * x_range
  y0 <- min(umap_data$umap_2) - 0.08 * y_range
  arrow_x_len <- 0.18 * x_range
  arrow_y_len <- 0.18 * y_range
  arrow_head <- arrow(length = unit(1.3, "mm"), type = "closed")
  list(
    annotate("segment", x = x0, xend = x0 + arrow_x_len, y = y0, yend = y0,
             linewidth = 0.5, arrow = arrow_head),
    annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + arrow_y_len,
             linewidth = 0.5, arrow = arrow_head),
    annotate("text", x = x0 + arrow_x_len / 2, y = y0 - 0.045 * y_range,
             label = "UMAP 1", size = 2.8),
    annotate("text", x = x0 - 0.035 * x_range, y = y0 + arrow_y_len / 2,
             label = "UMAP 2", size = 2.8, angle = 90),
    coord_cartesian(xlim = c(x0 - 0.06 * x_range, max(umap_data$umap_1)),
                    ylim = c(y0 - 0.08 * y_range, max(umap_data$umap_2)),
                    clip = "off")
  )
}

plot_font <- "sans"

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

counts <- readMM(file.path(data_dir, "data/human_atlas/healthy_distal_counts.mtx"))
counts <- as(counts, "CsparseMatrix")
genes  <- readLines(file.path(data_dir, "data/human_atlas/healthy_distal_genes.tsv"))
cell_info <- read.csv(file.path(data_dir, "data/human_atlas/healthy_distal_obs.csv"), check.names = FALSE)

# A few gene symbols appear twice; keep the first
keep_genes <- !duplicated(genes)
counts <- counts[keep_genes, ]
rownames(counts) <- genes[keep_genes]
colnames(counts) <- cell_info$cell
rownames(cell_info) <- cell_info$cell

# Start with the nuclei labeled CNT or CNT-PC
start_cells <- cell_info$cell[cell_info$SubclassLevel3 %in% c("CNT", "CNT-PC")]
counts    <- counts[, start_cells]
cell_info <- cell_info[start_cells, ]
length(start_cells)

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

# Clustering
n_variable_genes  <- 2000
n_pcs             <- 30
n_dims            <- 20     # integrated dimensions used for clustering and UMAP
cluster_res       <- 0.4
rpca_k_weight     <- 50
min_donor_nuclei  <- 150    # donors with fewer nuclei are pooled for integration

# Removal rules: a cluster is removed if any of these is true
dct_slc12a3_min     <- 0.50   # DCT: SLC12A3 detected in >= 50% of nuclei
cd_slc8a1_max       <- 0.40   # collecting duct: SLC8A1 detected in < 40% of nuclei
ic_marker_min       <- 0.30   # intercalated: FOXI1 or ATP6V1G3 detected in >= 30% of nuclei
other_marker_min    <- 0.20   # other cell types: LRP2, UMOD, PTPRC or PECAM1 detected in >= 20%
other_marker_fold   <- 1.5    #   ... and >= 1.5 times its detection in all CNT and CNT-PC nuclei
medulla_papilla_max <- 0.50   # not cortical: >= 50% of nuclei from medulla or papilla
single_donor_max    <- 0.50   # single donor: one donor gives > 50% of nuclei
low_umi_fraction    <- 0.50   # low quality: median UMIs < 50% of the median of all nuclei

rule_genes  <- c("SLC12A3", "SLC8A1", "FOXI1", "ATP6V1G3", "LRP2", "UMOD", "PTPRC", "PECAM1")
other_genes <- c("LRP2", "UMOD", "PTPRC", "PECAM1")

# Detection of the other-cell-type genes in all CNT and CNT-PC nuclei (for the 1.5-fold rule)
other_detection_all <- rowMeans(counts[other_genes, ] > 0)
other_detection_all

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

cluster_nuclei <- function(cells) {
  obj <- CreateSeuratObject(counts[, cells], meta.data = cell_info[cells, ])

  # Integration groups: large donors alone, small donors pooled by assay
  donor_size <- table(obj$donor_id)
  obj$integration_group <- ifelse(donor_size[obj$donor_id] >= min_donor_nuclei,
                                  as.character(obj$donor_id),
                                  paste0("pooled_", obj$assay))
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$integration_group)

  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = n_variable_genes)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, npcs = n_pcs)
  obj <- IntegrateLayers(obj, method = RPCAIntegration, orig.reduction = "pca",
                         new.reduction = "integrated", k.weight = rpca_k_weight)
  obj <- FindNeighbors(obj, reduction = "integrated", dims = 1:n_dims)
  obj <- FindClusters(obj, resolution = cluster_res, random.seed = 1)
  obj <- RunUMAP(obj, reduction = "integrated", dims = 1:n_dims, seed.use = 1)
  JoinLayers(obj)
}

check_clusters <- function(obj) {
  # One row per nucleus: its cluster, donor, region, UMIs and whether each rule gene is detected
  nuclei <- FetchData(obj, vars = c("seurat_clusters", "donor_id", "region", "nCount_RNA"))
  detected <- FetchData(obj, vars = rule_genes, layer = "counts") > 0
  nuclei <- cbind(nuclei, detected)
  all_median_umi <- median(nuclei$nCount_RNA)

  # One row per cluster
  clusters <- nuclei %>%
    group_by(seurat_clusters) %>%
    summarise(
      n               = n(),
      SLC12A3         = mean(SLC12A3),
      SLC8A1          = mean(SLC8A1),
      IC_marker       = max(mean(FOXI1), mean(ATP6V1G3)),
      LRP2            = mean(LRP2),
      UMOD            = mean(UMOD),
      PTPRC           = mean(PTPRC),
      PECAM1          = mean(PECAM1),
      medulla_papilla = mean(region %in% c("Medulla", "Papilla")),
      top_donor_share = max(table(donor_id)) / n(),
      median_umi      = median(nCount_RNA)
    )

  # Apply the rules
  clusters <- clusters %>%
    mutate(
      rule_dct      = SLC12A3 >= dct_slc12a3_min,
      rule_cd       = SLC8A1 < cd_slc8a1_max,
      rule_ic       = IC_marker >= ic_marker_min,
      rule_other    = (LRP2   >= other_marker_min & LRP2   >= other_marker_fold * other_detection_all["LRP2"])   |
                      (UMOD   >= other_marker_min & UMOD   >= other_marker_fold * other_detection_all["UMOD"])   |
                      (PTPRC  >= other_marker_min & PTPRC  >= other_marker_fold * other_detection_all["PTPRC"])  |
                      (PECAM1 >= other_marker_min & PECAM1 >= other_marker_fold * other_detection_all["PECAM1"]),
      rule_cortex   = medulla_papilla >= medulla_papilla_max,
      rule_donor    = top_donor_share > single_donor_max,
      rule_quality  = median_umi < low_umi_fraction * all_median_umi,
      remove        = rule_dct | rule_cd | rule_ic | rule_other | rule_cortex | rule_donor | rule_quality
    )
  clusters
}

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

# Round 1: all CNT and CNT-PC nuclei
round1 <- cluster_nuclei(start_cells)
round1_clusters <- check_clusters(round1)
round1_clusters %>% filter(remove)

removed_clusters1 <- round1_clusters$seurat_clusters[round1_clusters$remove]
kept_cells1 <- colnames(round1)[!(round1$seurat_clusters %in% removed_clusters1)]

# Round 2: the kept nuclei
round2 <- cluster_nuclei(kept_cells1)
round2_clusters <- check_clusters(round2)
round2_clusters %>% filter(remove)

removed_clusters2 <- round2_clusters$seurat_clusters[round2_clusters$remove]
final_cells <- colnames(round2)[!(round2$seurat_clusters %in% removed_clusters2)]

# The final nuclei keep the round-2 clustering and UMAP
human_cnt <- subset(round2, cells = final_cells)
table(human_cnt$SubclassLevel3)

saveRDS(human_cnt, file.path(data_dir, "data/human_atlas/human_confident_cnt.rds"))

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

fig5d_data <- FetchData(human_cnt, vars = c("umap_1", "umap_2", "SubclassLevel3"))
fig5d_data$umap_1 <- -fig5d_data$umap_1   # mirror left-right so the CNT1 end is on the left

fig5d_data <- fig5d_data %>%
  rename(atlas_label = SubclassLevel3) %>%
  mutate(atlas_label = factor(atlas_label, levels = c("CNT", "CNT-PC")))

# Random drawing order, so neither label hides the other
set.seed(1)
fig5d_data <- fig5d_data[sample(nrow(fig5d_data)), ]

fig5d_data %>% count(atlas_label)

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

point_size <- 0.45

fig5d <- ggplot(fig5d_data, aes(x = umap_1, y = umap_2, color = atlas_label)) +
  geom_point(size = point_size, stroke = 0.15) +
  scale_color_manual(values = atlas_colors, name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3.5))) +
  add_umap_arrows(fig5d_data) +
  theme_void(base_size = 11, base_family = plot_font) +
  theme(legend.text = element_text(size = 10),
        plot.margin = margin(4, 4, 4, 8))

fig5d

# ============================================================================
# Figure 5D: Human CNT nuclei by KPMP atlas label
# ============================================================================

fig5d_width  <- 4.2
fig5d_height <- 2.7

ggsave(file.path(out_dir, "Figure5D_UMAP_Atlas_Label.png"), fig5d,
       width = fig5d_width, height = fig5d_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

# Mouse reference: CNT nuclei of the distal-enriched snRNA-seq (vehicle), raw counts
mouse_counts <- readMM(file.path(data_dir, "cnmf/full_genes/cnt_full_counts.mtx"))
mouse_counts <- as(t(mouse_counts), "CsparseMatrix")
rownames(mouse_counts) <- readLines(file.path(data_dir, "cnmf/full_genes/cnt_full_genes.tsv"))
colnames(mouse_counts) <- readLines(file.path(data_dir, "cnmf/full_genes/cnt_full_barcodes.tsv"))

mouse_info  <- read.csv(file.path(data_dir, "cnmf/full_genes/cnt_full_cell_states.csv"))
mouse_state <- setNames(mouse_info$state, mouse_info$cell)
table(mouse_state)

# Rename mouse genes to their one-to-one human orthologs (genes without one are dropped)
orthologs <- read.csv(file.path(data_dir, "data/orthologs/mouse_human_one2one_ensembl_jun2026.csv"))
mouse_counts <- mouse_counts[rownames(mouse_counts) %in% orthologs$mouse_symbol, ]
rownames(mouse_counts) <- orthologs$human_symbol[match(rownames(mouse_counts), orthologs$mouse_symbol)]

# Human query: the confident CNT nuclei (object made in the clean-up above)
human_counts <- LayerData(human_cnt, layer = "counts")

# Keep the genes present in both
shared_genes <- intersect(rownames(mouse_counts), rownames(human_counts))
mouse_counts <- mouse_counts[shared_genes, ]
human_counts <- human_counts[shared_genes, ]
length(shared_genes)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

# Marker genes between mouse CNT states
marker_min_pct   <- 0.10
marker_min_logfc <- 0.25
marker_max_padj  <- 0.05
min_human_detect <- 0.05   # marker must be detected in >= 5% of human nuclei

# Label transfer
transfer_dims <- 10        # chosen by two-fold cross-validation between mouse replicates
transfer_k_filter <- 200   # anchors are kept only if found among each other's 200 nearest neighbors
transfer_k_weight <- 50

# Smoothing
n_neighbors   <- 30        # each score is averaged over the nucleus and its 30 nearest neighbors
smooth_dims   <- 17        # integrated dimensions used to find neighbors (elbow)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

mouse_obj <- CreateSeuratObject(mouse_counts)
mouse_obj <- NormalizeData(mouse_obj)
Idents(mouse_obj) <- factor(mouse_state[colnames(mouse_obj)], levels = c("CNT1", "CNTt", "CNT2"))

# Markers for each pair of states, both directions
state_pairs <- list(c("CNT1", "CNTt"), c("CNTt", "CNT2"), c("CNT1", "CNT2"))
marker_genes <- c()
for (pair in state_pairs) {
  markers <- FindMarkers(mouse_obj, ident.1 = pair[1], ident.2 = pair[2],
                         min.pct = marker_min_pct, logfc.threshold = marker_min_logfc)
  marker_genes <- c(marker_genes, rownames(markers)[markers$p_val_adj < marker_max_padj])
}
marker_genes <- unique(marker_genes)

# Keep markers detected in enough human nuclei
human_detection <- rowMeans(human_counts > 0)
transfer_genes <- intersect(marker_genes, names(human_detection)[human_detection >= min_human_detect])
length(marker_genes)
length(transfer_genes)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

# Only the transfer genes are used, for both the reference and the query
reference <- CreateSeuratObject(mouse_counts[transfer_genes, ])
reference$state <- mouse_state[colnames(reference)]
reference <- NormalizeData(reference)

query <- CreateSeuratObject(human_counts[transfer_genes, ])
query <- NormalizeData(query)

anchors <- FindTransferAnchors(reference = reference, query = query, features = transfer_genes,
                               reduction = "cca", dims = 1:transfer_dims, k.filter = transfer_k_filter)
predictions <- TransferData(anchorset = anchors, refdata = reference$state, weight.reduction = "cca",
                            dims = 1:transfer_dims, k.weight = transfer_k_weight)

# One row per human nucleus, one column per mouse state
transfer_scores <- as.matrix(predictions[, c("prediction.score.CNT1", "prediction.score.CNTt", "prediction.score.CNT2")])
colnames(transfer_scores) <- c("CNT1", "CNTt", "CNT2")
summary(transfer_scores)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

# Integrate the human nuclei across donors
smooth_obj <- CreateSeuratObject(LayerData(human_cnt, layer = "counts"), meta.data = human_cnt@meta.data)
donor_size <- table(smooth_obj$donor_id)
smooth_obj$integration_group <- ifelse(donor_size[smooth_obj$donor_id] >= 150,
                                       as.character(smooth_obj$donor_id),
                                       paste0("pooled_", smooth_obj$assay))
smooth_obj[["RNA"]] <- split(smooth_obj[["RNA"]], f = smooth_obj$integration_group)
smooth_obj <- NormalizeData(smooth_obj)
smooth_obj <- FindVariableFeatures(smooth_obj, nfeatures = 2000)
smooth_obj <- ScaleData(smooth_obj)
smooth_obj <- RunPCA(smooth_obj, npcs = 50)
smooth_obj <- IntegrateLayers(smooth_obj, method = RPCAIntegration, orig.reduction = "pca",
                              new.reduction = "integrated", k.weight = 50, dims = 1:50)
integrated_space <- Embeddings(smooth_obj, "integrated")[rownames(transfer_scores), 1:smooth_dims]

# For each nucleus: itself and its 30 nearest neighbors (31 rows of indices)
neighbors <- FindNeighbors(integrated_space, k.param = n_neighbors + 1, return.neighbor = TRUE)
neighbor_index <- neighbors@nn.idx

# Average each score over the nucleus and its neighbors
smoothed_scores <- transfer_scores
for (state in colnames(transfer_scores)) {
  neighbor_values <- matrix(transfer_scores[neighbor_index, state], nrow = nrow(neighbor_index))
  smoothed_scores[, state] <- rowMeans(neighbor_values)
}

transfer_result <- data.frame(cell = rownames(smoothed_scores), smoothed_scores) %>%
  mutate(CNT2_minus_CNT1 = CNT2 - CNT1)

write.csv(transfer_result, file.path(data_dir, "data/human_atlas/human_cnt_transfer_scores.csv"),
          row.names = FALSE)

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

# Smoothed transfer scores saved above
transfer_scores_path <- file.path(data_dir, "data/human_atlas/human_cnt_transfer_scores.csv")
transfer_scores <- read.csv(transfer_scores_path)

fig5e_data <- FetchData(human_cnt, vars = c("umap_1", "umap_2", "SubclassLevel3"))
fig5e_data$umap_1 <- -fig5e_data$umap_1   # mirror left-right so the CNT1 end is on the left
fig5e_data$cell <- rownames(fig5e_data)

fig5e_data <- fig5e_data %>%
  left_join(transfer_scores %>% select(cell, CNT2_minus_CNT1), by = "cell") %>%
  rename(atlas_label = SubclassLevel3)

# Nuclei with the strongest scores are drawn last (on top)
fig5e_data <- fig5e_data %>% arrange(abs(CNT2_minus_CNT1))

# Score by atlas label
fig5e_data %>%
  group_by(atlas_label) %>%
  summarise(n = n(),
            median_score = median(CNT2_minus_CNT1),
            pct_CNT2_side = 100 * mean(CNT2_minus_CNT1 > 0))

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

point_size <- 0.45

fig5e <- ggplot(fig5e_data, aes(x = umap_1, y = umap_2, color = CNT2_minus_CNT1)) +
  geom_point(size = point_size, stroke = 0.15) +
  scale_color_gradient2(low = state_colors["CNT1"], mid = "grey85", high = state_colors["CNT2"],
                        midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                        labels = c("CNT1", "0", "CNT2"), name = NULL) +
  guides(color = guide_colorbar(barwidth = unit(2.5, "mm"), barheight = unit(14, "mm"))) +
  add_umap_arrows(fig5e_data) +
  theme_void(base_size = 11, base_family = plot_font) +
  theme(legend.text = element_text(size = 10),
        plot.margin = margin(4, 4, 4, 8))

fig5e

# ============================================================================
# Figure 5E: Similarity to mouse CNT1 and CNT2
# ============================================================================

fig5e_width  <- 4.2
fig5e_height <- 2.7

ggsave(file.path(out_dir, "Figure5E_UMAP_CNT2_minus_CNT1.png"), fig5e,
       width = fig5e_width, height = fig5e_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

end_fraction    <- 0.15    # bottom and top 15% of the CNT2 - CNT1 score (sensitivity: 0.10, 0.20)
split_seed      <- 1       # seed for the random half split

# End genes (half A)
de_min_pct      <- 0.10
de_min_logfc    <- 0.25
de_max_padj     <- 0.05

# Mixture model
n_components    <- 1:5     # numbers of components tried; the best is chosen by BIC
both_low        <- 0.25    # a component is "both" (CNTt) if both scores of its center
both_high       <- 0.75    #   are between 0.25 and 0.75
min_probability <- 0.8     # a nucleus is assigned to a group if its probability is >= 0.8

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

# All genes, all confident nuclei (genes with no counts removed)
counts <- LayerData(human_cnt, layer = "counts")
counts <- counts[rowSums(counts) > 0, ]

# The CNT2 - CNT1 score of each nucleus, in the same order as the nuclei in counts
axis_score <- setNames(transfer_result$CNT2_minus_CNT1, transfer_result$cell)[colnames(counts)]

# The two ends of the gradient
cnt1_end <- names(axis_score)[axis_score <= quantile(axis_score, end_fraction)]
cnt2_end <- names(axis_score)[axis_score >= quantile(axis_score, 1 - end_fraction)]
length(cnt1_end)
length(cnt2_end)

# Split each end at random into half A and half B
set.seed(split_seed)
cnt1_half_a <- sample(cnt1_end, floor(length(cnt1_end) / 2))
cnt1_half_b <- setdiff(cnt1_end, cnt1_half_a)
cnt2_half_a <- sample(cnt2_end, floor(length(cnt2_end) / 2))
cnt2_half_b <- setdiff(cnt2_end, cnt2_half_a)

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

# Half A: genes that differ between the two ends
half_a <- CreateSeuratObject(counts[, c(cnt1_half_a, cnt2_half_a)])
half_a <- NormalizeData(half_a)
Idents(half_a) <- ifelse(colnames(half_a) %in% cnt1_half_a, "CNT1_end", "CNT2_end")

end_markers <- FindMarkers(half_a, ident.1 = "CNT1_end", ident.2 = "CNT2_end",
                           min.pct = de_min_pct, logfc.threshold = de_min_logfc)
end_markers <- end_markers[end_markers$p_val_adj < de_max_padj, ]

# Counts per 10,000 for every nucleus, relative to the total counts of the end genes in that nucleus
end_counts <- counts[rownames(end_markers), ]
normalized <- end_counts %*% Diagonal(x = 1e4 / pmax(colSums(end_counts), 1))
colnames(normalized) <- colnames(counts)

# Half B: mean level at each end, and keep genes that change in the same direction as in half A
mean_cnt1_b <- rowMeans(normalized[, cnt1_half_b])
mean_cnt2_b <- rowMeans(normalized[, cnt2_half_b])
direction_b <- sign(log2(mean_cnt1_b + 1) - log2(mean_cnt2_b + 1))
same_direction <- direction_b == sign(end_markers$avg_log2FC) & mean_cnt1_b != mean_cnt2_b

cnt1_end_genes <- rownames(end_markers)[same_direction & end_markers$avg_log2FC > 0]
cnt2_end_genes <- rownames(end_markers)[same_direction & end_markers$avg_log2FC < 0]
length(cnt1_end_genes)
length(cnt2_end_genes)

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

half_b <- c(cnt1_half_b, cnt2_half_b)

# Log expression of the end genes in every nucleus
log_expr <- as.matrix(log1p(normalized[c(cnt1_end_genes, cnt2_end_genes), ]))

# z-score each gene with the mean and standard deviation of the half-B nuclei
gene_mean <- rowMeans(log_expr[, half_b])
gene_sd   <- apply(log_expr[, half_b], 1, sd)
gene_sd[gene_sd == 0] <- 1
z <- (log_expr - gene_mean) / gene_sd   # each gene (row) uses its own mean and sd

# Raw program scores: mean z-score of each gene set
cnt1_raw <- colMeans(z[cnt1_end_genes, ])
cnt2_raw <- colMeans(z[cnt2_end_genes, ])

# Rescale: 1 = median of its own end (half B), 0 = median of the other end (half B)
cnt1_score <- (cnt1_raw - median(cnt1_raw[cnt2_half_b])) /
              (median(cnt1_raw[cnt1_half_b]) - median(cnt1_raw[cnt2_half_b]))
cnt2_score <- (cnt2_raw - median(cnt2_raw[cnt1_half_b])) /
              (median(cnt2_raw[cnt2_half_b]) - median(cnt2_raw[cnt1_half_b]))

# Average over each nucleus and its 30 nearest neighbors (same neighbors as Figure 5E)
cells <- transfer_result$cell
cnt1_score <- rowMeans(matrix(cnt1_score[cells][neighbor_index], nrow = nrow(neighbor_index)))
cnt2_score <- rowMeans(matrix(cnt2_score[cells][neighbor_index], nrow = nrow(neighbor_index)))

program_scores <- data.frame(cell = cells, cnt1_score = cnt1_score, cnt2_score = cnt2_score)
summary(program_scores)

write.csv(program_scores, file.path(data_dir, "data/human_atlas/human_cnt_program_scores.csv"),
          row.names = FALSE)

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

# This step is in Python: see fig5_F-G_mixture_model.py

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

box_low  <- 0.25   # "both scores between 0.25 and 0.75"
box_high <- 0.75

# Program scores saved above; mixture-model calls and cloud centers saved by fig5_F-G_mixture_model.py
cnt_scores <- read.csv(file.path(data_dir, "data/human_atlas/human_cnt_program_scores.csv"))
cnt_calls  <- read.csv(file.path(data_dir, "data/human_atlas/human_cnt_gmm_calls.csv"))
cnt_clouds <- read.csv(file.path(data_dir, "data/human_atlas/human_cnt_gmm_clouds.csv"))
cnt_clouds

fig5f_data <- cnt_scores %>%
  left_join(cnt_calls %>% select(cell, call), by = "cell") %>%
  mutate(call = factor(call, levels = names(state_colors)))

# Number and percentage of nuclei in each group
fig5f_data %>%
  count(call) %>%
  mutate(percent = round(100 * n / sum(n), 1))

# Percentage of nuclei with both scores between 0.25 and 0.75
fig5f_in_box <- 100 * mean(fig5f_data$cnt1_score >= box_low & fig5f_data$cnt1_score <= box_high &
                           fig5f_data$cnt2_score >= box_low & fig5f_data$cnt2_score <= box_high)
round(fig5f_in_box, 1)

# Uncertain nuclei drawn first, then the rest in random order
set.seed(1)
fig5f_data <- fig5f_data[sample(nrow(fig5f_data)), ] %>% arrange(call != "uncertain")

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

point_size  <- 0.6
axis_limits <- c(-0.5, 1.5)

fig5f <- ggplot(fig5f_data, aes(x = cnt1_score, y = cnt2_score, color = call)) +
  geom_point(size = point_size, alpha = 0.5, stroke = 0) +
  annotate("rect", xmin = box_low, xmax = box_high, ymin = box_low, ymax = box_high,
           fill = NA, color = "black", linetype = 2) +
  # Cloud centers of the mixture model
  geom_point(data = cnt_clouds, aes(x = cnt1_score, y = cnt2_score), inherit.aes = FALSE,
             shape = 4, size = 2.5, stroke = 1) +
  scale_color_manual(values = state_colors, breaks = names(state_colors), labels = state_labels,
                     name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  coord_equal(xlim = axis_limits, ylim = axis_limits) +
  labs(x = "CNT1-end score", y = "CNT2-end score") +
  theme_classic(base_size = 10, base_family = plot_font) +
  theme(legend.text = element_text(size = 10))

fig5f

# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

fig5f_width  <- 4.2
fig5f_height <- 3.4

ggsave(file.path(out_dir, "Figure5F_Mixture_Model_CNT.png"), fig5f,
       width = fig5f_width, height = fig5f_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

tal_counts <- readMM(file.path(data_dir, "data/human_atlas/healthy_tal_dct1_counts.mtx"))
tal_counts <- as(tal_counts, "CsparseMatrix")
tal_genes  <- readLines(file.path(data_dir, "data/human_atlas/healthy_tal_dct1_genes.tsv"))
tal_info   <- read.csv(file.path(data_dir, "data/human_atlas/healthy_tal_dct1_obs.csv"))
rownames(tal_info) <- tal_info$cell

keep_genes <- !duplicated(tal_genes)
tal_counts <- tal_counts[keep_genes, ]
rownames(tal_counts) <- tal_genes[keep_genes]
colnames(tal_counts) <- tal_info$cell

segment <- ifelse(tal_info$SubclassLevel3 == "DCT1", "DCT1", "TAL")
names(segment) <- tal_info$cell
table(segment)

# Remove TAL nuclei with counts for at least 2 of the 3 macula densa genes
md_genes <- c("NOS1", "PAPPA2", "BMP3")
md_detected <- colSums(tal_counts[md_genes, ] > 0)
remove_md <- names(md_detected)[md_detected >= 2 & segment[names(md_detected)] == "TAL"]
length(remove_md)

tal_cells  <- setdiff(colnames(tal_counts), remove_md)
tal_counts <- tal_counts[, tal_cells]
tal_counts <- tal_counts[rowSums(tal_counts) > 0, ]
segment    <- segment[tal_cells]
table(segment)

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

tal_obj <- CreateSeuratObject(tal_counts, meta.data = tal_info[tal_cells, ])
donor_size <- table(tal_obj$donor_id)
tal_obj$integration_group <- ifelse(donor_size[tal_obj$donor_id] >= 150,
                                    as.character(tal_obj$donor_id),
                                    paste0("pooled_", tal_obj$assay))
tal_obj[["RNA"]] <- split(tal_obj[["RNA"]], f = tal_obj$integration_group)
tal_obj <- NormalizeData(tal_obj)
tal_obj <- FindVariableFeatures(tal_obj, nfeatures = 2000)
tal_obj <- ScaleData(tal_obj)
tal_obj <- RunPCA(tal_obj, npcs = 50)

# Elbow of the PCA: the dimension farthest from the straight line joining the first and last
# standard deviations
pc_sd <- tal_obj[["pca"]]@stdev
n_pc  <- length(pc_sd)
distance_to_line <- abs((pc_sd[n_pc] - pc_sd[1]) * (1:n_pc) - (n_pc - 1) * pc_sd + n_pc * pc_sd[1] - pc_sd[n_pc]) /
                    sqrt((pc_sd[n_pc] - pc_sd[1])^2 + (n_pc - 1)^2)
tal_elbow <- which.max(distance_to_line)
tal_elbow

tal_obj <- IntegrateLayers(tal_obj, method = RPCAIntegration, orig.reduction = "pca",
                           new.reduction = "integrated", k.weight = 50, dims = 1:50)
tal_space <- Embeddings(tal_obj, "integrated")[tal_cells, ]

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

# Neighbors in the first tal_elbow integrated dimensions (each nucleus + 30 neighbors)
tal_neighbors <- FindNeighbors(tal_space[, 1:tal_elbow], k.param = 31, return.neighbor = TRUE)
tal_neighbor_index <- tal_neighbors@nn.idx

# Gradient: dimension 1, turned around if needed so that TAL is the low end
dim1 <- tal_space[, 1]
if (median(dim1[segment == "TAL"]) > median(dim1)) {
  dim1 <- -dim1
}
tal_axis <- rowMeans(matrix(dim1[tal_neighbor_index], nrow = nrow(tal_neighbor_index)))
names(tal_axis) <- tal_cells

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

end_program_scores <- function(counts, axis_score, neighbor_index) {
  # Ends and half split
  low_end  <- names(axis_score)[axis_score <= quantile(axis_score, end_fraction)]
  high_end <- names(axis_score)[axis_score >= quantile(axis_score, 1 - end_fraction)]
  set.seed(split_seed)
  low_a  <- sample(low_end, floor(length(low_end) / 2))
  low_b  <- setdiff(low_end, low_a)
  high_a <- sample(high_end, floor(length(high_end) / 2))
  high_b <- setdiff(high_end, high_a)

  # End genes from half A, direction checked in half B
  half_a <- CreateSeuratObject(counts[, c(low_a, high_a)])
  half_a <- NormalizeData(half_a)
  Idents(half_a) <- ifelse(colnames(half_a) %in% low_a, "low_end", "high_end")
  markers <- FindMarkers(half_a, ident.1 = "low_end", ident.2 = "high_end",
                         min.pct = de_min_pct, logfc.threshold = de_min_logfc)
  markers <- markers[markers$p_val_adj < de_max_padj, ]
  end_counts <- counts[rownames(markers), ]
  normalized <- end_counts %*% Diagonal(x = 1e4 / pmax(colSums(end_counts), 1))
  colnames(normalized) <- colnames(counts)
  mean_low_b  <- rowMeans(normalized[, low_b])
  mean_high_b <- rowMeans(normalized[, high_b])
  same_direction <- sign(log2(mean_low_b + 1) - log2(mean_high_b + 1)) == sign(markers$avg_log2FC) &
                    mean_low_b != mean_high_b
  low_genes  <- rownames(markers)[same_direction & markers$avg_log2FC > 0]
  high_genes <- rownames(markers)[same_direction & markers$avg_log2FC < 0]

  # Two scores: mean z-score, rescaled by the half-B end medians, then smoothed
  half_b <- c(low_b, high_b)
  log_expr <- as.matrix(log1p(normalized[c(low_genes, high_genes), names(axis_score)]))
  gene_mean <- rowMeans(log_expr[, half_b])
  gene_sd   <- apply(log_expr[, half_b], 1, sd)
  gene_sd[gene_sd == 0] <- 1
  z <- (log_expr - gene_mean) / gene_sd
  low_raw  <- colMeans(z[low_genes, ])
  high_raw <- colMeans(z[high_genes, ])
  low_score  <- (low_raw - median(low_raw[high_b])) / (median(low_raw[low_b]) - median(low_raw[high_b]))
  high_score <- (high_raw - median(high_raw[low_b])) / (median(high_raw[high_b]) - median(high_raw[low_b]))
  low_score  <- rowMeans(matrix(low_score[neighbor_index], nrow = nrow(neighbor_index)))
  high_score <- rowMeans(matrix(high_score[neighbor_index], nrow = nrow(neighbor_index)))

  data.frame(cell = names(axis_score), low_score = low_score, high_score = high_score)
}

tal_scores <- end_program_scores(tal_counts, tal_axis, tal_neighbor_index)
names(tal_scores) <- c("cell", "tal_score", "dct1_score")

write.csv(tal_scores, file.path(data_dir, "data/human_atlas/human_tal_dct1_program_scores.csv"),
          row.names = FALSE)

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

# This step is in Python: see fig5_F-G_mixture_model.py

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

tal_scores <- read.csv(file.path(data_dir, "data/human_atlas/human_tal_dct1_program_scores.csv"))
tal_calls  <- read.csv(file.path(data_dir, "data/human_atlas/human_tal_dct1_gmm_calls.csv"))
tal_clouds <- read.csv(file.path(data_dir, "data/human_atlas/human_tal_dct1_gmm_clouds.csv"))
tal_clouds   # no cloud has both scores between 0.25 and 0.75

fig5g_data <- tal_scores %>%
  left_join(tal_calls %>% select(cell, call), by = "cell") %>%
  mutate(call = factor(call, levels = names(tal_dct1_colors)))

# Number and percentage of nuclei in each group
fig5g_data %>%
  count(call, .drop = FALSE) %>%
  mutate(percent = round(100 * n / sum(n), 1))

# Percentage of nuclei with both scores between 0.25 and 0.75 (same box as Figure 5F)
fig5g_in_box <- 100 * mean(fig5g_data$tal_score >= box_low & fig5g_data$tal_score <= box_high &
                           fig5g_data$dct1_score >= box_low & fig5g_data$dct1_score <= box_high)
round(fig5g_in_box, 1)

set.seed(1)
fig5g_data <- fig5g_data[sample(nrow(fig5g_data)), ] %>% arrange(call != "uncertain")

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

point_size  <- 0.6
axis_limits <- c(-0.5, 1.5)

fig5g <- ggplot(fig5g_data, aes(x = tal_score, y = dct1_score, color = call)) +
  geom_point(size = point_size, alpha = 0.5, stroke = 0) +
  annotate("rect", xmin = box_low, xmax = box_high, ymin = box_low, ymax = box_high,
           fill = NA, color = "black", linetype = 2) +
  geom_point(data = tal_clouds, aes(x = tal_score, y = dct1_score), inherit.aes = FALSE,
             shape = 4, size = 2.5, stroke = 1) +
  scale_color_manual(values = tal_dct1_colors, name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  coord_equal(xlim = axis_limits, ylim = axis_limits) +
  labs(x = "TAL-end score", y = "DCT1-end score") +
  theme_classic(base_size = 10, base_family = plot_font) +
  theme(legend.text = element_text(size = 10))

fig5g

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

fig5g_width  <- 4.2
fig5g_height <- 3.4

ggsave(file.path(out_dir, "Figure5G_Mixture_Model_TAL_DCT1.png"), fig5g,
       width = fig5g_width, height = fig5g_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Figure 5H: CNT mixture-model groups on the UMAP
# ============================================================================

fig5h_data <- FetchData(human_cnt, vars = c("umap_1", "umap_2"))
fig5h_data$umap_1 <- -fig5h_data$umap_1   # mirror left-right so the CNT1 end is on the left
fig5h_data$cell <- rownames(fig5h_data)

fig5h_data <- fig5h_data %>%
  left_join(cnt_calls %>% select(cell, call), by = "cell") %>%
  mutate(call = factor(call, levels = c("CNT1", "CNTt", "CNT2", "uncertain")))

# Uncertain nuclei are drawn first (underneath); the rest in random order
set.seed(1)
fig5h_data <- fig5h_data[sample(nrow(fig5h_data)), ]
fig5h_data <- fig5h_data %>% arrange(call != "uncertain")

# ============================================================================
# Figure 5H: CNT mixture-model groups on the UMAP
# ============================================================================

point_size <- 0.45

fig5h <- ggplot(fig5h_data, aes(x = umap_1, y = umap_2, color = call)) +
  geom_point(size = point_size, stroke = 0.15) +
  scale_color_manual(values = state_colors, breaks = names(state_colors), labels = state_labels,
                     name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 3.5))) +
  add_umap_arrows(fig5h_data) +
  theme_void(base_size = 11, base_family = plot_font) +
  theme(legend.text = element_text(size = 10),
        plot.margin = margin(4, 4, 4, 8))

fig5h

# ============================================================================
# Figure 5H: CNT mixture-model groups on the UMAP
# ============================================================================

fig5h_width  <- 4.2
fig5h_height <- 2.7

ggsave(file.path(out_dir, "Figure5H_UMAP_Mixture_Model_Groups.png"), fig5h,
       width = fig5h_width, height = fig5h_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Figure 5I: Canonical CNT genes in the mixture-model groups
# ============================================================================

fig5i_genes <- c("TRPV5", "CALB1", "SLC8A1", "AQP2", "SCNN1G")

# Log-normalized expression (counts per 10,000, then log)
human_cnt <- NormalizeData(human_cnt, verbose = FALSE)

fig5i_expr <- FetchData(human_cnt, vars = fig5i_genes, layer = "data")
fig5i_expr$cell <- rownames(fig5i_expr)

fig5i_expr <- fig5i_expr %>%
  left_join(cnt_calls %>% select(cell, call), by = "cell") %>%
  filter(call != "uncertain")

# One row per gene and group: % of nuclei expressing it and average expression
fig5i_data <- data.frame()
for (gene in fig5i_genes) {
  gene_summary <- fig5i_expr %>%
    group_by(call) %>%
    summarise(pct_expressed = 100 * mean(.data[[gene]] > 0),
              avg_expression = mean(expm1(.data[[gene]])),   # average on the normal scale
              .groups = "drop") %>%
    mutate(gene = gene,
           relative_expression = avg_expression / max(avg_expression))   # highest group = 1
  fig5i_data <- bind_rows(fig5i_data, gene_summary)
}

fig5i_data <- fig5i_data %>%
  mutate(call = factor(call, levels = c("CNT1", "CNTt", "CNT2")),
         gene = factor(gene, levels = rev(fig5i_genes)))

fig5i_data %>% mutate(across(c(pct_expressed, avg_expression, relative_expression), ~ round(.x, 2)))

# ============================================================================
# Figure 5I: Canonical CNT genes in the mixture-model groups
# ============================================================================

fig5i <- ggplot(fig5i_data, aes(x = call, y = gene)) +
  geom_point(aes(size = pct_expressed, color = relative_expression)) +
  scale_color_gradient(low = expression_colors[["low"]], high = expression_colors[["high"]],
                       limits = c(0, 1), breaks = c(0, 0.5, 1),
                       name = "Relative\nexpression") +
  scale_size_area(max_size = 6, limits = c(0, 100), breaks = c(25, 50, 75, 100),
                  name = "% expressed") +
  scale_x_discrete(labels = state_labels[1:3]) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 10, base_family = plot_font) +
  theme(axis.text.y = element_text(face = "italic"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10))

fig5i

# ============================================================================
# Figure 5I: Canonical CNT genes in the mixture-model groups
# ============================================================================

fig5i_width  <- 3.6
fig5i_height <- 3.4

ggsave(file.path(out_dir, "Figure5I_DotPlot_Canonical_Genes.png"), fig5i,
       width = fig5i_width, height = fig5i_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Session info
# ============================================================================

sessionInfo()
