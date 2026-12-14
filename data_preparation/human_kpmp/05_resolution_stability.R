# Step 5. Clustering resolution stability
# Paper: https://doi.org/10.64898/2026.11.13.766571

library(Seurat)
library(SeuratObject)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(DT)
library(cluster)

# ============================================================================
# Settings
# ============================================================================

params <- list(
  project_root = ".",
  human_dir = "data/human_atlas",
  reference_dir = "results/mouse_reference_full_genes",
  final_cells_csv = "results/human_atlas_CNT/reanalysis/tables/final_nuclei_label_transfer.csv",
  resolutions = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0),
  n_cell_subsamples = 25,
  cell_fraction = 0.8,
  n_donor_subsamples = 10,
  donor_fraction_left_out = 0.2,
  tie_tolerance = 0.01,
  dims = 20,
  min_donor_nuclei_own_layer = 150,
  assign_margin = 0.05,
  min_detect = 0.05,
  silhouette_cells = 3000
)

# ============================================================================
# Clustering resolution stability: Setup
# ============================================================================

options(stringsAsFactors = FALSE)
project_root <- params$project_root
knitr::opts_knit$set(root.dir = project_root)
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.align = "center", dpi = 160, out.width = "100%")
set.seed(20261109)
out_dir <- file.path(project_root, "results", "human_atlas_CNT", "resolution_stability")
figure_dir <- file.path(out_dir, "figures"); table_dir <- file.path(out_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE); dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
ref_dir <- file.path(project_root, params$reference_dir)
cnt_colors <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00", unassigned = "grey70")
datatable_compact <- function(x, caption = NULL, page_length = 10) {
  DT::datatable(x, rownames = FALSE, filter = "top", caption = caption,
                options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE))
}
zrow <- function(x) { z <- t(scale(t(x))); z[!is.finite(z)] <- 0; z }
save_fig <- function(p, name, w, h) ggsave(file.path(figure_dir, name), p, width = w, height = h, dpi = 300, bg = "white")
ari <- function(x, y) {
  tab <- table(x, y); c2 <- function(n) n * (n - 1) / 2
  a <- sum(c2(rowSums(tab))); b <- sum(c2(colSums(tab))); e <- a * b / c2(sum(tab))
  if (((a + b) / 2 - e) == 0) return(1)
  (sum(c2(tab)) - e) / ((a + b) / 2 - e)
}

# ============================================================================
# Clustering resolution stability: Data and integration
# ============================================================================

X <- Matrix::readMM(file.path(params$human_dir, "healthy_distal_counts.mtx")); X <- as(X, "CsparseMatrix")
genes <- readLines(file.path(params$human_dir, "healthy_distal_genes.tsv"))
obs <- read.csv(file.path(params$human_dir, "healthy_distal_obs.csv"), check.names = FALSE)
keep <- !duplicated(genes); X <- X[keep, ]; rownames(X) <- genes[keep]; colnames(X) <- obs$cell; rownames(obs) <- obs$cell
final_cells <- read.csv(file.path(project_root, params$final_cells_csv))$cell
X <- X[, final_cells]; obs <- obs[final_cells, ]

so <- CreateSeuratObject(X, meta.data = obs)
n_d <- table(so$donor_id)
so$layer <- ifelse(n_d[so$donor_id] >= params$min_donor_nuclei_own_layer, as.character(so$donor_id),
                   paste0("pooled_small_donors_", gsub("[^A-Za-z0-9]", "", so$assay)))
so[["RNA"]] <- split(so[["RNA"]], f = so$layer)
so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
  ScaleData(verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE)
so <- IntegrateLayers(so, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated",
                      k.weight = 50, verbose = FALSE)
so <- JoinLayers(so)
so <- RunUMAP(so, reduction = "integrated", dims = 1:params$dims, seed.use = 1, verbose = FALSE)
emb <- Embeddings(so, "integrated")[, 1:params$dims]

datatable_compact(data.frame(item = c("Nuclei", "Donors", "Integration layers"),
                             value = c(ncol(so), length(unique(so$donor_id)), length(unique(so$layer)))),
                  caption = "Input", page_length = 5)

# ============================================================================
# Clustering resolution stability: Stability across resolutions
# ============================================================================

cluster_emb <- function(e, res) {
  g <- FindNeighbors(e, k.param = 20, compute.SNN = TRUE, verbose = FALSE)$snn
  cl <- FindClusters(g, resolution = res, random.seed = 1, verbose = FALSE)
  setNames(as.character(cl[[1]]), rownames(e))
}
cluster_all_res <- function(e) {
  g <- FindNeighbors(e, k.param = 20, compute.SNN = TRUE, verbose = FALSE)$snn
  out <- lapply(params$resolutions, function(r) {
    cl <- FindClusters(g, resolution = r, random.seed = 1, verbose = FALSE)
    setNames(as.character(cl[[1]]), rownames(e))
  })
  names(out) <- as.character(params$resolutions); out
}

# ============================================================================
# Clustering resolution stability: Stability across resolutions
# ============================================================================

full <- cluster_all_res(emb)
n_clusters <- sapply(full, function(x) length(unique(x)))

set.seed(1)
cell_stab <- bind_rows(lapply(seq_len(params$n_cell_subsamples), function(b) {
  idx <- sample(rownames(emb), round(params$cell_fraction * nrow(emb)))
  sub <- cluster_all_res(emb[idx, ])
  data.frame(rep = b, resolution = params$resolutions,
             ari = sapply(as.character(params$resolutions), function(r) ari(sub[[r]], full[[r]][idx])))
}))

donors <- unique(so$donor_id)
donor_stab <- bind_rows(lapply(seq_len(params$n_donor_subsamples), function(b) {
  out_d <- sample(donors, round(params$donor_fraction_left_out * length(donors)))
  idx <- colnames(so)[!(so$donor_id %in% out_d)]
  sub <- cluster_all_res(emb[idx, ])
  data.frame(rep = b, resolution = params$resolutions,
             ari = sapply(as.character(params$resolutions), function(r) ari(sub[[r]], full[[r]][idx])))
}))

sil_idx <- sample(rownames(emb), min(params$silhouette_cells, nrow(emb)))
d_sil <- dist(emb[sil_idx, ])
sil <- sapply(as.character(params$resolutions), function(r) {
  k <- as.integer(factor(full[[r]][sil_idx]))
  if (length(unique(k)) < 2) return(NA_real_)
  mean(cluster::silhouette(k, d_sil)[, "sil_width"])
})

stab <- data.frame(resolution = params$resolutions, n_clusters = as.integer(n_clusters)) |>
  left_join(cell_stab |> group_by(resolution) |> summarise(cell_ARI_median = median(ari), cell_ARI_q25 = quantile(ari, .25),
                                                           cell_ARI_q75 = quantile(ari, .75), .groups = "drop"), by = "resolution") |>
  left_join(donor_stab |> group_by(resolution) |> summarise(donor_ARI_median = median(ari), .groups = "drop"), by = "resolution") |>
  mutate(silhouette = as.numeric(sil))

best <- max(stab$cell_ARI_median)
chosen <- max(stab$resolution[stab$cell_ARI_median >= best - params$tie_tolerance & stab$n_clusters >= 2])
stab$chosen <- stab$resolution == chosen
utils::write.csv(stab, file.path(table_dir, "stability_by_resolution.csv"), row.names = FALSE)
utils::write.csv(cell_stab, file.path(table_dir, "stability_cell_subsamples.csv"), row.names = FALSE)
utils::write.csv(donor_stab, file.path(table_dir, "stability_donor_leaveout.csv"), row.names = FALSE)
datatable_compact(stab |> mutate(across(where(is.double) & !resolution, ~ round(.x, 3))),
                  caption = "Stability and separation by resolution", page_length = 12)

# ============================================================================
# Clustering resolution stability: Stability across resolutions
# ============================================================================

p_s1 <- ggplot(cell_stab, aes(factor(resolution), ari)) +
  geom_boxplot(fill = "#E8F1FA", outlier.size = 0.6) +
  geom_point(data = donor_stab |> group_by(resolution) |> summarise(ari = median(ari)), aes(factor(resolution), ari),
             colour = "#D7301F", shape = 18, size = 3.5) +
  geom_vline(xintercept = which(params$resolutions == chosen), linetype = 2, colour = "grey40") +
  coord_cartesian(ylim = c(0, 1)) + theme_classic(base_size = 12) +
  labs(title = "Reproducibility", subtitle = "Boxes: 80% cell subsamples; red: donor leave-out median; dashed: chosen",
       x = "Resolution", y = "Adjusted Rand index vs full data")
p_s2 <- ggplot(stab, aes(factor(resolution), n_clusters)) + geom_col(fill = "grey70") +
  geom_text(aes(label = n_clusters), vjust = -0.3) + theme_classic(base_size = 12) +
  labs(title = "Number of clusters", x = "Resolution", y = NULL)
p_s3 <- ggplot(stab, aes(factor(resolution), silhouette, group = 1)) + geom_line() + geom_point(size = 2) +
  theme_classic(base_size = 12) + labs(title = "Separation", x = "Resolution", y = "Mean silhouette width")
p_stab <- p_s1 | p_s2 | p_s3
print(p_stab); save_fig(p_stab, "stability_by_resolution.png", 13, 4.8)

# ============================================================================
# Clustering resolution stability: Mouse state per cluster at every resolution
# ============================================================================

pm <- read.csv(file.path(ref_dir, "ref_cnt_pairwise_markers.csv"))
lm_cnt <- read.csv(file.path(ref_dir, "ref_cnt_logmeans.csv"), row.names = 1, check.names = FALSE)
counts <- LayerData(so, layer = "counts")
norm <- counts %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(counts), 1)); dimnames(norm) <- dimnames(counts)
det_all <- Matrix::rowMeans(counts > 0)
gP <- intersect(intersect(unique(pm$human_symbol), names(det_all)[det_all >= params$min_detect]), rownames(lm_cnt))
mouse_z <- zrow(as.matrix(lm_cnt[gP, c("CNT1", "CNTt", "CNT2")]))

winner <- function(k) {
  cl_lm <- sapply(split(names(k), k), function(cc) log2(Matrix::rowMeans(norm[gP, cc, drop = FALSE]) + 1))
  if (is.null(dim(cl_lm)) || ncol(cl_lm) < 2) return(NULL)
  r <- cor(zrow(cl_lm), mouse_z, method = "spearman")
  data.frame(cluster = rownames(r), n = as.integer(table(k)[rownames(r)]),
             rho_CNT1 = r[, "CNT1"], rho_CNTt = r[, "CNTt"], rho_CNT2 = r[, "CNT2"]) |>
    mutate(best = colnames(r)[apply(r, 1, which.max)],
           margin = apply(r, 1, function(v) { s <- sort(v, decreasing = TRUE); s[1] - s[2] }),
           state = ifelse(margin >= params$assign_margin, best, "unassigned"),
           axis = rho_CNT2 - rho_CNT1,
           pct_atlas_CNT_PC = round(100 * as.numeric(tapply(so$SubclassLevel3[match(names(k), colnames(so))] == "CNT-PC", k, mean)[cluster]), 1))
}
win_all <- bind_rows(lapply(as.character(params$resolutions), function(r) {
  w <- winner(full[[r]]); if (is.null(w)) return(NULL); w$resolution <- as.numeric(r); w
}))
utils::write.csv(win_all, file.path(table_dir, "winner_labels_all_resolutions.csv"), row.names = FALSE)

by_res <- win_all |> group_by(resolution) |>
  summarise(clusters = n(),
            CNT1_clusters = sum(state == "CNT1"), CNTt_clusters = sum(state == "CNTt"),
            CNT2_clusters = sum(state == "CNT2"), unassigned_clusters = sum(state == "unassigned"),
            CNTt_nuclei = sum(n[state == "CNTt"]),
            best_CNTt_margin = suppressWarnings(max(margin[best == "CNTt"], na.rm = TRUE)), .groups = "drop") |>
  mutate(best_CNTt_margin = ifelse(is.finite(best_CNTt_margin), round(best_CNTt_margin, 3), NA))
utils::write.csv(by_res, file.path(table_dir, "states_by_resolution.csv"), row.names = FALSE)
datatable_compact(by_res, caption = "States assigned at each resolution (best_CNTt_margin = largest lead of any cluster whose best match is CNTt)", page_length = 12)

# ============================================================================
# Clustering resolution stability: Labels at the chosen resolution
# ============================================================================

k_ch <- full[[as.character(chosen)]]
so$cluster_chosen <- k_ch[colnames(so)]
win <- win_all |> filter(resolution == chosen) |> arrange(axis)

# re-check the removal rules on these clusters (reported, not applied)
chk_genes <- intersect(c("SLC12A3", "SLC8A1", "FOXI1", "ATP6V1G3"), rownames(counts))
chk <- sapply(split(colnames(so), so$cluster_chosen), function(cc) Matrix::rowMeans(counts[chk_genes, cc, drop = FALSE] > 0))
win <- win |> mutate(SLC12A3_pct = round(100 * chk["SLC12A3", cluster]), SLC8A1_pct = round(100 * chk["SLC8A1", cluster]),
                     top_donor_share = round(100 * as.numeric(tapply(so$donor_id, so$cluster_chosen, function(x) max(table(x)) / length(x))[cluster])),
                     median_UMIs = as.numeric(tapply(so$nCount_RNA, so$cluster_chosen, median)[cluster]))
utils::write.csv(win, file.path(table_dir, "chosen_resolution_labels.csv"), row.names = FALSE)
datatable_compact(win |> dplyr::select(-resolution) |> mutate(across(c(rho_CNT1, rho_CNTt, rho_CNT2, margin, axis), ~ round(.x, 2))),
                  caption = sprintf("Resolution %s: one mouse state per cluster (ordered CNT1-like to CNT2-like)", chosen), page_length = 20)

# ============================================================================
# Clustering resolution stability: Labels at the chosen resolution
# ============================================================================

um <- data.frame(Embeddings(so, "umap")[, 1:2], cluster = so$cluster_chosen, atlas = so$SubclassLevel3)
colnames(um)[1:2] <- c("UMAP_1", "UMAP_2")
um$state <- win$state[match(um$cluster, win$cluster)]
cent <- um |> group_by(cluster) |> summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
ut <- theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold"))
pa <- ggplot(um, aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = 0.15, alpha = 0.6) +
  scale_colour_manual(values = c(CNT = "#009E73", `CNT-PC` = "#E6AB02")) +
  guides(colour = guide_legend(override.aes = list(size = 3))) + ut + labs(title = "Atlas label", colour = NULL)
pb <- ggplot(um, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = 0.15, alpha = 0.6) +
  geom_label(data = cent, aes(label = cluster), colour = "black", size = 3.2, label.size = 0, fill = "white", alpha = 0.8) +
  ut + theme(legend.position = "none") + labs(title = sprintf("Clusters at resolution %s", chosen))
pc <- ggplot(um, aes(UMAP_1, UMAP_2, colour = state)) + geom_point(size = 0.15, alpha = 0.6) +
  scale_colour_manual(values = cnt_colors) + guides(colour = guide_legend(override.aes = list(size = 3))) +
  ut + labs(title = "One mouse state per cluster", colour = NULL)
p_ch <- pa | pb | pc
print(p_ch); save_fig(p_ch, "chosen_resolution_umap.png", 15, 5.5)

p_rho <- win |> dplyr::select(cluster, rho_CNT1, rho_CNTt, rho_CNT2) |>
  pivot_longer(-cluster, names_to = "mouse", values_to = "rho") |>
  mutate(mouse = factor(sub("rho_", "", mouse), c("CNT1", "CNTt", "CNT2")), cluster = factor(cluster, rev(win$cluster))) |>
  ggplot(aes(mouse, cluster, fill = rho)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  theme_classic(base_size = 12) +
  labs(title = sprintf("Resolution %s: clusters vs mouse states", chosen), x = "Mouse state", y = "Cluster", fill = "rho")
print(p_rho); save_fig(p_rho, "chosen_resolution_rho.png", 7, 4 + 0.3 * nrow(win))

# ============================================================================
# Clustering resolution stability: Summary
# ============================================================================

s_ch <- table(factor(win$state, c("CNT1", "CNTt", "CNT2", "unassigned")))
cntt_res <- by_res$resolution[by_res$CNTt_clusters > 0]
