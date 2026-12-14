# Supplemental Figure 21, step 1. Gene-level and single-cell intermediacy (mouse snRNA-seq and Xenium)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Saves intermediacy_gene_and_cell_scores.rds, reused by step 2. Step 2 also runs the setup and core-functions
# sections of this file.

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
  mouse_dir = "cnmf/full_genes",
  xenium_rep1 = "data/xen_obj.qs",
  xenium_rep2 = "data/xen_obj2.qs",
  cnt2_sublabel_rep1 = "subclass.distal.l1",
  cnt2_sublabel_rep2 = "subclass2.distal",
  cnt2_exclude_label = "CNT2-2",
  human_dir = "data/human_atlas",
  human_clusters_csv = "results/human_atlas_CNT/reanalysis/tables/final_nuclei_label_transfer.csv",
  human_cnt1 = c("2"),
  human_cnt2 = c("1", "4"),
  human_mid = c("0"),
  min_pct = 0.10,
  logfc_threshold = 0.25,
  padj_cutoff = 0.05,
  n_sim = 200,
  min_group_per_unit = 15,
  seed = 20261110
)

# ============================================================================
# Intermediacy: Setup
# ============================================================================

options(stringsAsFactors = FALSE)
project_root <- params$project_root
knitr::opts_knit$set(root.dir = project_root)
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE, fig.align = "center", dpi = 160, out.width = "100%")
out_dir <- file.path(project_root, "results", "CNT_intermediacy_gene_level")
figure_dir <- file.path(out_dir, "figures"); table_dir <- file.path(out_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE); dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
datatable_compact <- function(x, caption = NULL, page_length = 10) {
  DT::datatable(x, rownames = FALSE, caption = caption,
                options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE, dom = "tip"))
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white", useDingbats = FALSE)
}
theme_set(theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95")))
grp_cols <- c(CNT1 = "#0072B2", Middle = "#8E6BBF", CNT2 = "#D55E00", `Simulated mix` = "grey45")
pct <- function(x, d = 1) sprintf(paste0("%.", d, "f%%"), x)
cp10k <- function(counts) { n <- counts %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(counts), 1)); dimnames(n) <- dimnames(counts); n }

# ============================================================================
# Intermediacy: Why a mixture null and a single-cell check are needed
# ============================================================================

find_cnt_markers <- function(counts, c1, c2) {
  so <- CreateSeuratObject(counts[, c(c1, c2)])
  so <- NormalizeData(so, verbose = FALSE)
  Idents(so) <- factor(ifelse(colnames(so) %in% c1, "CNT1", "CNT2"), c("CNT1", "CNT2"))
  mk <- FindMarkers(so, ident.1 = "CNT1", ident.2 = "CNT2", min.pct = params$min_pct,
                    logfc.threshold = params$logfc_threshold, test.use = "wilcox", verbose = FALSE)
  mk[mk$p_val_adj < params$padj_cutoff, ]
}
lvl <- function(norm, genes, cells) log2(Matrix::rowMeans(norm[genes, cells, drop = FALSE]) + 1)
classify <- function(LM, L1, L2) {
  d <- L2 - L1; pos <- (LM - L1) / d
  data.frame(gene = names(LM), L1 = L1, L2 = L2, LM = LM, diff = d, position = pos,
             class = ifelse(pos >= 0 & pos <= 1, "between", ifelse(LM > pmax(L1, L2), "above both", "below both")))
}
gene_stats <- function(tab) c(between = 100 * mean(tab$class == "between"), above = 100 * mean(tab$class == "above both"),
                              below = 100 * mean(tab$class == "below both"), median_pos = median(tab$position))
# k1 = CNT1-gene score (1 = CNT1 level, 0 = CNT2 level); k2 = CNT2-gene score (0 = CNT1 level, 1 = CNT2 level)
cell_stats <- function(rel, k1, k2) c(mid_zone = 100 * mean(rel >= 0.25 & rel <= 0.75), sd = sd(rel),
  has_both = 100 * mean(k1 > 0.25 & k2 > 0.25),
  both_mid = 100 * mean(k1 >= 0.25 & k1 <= 0.75 & k2 >= 0.25 & k2 <= 0.75),
  neither = 100 * mean(k1 < 0.25 & k2 < 0.25),
  both_full = 100 * mean(k1 > 0.75 & k2 > 0.75))

run_dataset <- function(name, counts, group, unit = NULL, seed = params$seed) {
  set.seed(seed)
  counts <- counts[Matrix::rowSums(counts) > 0, names(group)]
  c1 <- names(group)[group == "CNT1"]; c2 <- names(group)[group == "CNT2"]; mid <- names(group)[group == "Middle"]
  A1 <- sample(c1, floor(length(c1) / 2)); B1 <- setdiff(c1, A1)
  A2 <- sample(c2, floor(length(c2) / 2)); B2 <- setdiff(c2, A2)
  mk <- find_cnt_markers(counts, A1, A2)
  norm <- cp10k(counts)
  g0 <- rownames(mk)
  L1 <- lvl(norm, g0, B1); L2 <- lvl(norm, g0, B2)
  replicated <- sign(L1 - L2) == sign(mk$avg_log2FC) & (L1 != L2)
  genes <- g0[replicated]
  up1 <- genes[mk[genes, "avg_log2FC"] > 0]; up2 <- genes[mk[genes, "avg_log2FC"] < 0]
  L1 <- L1[genes]; L2 <- L2[genes]; LM <- lvl(norm, genes, mid)
  tab <- classify(LM, L1, L2)
  # mixture: choose p so that the expected median position matches the observed one
  m1 <- Matrix::rowMeans(norm[genes, B1, drop = FALSE]); m2 <- Matrix::rowMeans(norm[genes, B2, drop = FALSE])
  grid <- seq(0, 1, by = 0.01)
  exp_med <- sapply(grid, function(p) median((log2(p * m1 + (1 - p) * m2 + 1) - L1) / (L2 - L1)))
  p_mix <- grid[which.min(abs(exp_med - median(tab$position)))]   # p = share of CNT2 cells
  # single-cell scores, z-scored on half-B CNT1 + CNT2 cells
  cells_all <- c(B1, B2, mid)
  X <- as.matrix(log1p(norm[genes, cells_all, drop = FALSE]))
  mu <- rowMeans(X[, c(B1, B2), drop = FALSE]); sdv <- apply(X[, c(B1, B2), drop = FALSE], 1, sd); sdv[sdv == 0] <- 1
  Z <- (X - mu) / sdv
  s1 <- colMeans(Z[up1, , drop = FALSE]); s2 <- colMeans(Z[up2, , drop = FALSE])
  ax <- s2 - s1
  r0 <- median(ax[B1]); r1 <- median(ax[B2]); rel <- (ax - r0) / (r1 - r0)
  k1 <- (s1 - median(s1[B2])) / (median(s1[B1]) - median(s1[B2]))   # 1 = CNT1 level, 0 = CNT2 level
  k2 <- (s2 - median(s2[B1])) / (median(s2[B2]) - median(s2[B1]))   # 0 = CNT1 level, 1 = CNT2 level
  # separation of CNT1 vs CNT2 cells on each score (difference of medians / pooled SD); < 1 = too weak to rescale
  sep <- function(s) abs(median(s[B2]) - median(s[B1])) / sqrt((var(s[B1]) + var(s[B2])) / 2)
  separation <- c(CNT1_genes = sep(s1), CNT2_genes = sep(s2))
  rm(X, Z); invisible(gc())
  sims <- t(replicate(params$n_sim, {
    k <- rbinom(1, length(mid), p_mix)
    cc <- c(sample(B1, length(mid) - k, TRUE), sample(B2, k, TRUE))
    s <- gene_stats(classify(lvl(norm, genes, cc), L1, L2))
    c(s, cell_stats(rel[cc], k1[cc], k2[cc]))
  }))
  obs <- c(gene_stats(tab), cell_stats(rel[mid], k1[mid], k2[mid]))
  # per replicate / donor (gene level, half-B CNT1/CNT2 cells of that unit)
  per_unit <- NULL
  if (!is.null(unit)) {
    u <- unit[names(group)]
    per_unit <- bind_rows(lapply(sort(unique(u)), function(x) {
      b1 <- B1[u[B1] == x]; b2 <- B2[u[B2] == x]; mm <- mid[u[mid] == x]
      if (min(length(b1), length(b2), length(mm)) < params$min_group_per_unit) return(NULL)
      t <- classify(lvl(norm, genes, mm), lvl(norm, genes, b1), lvl(norm, genes, b2))
      t <- t[is.finite(t$position), ]
      data.frame(unit = x, n_CNT1 = length(b1), n_middle = length(mm), n_CNT2 = length(b2),
                 between = 100 * mean(t$class == "between"), median_position = median(t$position))
    }))
  }
  cells_df <- data.frame(cell = cells_all, rel = rel[cells_all], k1 = k1[cells_all], k2 = k2[cells_all],
                         group = c(rep("CNT1", length(B1)), rep("CNT2", length(B2)), rep("Middle", length(mid))))
  set.seed(seed + 1)
  mix_cells <- unlist(lapply(1:20, function(i) { k <- rbinom(1, length(mid), p_mix)
    c(sample(B1, length(mid) - k, TRUE), sample(B2, k, TRUE)) }))
  cells_df <- bind_rows(cells_df, data.frame(cell = mix_cells, rel = rel[mix_cells], k1 = k1[mix_cells], k2 = k2[mix_cells],
                                             group = "Simulated mix"))
  mix_pos <- classify(lvl(norm, genes, { k <- rbinom(1, length(mid), p_mix); c(sample(B1, length(mid) - k, TRUE), sample(B2, k, TRUE)) }), L1, L2)
  list(name = name, n = c(CNT1 = length(c1), Middle = length(mid), CNT2 = length(c2)),
       n_markers = length(g0), n_genes = length(genes), n_up1 = length(up1), n_up2 = length(up2),
       genes = tab, p_mix = p_mix, obs = obs, sims = sims, cells = cells_df, mix_pos = mix_pos, per_unit = per_unit,
       separation = separation)
}

# ============================================================================
# Intermediacy: Data
# ============================================================================

md <- file.path(project_root, params$mouse_dir)
Xm <- Matrix::readMM(file.path(md, "cnt_full_counts.mtx")); Xm <- as(t(Xm), "CsparseMatrix")
rownames(Xm) <- readLines(file.path(md, "cnt_full_genes.tsv")); colnames(Xm) <- readLines(file.path(md, "cnt_full_barcodes.tsv"))
ms <- read.csv(file.path(md, "cnt_full_cell_states.csv"))
g_mouse <- setNames(dplyr::recode(ms$state, CNTt = "Middle"), ms$cell)
u_mouse <- setNames(ms$Rep, ms$cell)

# ============================================================================
# Intermediacy: Data
# ============================================================================

load_xenium <- function(path, sublabel_col) {
  x <- qs::qread(file.path(project_root, path))
  m <- x@meta.data; l3 <- as.character(m$subclass.distal.l3)
  is_cnt <- m$subclass.distal.l4 %in% "CNT" & l3 %in% c("CNT1", "CNTt", "CNT2")
  counts <- SeuratObject::LayerData(x[["Xenium"]], layer = "counts")[, is_cnt]
  sub <- setNames(as.character(m[[sublabel_col]])[is_cnt], colnames(counts))
  rm(x); invisible(gc())
  list(counts = counts, group = setNames(dplyr::recode(l3[is_cnt], CNTt = "Middle"), colnames(counts)), sub = sub)
}
xen1 <- load_xenium(params$xenium_rep1, params$cnt2_sublabel_rep1)
xen2 <- load_xenium(params$xenium_rep2, params$cnt2_sublabel_rep2)

# ============================================================================
# Intermediacy: Data
# ============================================================================

hd <- file.path(project_root, params$human_dir)
Xh <- Matrix::readMM(file.path(hd, "healthy_distal_counts.mtx")); Xh <- as(Xh, "CsparseMatrix")
hg <- readLines(file.path(hd, "healthy_distal_genes.tsv")); hobs <- read.csv(file.path(hd, "healthy_distal_obs.csv"))
keep <- !duplicated(hg); Xh <- Xh[keep, ]; rownames(Xh) <- hg[keep]; colnames(Xh) <- hobs$cell
hcl <- read.csv(file.path(project_root, params$human_clusters_csv)); hcl$cluster <- as.character(hcl$cluster)
hgrp <- with(hcl, ifelse(cluster %in% params$human_cnt1, "CNT1", ifelse(cluster %in% params$human_cnt2, "CNT2",
                                                                         ifelse(cluster %in% params$human_mid, "Middle", NA))))
g_human <- setNames(hgrp, hcl$cell); g_human <- g_human[!is.na(g_human)]
u_human <- setNames(as.character(hcl$donor), hcl$cell)
Xh_all <- Xh[, intersect(hcl$cell, colnames(Xh))]; rm(Xh)
Xh <- Xh_all[, names(g_human)]

# ============================================================================
# Intermediacy: Data
# ============================================================================

ncell <- function(g) as.integer(table(factor(g, c("CNT1", "Middle", "CNT2"))))
cc_tab <- data.frame(dataset = c("Mouse snRNA-seq", "Mouse Xenium rep 1", "Mouse Xenium rep 2", "Human snRNA-seq"),
                     `middle population` = c("CNTt", "CNTt", "CNTt", paste("cluster", paste(params$human_mid, collapse = "+"))),
                     rbind(ncell(g_mouse), ncell(xen1$group), ncell(xen2$group), ncell(g_human)), check.names = FALSE)
colnames(cc_tab)[3:5] <- c("CNT1", "Middle", "CNT2")
cc_tab$`CNT1 defined as` <- c("CNT1", "CNT1", "CNT1", paste("cluster", paste(params$human_cnt1, collapse = "+")))
cc_tab$`CNT2 defined as` <- c("CNT2", "CNT2", "CNT2", paste("clusters", paste(params$human_cnt2, collapse = "+")))
datatable_compact(cc_tab, "Cells per group", 5)

# ============================================================================
# Intermediacy: Results
# ============================================================================

res <- list(
  mouse = run_dataset("Mouse snRNA-seq", Xm, g_mouse, u_mouse),
  xen1 = run_dataset("Mouse Xenium rep 1", xen1$counts, xen1$group),
  xen2 = run_dataset("Mouse Xenium rep 2", xen2$counts, xen2$group),
  human = run_dataset("Human snRNA-seq", Xh, g_human, u_human))
saveRDS(lapply(res, function(r) r[c("name", "n", "n_genes", "genes", "p_mix", "obs", "sims", "per_unit")]),
        file.path(table_dir, "intermediacy_results.rds"))

# ============================================================================
# Intermediacy: 1. Summary across datasets
# ============================================================================

q <- function(x, p) unname(quantile(x, p))
summ <- bind_rows(lapply(res, function(r) data.frame(
  dataset = r$name, `genes tested` = r$n_genes,
  `% between` = round(r$obs[["between"]], 1),
  `% between, mix (95% range)` = sprintf("%.1f (%.1f–%.1f)", median(r$sims[, "between"]), q(r$sims[, "between"], .025), q(r$sims[, "between"], .975)),
  `% outside (above + below)` = round(r$obs[["above"]] + r$obs[["below"]], 1),
  `% outside, mix (95% range)` = sprintf("%.1f (%.1f–%.1f)", median(r$sims[, "above"] + r$sims[, "below"]),
                                         q(r$sims[, "above"] + r$sims[, "below"], .025), q(r$sims[, "above"] + r$sims[, "below"], .975)),
  `median position` = round(r$obs[["median_pos"]], 2),
  `cells in middle zone (0.25–0.75)` = pct(r$obs[["mid_zone"]]),
  `middle zone, mix (95% range)` = sprintf("%.1f%% (%.1f–%.1f)", median(r$sims[, "mid_zone"]), q(r$sims[, "mid_zone"], .025), q(r$sims[, "mid_zone"], .975)),
  `cell SD` = round(r$obs[["sd"]], 2),
  `cell SD, mix (95% range)` = sprintf("%.2f (%.2f–%.2f)", median(r$sims[, "sd"]), q(r$sims[, "sd"], .025), q(r$sims[, "sd"], .975)),
  check.names = FALSE)))
verdict <- bind_rows(lapply(res, function(r) {
  out <- r$sims[, "above"] + r$sims[, "below"]
  data.frame(dataset = r$name,
             intermediate_cells = r$obs[["mid_zone"]] > q(r$sims[, "mid_zone"], .975) & r$obs[["sd"]] < q(r$sims[, "sd"], .025),
             own_features = (r$obs[["above"]] + r$obs[["below"]]) > q(out, .975))
}))
summ <- summ |> left_join(verdict |> transmute(dataset, `individually intermediate?` = ifelse(intermediate_cells, "yes", "no"),
                                               `own features beyond CNT1–CNT2?` = ifelse(own_features, "yes", "no")), by = "dataset")
write.csv(summ, file.path(table_dir, "summary.csv"), row.names = FALSE)
datatable_compact(summ, "Observed values vs a simulated mix of CNT1 and CNT2 cells (same size, matched median position)", 5)

# ============================================================================
# Intermediacy: 1. Summary across datasets
# ============================================================================

o <- function(k, s) res[[k]]$obs[[s]]
sent <- function(k) {
  r <- res[[k]]; v <- verdict[verdict$dataset == r$name, ]
  sprintf("%s: %s of %d genes between (median position %.2f); %s of cells in the middle zone vs %.1f%% for a mix; %s",
          r$name, pct(o(k, "between")), r$n_genes, o(k, "median_pos"), pct(o(k, "mid_zone")), median(r$sims[, "mid_zone"]),
          if (v$intermediate_cells) "**individually intermediate**" else "**not distinguishable from a mix at the single-cell level**")
}

# ============================================================================
# Intermediacy: 2. Gene level: where each gene puts the middle population
# ============================================================================

gdf <- bind_rows(lapply(res, function(r) r$genes |> mutate(dataset = r$name))) |>
  mutate(dataset = factor(dataset, sapply(res, `[[`, "name")), y = LM - L1,
         class = factor(class, c("between", "above both", "below both")))
p <- ggplot(gdf, aes(diff, y, colour = class)) +
  geom_abline(slope = 1, intercept = 0, colour = grp_cols[["CNT2"]], linetype = 2) +
  geom_hline(yintercept = 0, colour = grp_cols[["CNT1"]], linetype = 2) +
  geom_point(size = 0.6, alpha = 0.5) + facet_wrap(~dataset, nrow = 1, scales = "free") +
  scale_colour_manual(values = c(between = "#8E6BBF", `above both` = "#B2182B", `below both` = "#2166AC"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(x = "CNT2 level − CNT1 level (log2)", y = "Middle level − CNT1 level (log2)",
       subtitle = "Each dot is a gene. Blue dashed line = CNT1 level; orange dashed line = CNT2 level. Between the lines = intermediate.")
save_fig(p, "gene_level_scatter", 14, 4.4); p

# ============================================================================
# Intermediacy: 2. Gene level: where each gene puts the middle population
# ============================================================================

pdf_ <- bind_rows(lapply(res, function(r) bind_rows(
  data.frame(dataset = r$name, position = r$genes$position, what = "Observed middle"),
  data.frame(dataset = r$name, position = r$mix_pos$position, what = "Simulated mix")))) |>
  mutate(dataset = factor(dataset, sapply(res, `[[`, "name")))
p <- ggplot(pdf_, aes(pmin(pmax(position, -0.75), 1.75), fill = what, colour = what)) +
  annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_density(alpha = 0.3, adjust = 0.8) + facet_wrap(~dataset, nrow = 1, scales = "free_y") +
  geom_vline(xintercept = 0, colour = grp_cols[["CNT1"]], linetype = 2) +
  geom_vline(xintercept = 1, colour = grp_cols[["CNT2"]], linetype = 2) +
  scale_fill_manual(values = c(`Observed middle` = "#8E6BBF", `Simulated mix` = "grey45"), name = NULL) +
  scale_colour_manual(values = c(`Observed middle` = "#8E6BBF", `Simulated mix` = "grey45"), name = NULL) +
  labs(x = "Relative position per gene (0 = CNT1 level, 1 = CNT2 level; clipped at −0.75 and 1.75)", y = "Density")
save_fig(p, "gene_position_density", 14, 4); p

# ============================================================================
# Intermediacy: 2. Gene level: where each gene puts the middle population
# ============================================================================

gt <- bind_rows(lapply(res, function(r) data.frame(dataset = r$name, `CNT1 vs CNT2 genes (half A)` = r$n_markers,
  `kept (direction confirmed in half B)` = r$n_genes, `CNT1-up` = r$n_up1, `CNT2-up` = r$n_up2,
  `% between` = round(r$obs[["between"]], 1), `% above both` = round(r$obs[["above"]], 1),
  `% below both` = round(r$obs[["below"]], 1), `median position` = round(r$obs[["median_pos"]], 2),
  `IQR of position` = sprintf("%.2f–%.2f", quantile(r$genes$position, .25), quantile(r$genes$position, .75)),
  `CNT2 share in matched mix` = r$p_mix, check.names = FALSE)))
write.csv(gt, file.path(table_dir, "gene_level.csv"), row.names = FALSE)
write.csv(gdf, file.path(table_dir, "gene_positions_all.csv"), row.names = FALSE)
datatable_compact(gt, "Gene-level results", 5)

# ============================================================================
# Intermediacy: 3. Single cells: are middle cells themselves midway?
# ============================================================================

cdf <- bind_rows(lapply(res, function(r) r$cells |> mutate(dataset = r$name))) |>
  mutate(dataset = factor(dataset, sapply(res, `[[`, "name")), group = factor(group, names(grp_cols)))
p <- ggplot(cdf, aes(pmin(pmax(rel, -1.5), 2.5), colour = group, fill = group)) +
  geom_density(alpha = 0.12, adjust = 1) + facet_wrap(~dataset, nrow = 1, scales = "free_y") +
  geom_vline(xintercept = c(0.25, 0.75), colour = "grey60", linetype = 3) +
  scale_colour_manual(values = grp_cols, name = NULL) + scale_fill_manual(values = grp_cols, name = NULL) +
  labs(x = "Per-cell CNT2 − CNT1 gene score, rescaled (CNT1 median = 0, CNT2 median = 1; clipped)", y = "Density",
       subtitle = "Dotted lines: the 'middle zone' (0.25–0.75). Grey: cells drawn as a simulated mix of CNT1 and CNT2.")
save_fig(p, "cell_level_density", 14, 4.4); p

# ============================================================================
# Intermediacy: 3. Single cells: are middle cells themselves midway?
# ============================================================================

sdf <- bind_rows(lapply(res, function(r) data.frame(dataset = r$name, mid_zone = r$sims[, "mid_zone"], sd = r$sims[, "sd"]))) |>
  mutate(dataset = factor(dataset, sapply(res, `[[`, "name")))
odf <- bind_rows(lapply(res, function(r) data.frame(dataset = r$name, mid_zone = r$obs[["mid_zone"]], sd = r$obs[["sd"]]))) |>
  mutate(dataset = factor(dataset, sapply(res, `[[`, "name")))
pa <- ggplot(sdf, aes(mid_zone)) + geom_histogram(bins = 30, fill = "grey70") +
  geom_vline(data = odf, aes(xintercept = mid_zone), colour = "#8E6BBF", linewidth = 1.2) +
  facet_wrap(~dataset, nrow = 1, scales = "free") + labs(x = "% of cells in the middle zone", y = "Simulated mixes",
                                                         subtitle = "Grey: simulated mixes; purple line: observed middle population")
pb <- ggplot(sdf, aes(sd)) + geom_histogram(bins = 30, fill = "grey70") +
  geom_vline(data = odf, aes(xintercept = sd), colour = "#8E6BBF", linewidth = 1.2) +
  facet_wrap(~dataset, nrow = 1, scales = "free") + labs(x = "Spread of per-cell scores (SD)", y = "Simulated mixes")
p <- pa / pb; save_fig(p, "cell_level_vs_mix", 14, 7); p

# ============================================================================
# Intermediacy: 3b. Does each middle cell carry both CNT1 and CNT2 features?
# ============================================================================

tdf <- cdf |> filter(group %in% c("CNT1", "Middle", "CNT2", "Simulated mix"))
set.seed(5)
tdf_s <- tdf |> group_by(dataset, group) |> slice_sample(n = 1500, replace = FALSE) |> ungroup()
clip <- function(x) pmin(pmax(x, -0.75), 1.75)
p <- ggplot(tdf_s |> filter(group != "Simulated mix"), aes(clip(k1), clip(k2), colour = group)) +
  annotate("rect", xmin = 0.25, xmax = 1.75, ymin = 0.25, ymax = 1.75, fill = "#8E6BBF", alpha = 0.06) +
  geom_point(size = 0.35, alpha = 0.35) +
  stat_density_2d(data = tdf |> filter(group == "Middle"), colour = "black", linewidth = 0.35, bins = 6) +
  geom_vline(xintercept = 0.25, linetype = 3, colour = "grey50") + geom_hline(yintercept = 0.25, linetype = 3, colour = "grey50") +
  scale_colour_manual(values = grp_cols, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  facet_wrap(~dataset, nrow = 1) + coord_equal() +
  labs(x = "CNT1-gene score (1 = CNT1 level, 0 = CNT2 level)", y = "CNT2-gene score (0 = CNT1 level, 1 = CNT2 level)",
       subtitle = "Shaded: 'has both' (both scores > 0.25). Black contours: middle cells. Bottom-left corner: 'neither'. Up to 1,500 cells per group shown; clipped.")
save_fig(p, "cell_two_scores", 14, 4.6); p

# ============================================================================
# Intermediacy: 3b. Does each middle cell carry both CNT1 and CNT2 features?
# ============================================================================

two <- bind_rows(lapply(res, function(r) {
  f <- function(s) sprintf("%.1f%% (%.1f–%.1f)", r$obs[[s]], q(r$sims[, s], .025), q(r$sims[, s], .975))
  ok <- all(r$separation >= 1)
  data.frame(dataset = r$name,
             `separation CNT1 genes / CNT2 genes` = sprintf("%.2f / %.2f", r$separation[[1]], r$separation[[2]]),
             `has both: observed (mix 95% range)` = f("has_both"),
             `both midway` = f("both_mid"), `both at full strength` = f("both_full"), neither = f("neither"),
             `carries both?` = if (!ok) "not interpretable" else ifelse(r$obs[["has_both"]] > q(r$sims[, "has_both"], .975), "yes", "no"),
             check.names = FALSE)
}))
write.csv(two, file.path(table_dir, "two_score_classes.csv"), row.names = FALSE)
datatable_compact(two, "Middle cells by class, observed vs simulated mixes of CNT1 and CNT2 cells", 5)
two_v <- setNames(two$`carries both?`, two$dataset)

# ============================================================================
# Intermediacy: 3b. Does each middle cell carry both CNT1 and CNT2 features?
# ============================================================================

ts <- function(k) { r <- res[[k]]
  sprintf("%s: %s of middle cells have both (mix %.1f–%.1f%%); %s both midway; %s neither",
          r$name, pct(r$obs[["has_both"]]), q(r$sims[, "has_both"], .025), q(r$sims[, "has_both"], .975),
          pct(r$obs[["both_mid"]]), pct(r$obs[["neither"]])) }

# ============================================================================
# Intermediacy: 4. Replicates and donors
# ============================================================================

pu <- bind_rows(lapply(res[c("mouse", "human")], function(r) if (!is.null(r$per_unit)) r$per_unit |> mutate(dataset = r$name)))
write.csv(pu, file.path(table_dir, "per_replicate_or_donor.csv"), row.names = FALSE)
pu_m <- pu |> filter(dataset == "Mouse snRNA-seq"); pu_h <- pu |> filter(dataset == "Human snRNA-seq")
datatable_compact(pu |> mutate(across(c(between, median_position), ~ round(.x, 2))) |> dplyr::select(dataset, everything()),
                  sprintf("Gene-level test per mouse replicate and per human donor (≥ %d cells in each group, half-B CNT1/CNT2 cells)", params$min_group_per_unit), 15)

# ============================================================================
# Intermediacy: 5. Sensitivity checks
# ============================================================================

x1s <- xen1$group[!(xen1$sub[names(xen1$group)] %in% params$cnt2_exclude_label)]
x2s <- xen2$group[!(xen2$sub[names(xen2$group)] %in% params$cnt2_exclude_label)]
h5 <- with(hcl, setNames(ifelse(cluster %in% params$human_cnt1, "CNT1", ifelse(cluster %in% params$human_cnt2, "CNT2",
                                                                               ifelse(cluster == "5", "Middle", NA))), cell)); h5 <- h5[!is.na(h5)]
h05 <- with(hcl, setNames(ifelse(cluster %in% params$human_cnt1, "CNT1", ifelse(cluster %in% params$human_cnt2, "CNT2",
                                                                                ifelse(cluster %in% c("0", "5"), "Middle", NA))), cell)); h05 <- h05[!is.na(h05)]
sens <- list(
  run_dataset("Xenium rep 1, without CNT2-2", xen1$counts, x1s),
  run_dataset("Xenium rep 2, without CNT2-2", xen2$counts, x2s),
  run_dataset("Human, middle = cluster 5", Xh_all[, names(h5)], h5),
  run_dataset("Human, middle = clusters 0 + 5", Xh_all[, names(h05)], h05),
  run_dataset("Mouse snRNA-seq, different random split", Xm, g_mouse, seed = params$seed + 99),
  run_dataset("Human, different random split", Xh, g_human, seed = params$seed + 99))
sens_tab <- bind_rows(lapply(sens, function(r) data.frame(variant = r$name, `genes` = r$n_genes,
  `% between` = round(r$obs[["between"]], 1), `% outside` = round(r$obs[["above"]] + r$obs[["below"]], 1),
  `% outside, mix 97.5%` = round(q(r$sims[, "above"] + r$sims[, "below"], .975), 1),
  `median position` = round(r$obs[["median_pos"]], 2), `middle zone` = round(r$obs[["mid_zone"]], 1),
  `middle zone, mix 97.5%` = round(q(r$sims[, "mid_zone"], .975), 1), `cell SD` = round(r$obs[["sd"]], 2),
  `cell SD, mix 2.5%` = round(q(r$sims[, "sd"], .025), 2),
  `individually intermediate?` = ifelse(r$obs[["mid_zone"]] > q(r$sims[, "mid_zone"], .975) & r$obs[["sd"]] < q(r$sims[, "sd"], .025), "yes", "no"),
  `% has both` = round(r$obs[["has_both"]], 1), `% has both, mix 97.5%` = round(q(r$sims[, "has_both"], .975), 1),
  `% neither` = round(r$obs[["neither"]], 1),
  `carries both?` = ifelse(r$obs[["has_both"]] > q(r$sims[, "has_both"], .975), "yes", "no"),
  check.names = FALSE)))
write.csv(sens_tab, file.path(table_dir, "sensitivity.csv"), row.names = FALSE)
datatable_compact(sens_tab, "Sensitivity analyses", 10)

# ============================================================================
# Intermediacy: Conclusion
# ============================================================================

yes_int <- verdict$dataset[verdict$intermediate_cells]; no_int <- verdict$dataset[!verdict$intermediate_cells]
yes_own <- verdict$dataset[verdict$own_features]
