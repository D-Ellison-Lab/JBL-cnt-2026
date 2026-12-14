# Supplemental Figure 21, step 2. Add the human and mouse whole-kidney datasets
# Paper: https://doi.org/10.64898/2026.11.13.766571

library(knitr)

# ============================================================================
# Five datasets
# ============================================================================

# Five-dataset intermediacy figures (gene level + single-cell two scores), middle population named CNTt.
#  - Mouse snRNA-seq, Xenium rep 1, Xenium rep 2: from step 1 (annotated CNT1 / CNTt / CNT2).
#  - Human: groups from the discovery algorithm (CNT1-like / both (CNTt) / CNT2-like; uncertain excluded).
#  - Mouse whole-kidney atlas: groups from the final transfer method (marker genes, 10 CCA dims, kNN-smoothed calls).
# Uses run_dataset() from step 1 (same rules and seed).
code <- readLines("supplemental/figS21/01_intermediacy_gene_level.R")
i <- grep("^# Intermediacy: Setup$", code); j <- grep("^# Intermediacy: Data$", code)[1]
params <- list(project_root = ".", min_pct = 0.10, logfc_threshold = 0.25, padj_cutoff = 0.05, n_sim = 2,
               min_group_per_unit = 15, seed = 20261110)
eval(parse(text = code[i:(j - 2)]))
knitr::opts_knit$set(root.dir = NULL); setwd(params$project_root)
out_dir <- "results/CNT_intermediacy_gene_level"; fig_dir <- file.path(out_dir, "figures")

# ---- human: discovered groups
hd <- read.csv("results/human_cntt_discovery/human_per_nucleus_call_final.csv")
hmap <- c(`CNT1-like` = "CNT1", `both (CNTt)` = "Middle", `CNT2-like` = "CNT2")
gh <- setNames(hmap[hd$call], hd$cell); gh <- gh[!is.na(gh)]
Xh <- Matrix::readMM("data/human_atlas/healthy_distal_counts.mtx"); Xh <- as(Xh, "CsparseMatrix")
g <- readLines("data/human_atlas/healthy_distal_genes.tsv"); keep <- !duplicated(g); Xh <- Xh[keep, ]; rownames(Xh) <- g[keep]
colnames(Xh) <- readLines("data/human_atlas/healthy_distal_barcodes.tsv"); Xh <- Xh[, names(gh)]
rh <- run_dataset("Human snRNA-seq", Xh, gh); rm(Xh); invisible(gc())

# ---- mouse whole-kidney atlas: transfer calls
ac <- read.csv("results/transfer_method/mouse/atlas_smoothed_calls_10dims.csv")
ga <- setNames(c(CNT1 = "CNT1", CNTt = "Middle", CNT2 = "CNT2")[ac$call], ac$cell)
Xa <- Matrix::readMM("data/mouse_atlas/normal_distal_counts.mtx"); Xa <- as(Xa, "CsparseMatrix")
g <- readLines("data/mouse_atlas/normal_distal_genes.tsv"); keep <- !duplicated(g); Xa <- Xa[keep, ]; rownames(Xa) <- g[keep]
colnames(Xa) <- readLines("data/mouse_atlas/normal_distal_barcodes.tsv"); Xa <- Xa[, names(ga)]
ra <- run_dataset("Mouse whole-kidney atlas", Xa, ga); rm(Xa); invisible(gc())

old <- readRDS(file.path(out_dir, "tables", "intermediacy_gene_and_cell_scores.rds"))
pack <- function(r) list(name = r$name, genes = r$genes, cells = r$cells, separation = r$separation, obs = r$obs, n = r$n, n_genes = r$n_genes)
res <- list(mouse = old$mouse, xen1 = old$xen1, xen2 = old$xen2, atlas = pack(ra), human = pack(rh))
saveRDS(res, file.path(out_dir, "tables", "intermediacy_five_datasets.rds"))

# ---- numbers
st <- function(r) { gt <- r$genes; cc <- r$cells; m <- cc[cc$group == "Middle", ]; b1 <- cc[cc$group == "CNT1", ]; b2 <- cc[cc$group == "CNT2", ]
  data.frame(dataset = r$name, `CNT1 / CNTt / CNT2 cells` = paste(sum(cc$group == "CNT1") * 2, sum(cc$group == "Middle"), sum(cc$group == "CNT2") * 2, sep = " / "),
             genes = nrow(gt), `% between` = round(100 * mean(gt$class == "between"), 1), `median position` = round(median(gt$position), 2),
             `% CNTt with both (k1, k2 > 0.25)` = round(100 * mean(m$k1 > 0.25 & m$k2 > 0.25), 1),
             separation = sprintf("%.2f / %.2f", r$separation[1], r$separation[2]),
             `single-cell interpretable` = ifelse(all(r$separation >= 1), "yes", "no"), check.names = FALSE) }
tab <- do.call(rbind, lapply(res, st)); write.csv(tab, file.path(out_dir, "tables", "intermediacy_five_datasets.csv"), row.names = FALSE); print(tab, row.names = FALSE)
cat("(CNT1 / CNT2 cell counts are approximate: the half used for measurement x 2)\n")

# ---- figures
lab_mid <- "CNTt"; cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00"); fs <- 15
ds <- sapply(res, `[[`, "name")
gdf <- bind_rows(lapply(res, function(r) r$genes |> mutate(dataset = r$name))) |>
  mutate(dataset = factor(dataset, ds), y = LM - L1, class = factor(class, c("between", "above both", "below both")))
p1 <- ggplot(gdf, aes(diff, y, colour = class)) +
  geom_abline(slope = 1, intercept = 0, colour = cols[["CNT2"]], linetype = 2, linewidth = 0.7) + geom_hline(yintercept = 0, colour = cols[["CNT1"]], linetype = 2, linewidth = 0.7) +
  geom_point(size = 1, alpha = 0.55) + facet_wrap(~dataset, nrow = 1, scales = "free") +
  scale_colour_manual(values = c(between = "#009E73", `above both` = "#B2182B", `below both` = "#2166AC"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + theme_bw(base_size = fs) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"), strip.text = element_text(size = fs - 1, face = "bold"), legend.text = element_text(size = fs)) +
  labs(x = "CNT2 level \u2212 CNT1 level (log2)", y = "CNTt level \u2212 CNT1 level (log2)")
ggsave(file.path(fig_dir, "gene_level_scatter_CNTt_5datasets.png"), p1, width = 21, height = 5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "gene_level_scatter_CNTt_5datasets.pdf"), p1, width = 21, height = 5, bg = "white", useDingbats = FALSE)
cdf <- bind_rows(lapply(res, function(r) r$cells |> mutate(dataset = r$name))) |> filter(group != "Simulated mix") |>
  mutate(dataset = factor(dataset, ds), group = factor(dplyr::recode(group, Middle = lab_mid), names(cols)))
set.seed(5); cdf_s <- cdf |> group_by(dataset, group) |> slice_sample(n = 1500) |> ungroup()
clip <- function(x) pmin(pmax(x, -0.75), 1.75)
p2 <- ggplot(cdf_s, aes(clip(k1), clip(k2), colour = group)) +
  annotate("rect", xmin = 0.25, xmax = 1.75, ymin = 0.25, ymax = 1.75, fill = cols[["CNTt"]], alpha = 0.06) +
  geom_point(size = 0.6, alpha = 0.4) + stat_density_2d(data = cdf |> filter(group == lab_mid), colour = "black", linewidth = 0.45, bins = 6) +
  geom_vline(xintercept = 0.25, linetype = 3, colour = "grey45") + geom_hline(yintercept = 0.25, linetype = 3, colour = "grey45") +
  scale_colour_manual(values = cols, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  facet_wrap(~dataset, nrow = 1) + coord_equal() + theme_bw(base_size = fs) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"), strip.text = element_text(size = fs - 1, face = "bold"), legend.text = element_text(size = fs)) +
  labs(x = "CNT1-gene score (1 = CNT1 level, 0 = CNT2 level)", y = "CNT2-gene score\n(0 = CNT1 level, 1 = CNT2 level)")
ggsave(file.path(fig_dir, "cell_two_scores_CNTt_5datasets.png"), p2, width = 21, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "cell_two_scores_CNTt_5datasets.pdf"), p2, width = 21, height = 5.4, bg = "white", useDingbats = FALSE)

# ---- panel B: smoothed CNT2 - CNT1 score from the final transfer (10 dims)
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv")
hs <- read.csv("results/transfer_method/human/human_smoothed_calls_10dims.csv"); sc$axis <- (hs$CNT2 - hs$CNT1)[match(sc$cell, hs$cell)]
rx <- range(sc$UMAP_1); ry <- range(sc$UMAP_2); ax_len <- 0.18 * diff(rx); ay_len <- 0.18 * diff(ry); x0 <- rx[1] - 0.08 * diff(rx); y0 <- ry[1] - 0.08 * diff(ry)
umap_axes <- list(
  annotate("segment", x = x0, xend = x0 + ax_len, y = y0, yend = y0, linewidth = 0.5, arrow = arrow(length = unit(1.3, "mm"), type = "closed")),
  annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + ay_len, linewidth = 0.5, arrow = arrow(length = unit(1.3, "mm"), type = "closed")),
  annotate("text", x = x0 + ax_len / 2, y = y0 - 0.045 * diff(ry), label = "UMAP 1", size = 2.8),
  annotate("text", x = x0 - 0.035 * diff(rx), y = y0 + ay_len / 2, label = "UMAP 2", size = 2.8, angle = 90),
  coord_cartesian(xlim = c(x0 - 0.06 * diff(rx), rx[2]), ylim = c(y0 - 0.08 * diff(ry), ry[2]), clip = "off"))
th <- theme_void(base_size = 11) + theme(legend.text = element_text(size = 8), plot.margin = margin(4, 4, 4, 8),
  aspect.ratio = diff(ry) * 1.1 / (diff(rx) * 1.1), legend.box.spacing = unit(1, "mm"), legend.margin = margin(0, 0, 0, 0))
pB <- ggplot(sc[order(abs(sc$axis)), ], aes(UMAP_1, UMAP_2, colour = axis)) + geom_point(size = 0.45, stroke = 0.15) +
  scale_colour_gradient2(low = "#0072B2", mid = "grey85", high = "#D55E00", midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("CNT1", "0", "CNT2"), name = NULL) +
  guides(colour = guide_colourbar(barwidth = unit(2.5, "mm"), barheight = unit(14, "mm"))) + umap_axes + th
o <- "results/human_atlas_CNT/confident_cnt_figures/figures/individual_umaps/umap_transfer_CNT2_minus_CNT1_final_method"
ggsave(paste0(o, ".png"), pB, width = 4.2, height = 2.7, dpi = 300, bg = "white")
ggsave(paste0(o, ".pdf"), pB, width = 4.2, height = 2.7, bg = "white", useDingbats = FALSE)
cat("done\n")
