# Step 1. Human CNTt discovery (two program scores, Gaussian mixture) and mouse positive control
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Calls gmm_select.py; then run gmm_grouped_posterior.py on each output prefix. Used by Supplemental Fig. 17.

library(Seurat)
library(Matrix)
library(dplyr)
library(ggplot2)
library(patchwork)

# ============================================================================
# Discovery
# ============================================================================

# Human CNTt discovery: nuclei with both CNT1 and CNT2 characteristics, found without clusters.
# Rules fixed in advance:
#  1. Ends: nuclei in the bottom / top q (main 15%; sensitivity 10%, 20%) of the smoothed CNT2-CNT1 transfer score
#     (10-dim marker transfer, kNN k = 30). Only the ends are labeled; the middle is not.
#  2. End-specific genes: half-split of the ends (half A: Wilcoxon DE, padj < 0.05, |log2FC| >= 0.25, min.pct 0.10;
#     half B: direction confirmed and levels measured). All genes of the dataset (human: all human genes).
#  3. Two scores per nucleus: CNT1-end program (1 = CNT1-end level, 0 = CNT2-end level) and CNT2-end program
#     (1 = CNT2-end level, 0 = CNT1-end level); mean z-scores rescaled by half-B end medians; kNN-smoothed (k = 30).
#  4. Discovery: Gaussian mixture (1-5 components) on the two smoothed scores, K by BIC. A component whose mean has
#     BOTH scores in [0.25, 0.75] is the "both characteristics" (CNTt) component; nuclei join with posterior >= 0.8.
#  5. Positive control: identical pipeline on CALB1-INTACT VEH CNT using held-out (VEH1<->VEH2) transfer scores.
out <- "results/human_cntt_discovery"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
py <- "python"; K <- 30; set.seed(20261110)
STATES <- c("CNT1", "CNTt", "CNT2")
cp10k <- function(m) { n <- m %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(m), 1)); dimnames(n) <- dimnames(m); n }
knn_idx <- function(emb) FindNeighbors(emb, k.param = K + 1, return.neighbor = TRUE, verbose = FALSE)@nn.idx
smooth_vec <- function(v, idx) rowMeans(matrix(v[idx], nrow = nrow(idx)))

two_scores <- function(counts, axis, idx, q, seed = 1) {
  set.seed(seed); cells <- names(axis)
  e1 <- cells[axis <= quantile(axis, q)]; e2 <- cells[axis >= quantile(axis, 1 - q)]
  A1 <- sample(e1, floor(length(e1) / 2)); B1 <- setdiff(e1, A1); A2 <- sample(e2, floor(length(e2) / 2)); B2 <- setdiff(e2, A2)
  hs <- CreateSeuratObject(counts[, c(A1, A2)]); hs <- NormalizeData(hs, verbose = FALSE)
  Idents(hs) <- factor(ifelse(colnames(hs) %in% A1, "E1", "E2"))
  mk <- FindMarkers(hs, ident.1 = "E1", ident.2 = "E2", min.pct = 0.10, logfc.threshold = 0.25, verbose = FALSE)
  mk <- mk[mk$p_val_adj < 0.05, ]
  nm <- cp10k(counts[rownames(mk), ]); L1 <- Matrix::rowMeans(nm[, B1]); L2 <- Matrix::rowMeans(nm[, B2])
  ok <- sign(log2(L1 + 1) - log2(L2 + 1)) == sign(mk$avg_log2FC) & L1 != L2
  up1 <- rownames(mk)[ok & mk$avg_log2FC > 0]; up2 <- rownames(mk)[ok & mk$avg_log2FC < 0]
  Xl <- as.matrix(log1p(nm[c(up1, up2), cells])); mu <- rowMeans(Xl[, c(B1, B2)]); sdv <- apply(Xl[, c(B1, B2)], 1, sd); sdv[sdv == 0] <- 1
  Z <- (Xl - mu) / sdv; s1 <- colMeans(Z[up1, , drop = FALSE]); s2 <- colMeans(Z[up2, , drop = FALSE])
  k1 <- (s1 - median(s1[B2])) / (median(s1[B1]) - median(s1[B2])); k2 <- (s2 - median(s2[B1])) / (median(s2[B2]) - median(s2[B1]))
  sep <- function(v) abs(median(v[B2]) - median(v[B1])) / sqrt((var(v[B1]) + var(v[B2])) / 2)
  list(k1 = setNames(smooth_vec(k1[cells], idx), cells), k2 = setNames(smooth_vec(k2[cells], idx), cells),
       raw_k1 = k1, raw_k2 = k2, up1 = up1, up2 = up2, ends = c(e1 = length(e1), e2 = length(e2)), separation = c(sep(s1), sep(s2)))
}
discover <- function(ts, tag) {
  f <- file.path(out, paste0(tag, "_scores.csv")); write.csv(data.frame(cell = names(ts$k1), k1 = ts$k1, k2 = ts$k2), f, row.names = FALSE)
  system2(py, c("-I", "data_preparation/human_cntt_discovery/gmm_select.py", f, file.path(out, tag)), stdout = file.path(out, paste0(tag, "_gmm.log")))
  comp <- read.csv(file.path(out, paste0(tag, "_components.csv"))); asg <- read.csv(file.path(out, paste0(tag, "_assign.csv")))
  comp$both <- comp$mean_k1 >= 0.25 & comp$mean_k1 <= 0.75 & comp$mean_k2 >= 0.25 & comp$mean_k2 <= 0.75
  comp$name <- ifelse(comp$both, "both (CNTt)", ifelse(comp$mean_k1 > comp$mean_k2, "CNT1-like", "CNT2-like"))
  asg$name <- comp$name[match(asg$comp, comp$comp)]; asg$call <- ifelse(asg$maxpost >= 0.8, asg$name, "uncertain")
  rownames(asg) <- asg$cell
  simple <- ifelse(ts$k1 >= 0.25 & ts$k1 <= 0.75 & ts$k2 >= 0.25 & ts$k2 <= 0.75, "both (CNTt)", "other")
  list(comp = comp, asg = asg, simple = setNames(simple, names(ts$k1)), bic = read.csv(file.path(out, paste0(tag, "_bic.csv"))))
}

# ================= human =================
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv"); hcells <- sc$cell
he <- readRDS("results/transfer_method/human/cache/human_embedding.rds")[hcells, 1:17]; hidx <- knn_idx(he)
S <- readRDS("results/transfer_method/human/cache/scores_human_allVEH.rds")$S[["10"]][hcells, ]
haxis <- setNames(smooth_vec(S[, "CNT2"], hidx) - smooth_vec(S[, "CNT1"], hidx), hcells)
X <- Matrix::readMM("data/human_atlas/healthy_distal_counts.mtx"); X <- as(X, "CsparseMatrix")
g <- readLines("data/human_atlas/healthy_distal_genes.tsv"); keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]
colnames(X) <- readLines("data/human_atlas/healthy_distal_barcodes.tsv"); X <- X[, hcells]; X <- X[Matrix::rowSums(X) > 0, ]
H <- lapply(c(q15 = 0.15, q10 = 0.10, q20 = 0.20), function(q) two_scores(X, haxis, hidx, q))
HD <- lapply(names(H), function(n) discover(H[[n]], paste0("human_", n))); names(HD) <- names(H)
saveRDS(list(H = H, HD = HD, axis = haxis), file.path(out, "human_results.rds"))

# ================= mouse positive control =================
R <- Matrix::readMM("cnmf/full_genes/cnt_full_counts.mtx"); R <- as(t(R), "CsparseMatrix")
rownames(R) <- readLines("cnmf/full_genes/cnt_full_genes.tsv"); colnames(R) <- readLines("cnmf/full_genes/cnt_full_barcodes.tsv")
rs <- read.csv("cnmf/full_genes/cnt_full_cell_states.csv"); rstate <- setNames(rs$state, rs$cell)
remb <- readRDS("results/transfer_method/veh_cnt_integrated_cca_1to30.rds")[colnames(R), 1:17]; ridx <- knn_idx(remb)
Sm <- rbind(readRDS("results/transfer_method/mouse/cache/scores_ctrl_VEH1_to_VEH2.rds")$S[["10"]],
            readRDS("results/transfer_method/mouse/cache/scores_ctrl_VEH2_to_VEH1.rds")$S[["10"]])[colnames(R), ]
maxis <- setNames(smooth_vec(Sm[, "CNT2"], ridx) - smooth_vec(Sm[, "CNT1"], ridx), colnames(R))
M <- two_scores(R, maxis, ridx, 0.15); MD <- discover(M, "mouse_q15")
saveRDS(list(M = M, MD = MD, axis = maxis), file.path(out, "mouse_control_results.rds"))

# ================= summaries =================
summ <- function(D, ts, label) {
  tab <- round(100 * prop.table(table(factor(D$asg$call, c("CNT1-like", "both (CNTt)", "CNT2-like", "uncertain")))), 1)
  data.frame(run = label, `best K (BIC)` = nrow(D$comp), `component means (k1, k2; weight)` = paste(sprintf("%s (%.2f, %.2f; %.0f%%)", D$comp$name, D$comp$mean_k1, D$comp$mean_k2, 100 * D$comp$weight), collapse = " | "),
             `% CNT1-like` = tab[[1]], `% both (CNTt)` = tab[[2]], `% CNT2-like` = tab[[3]], `% uncertain` = tab[[4]],
             `% both, simple rule` = round(100 * mean(D$simple == "both (CNTt)"), 1),
             `genes CNT1-end / CNT2-end` = paste(length(ts$up1), length(ts$up2), sep = " / "),
             separation = sprintf("%.2f / %.2f", ts$separation[1], ts$separation[2]), check.names = FALSE)
}
st <- bind_rows(summ(HD$q15, H$q15, "Human, ends 15% (main)"), summ(HD$q10, H$q10, "Human, ends 10%"), summ(HD$q20, H$q20, "Human, ends 20%"),
                summ(MD, M, "Mouse VEH positive control, ends 15%"))
write.csv(st, file.path(out, "summary.csv"), row.names = FALSE); print(st)
pc <- table(annotation = factor(rstate[MD$asg$cell], STATES), discovered = factor(MD$asg$call, c("CNT1-like", "both (CNTt)", "CNT2-like", "uncertain")))
pcs <- table(annotation = factor(rstate[names(MD$simple)], STATES), simple_rule = MD$simple)
capture.output(print(pc), print(round(100 * prop.table(pc, 1), 1)), print(pcs), file = file.path(out, "mouse_positive_control_crosstab.txt"))
print(pc); print(round(100 * prop.table(pc, 1), 1)); print(pcs)
hx <- table(report = sc$state, discovered = factor(HD$q15$asg[hcells, "call"], c("CNT1-like", "both (CNTt)", "CNT2-like", "uncertain")))
print(round(100 * prop.table(hx, 1), 1))
writeLines(c(paste("CNT1-end genes:", paste(head(H$q15$up1, 40), collapse = ", ")), paste("CNT2-end genes:", paste(head(H$q15$up2, 40), collapse = ", "))),
           file.path(out, "human_end_genes_top40.txt"))
write.csv(data.frame(cell = hcells, k1 = H$q15$k1[hcells], k2 = H$q15$k2[hcells], HD$q15$asg[hcells, c("comp", "maxpost", "call")], simple = HD$q15$simple[hcells]),
          file.path(out, "human_per_nucleus_discovery.csv"), row.names = FALSE)

# ================= figures =================
callcols <- c(`CNT1-like` = "#0072B2", `both (CNTt)` = "#009E73", `CNT2-like` = "#D55E00", uncertain = "grey80")
sp <- function(ts, D, title, sub_n = 6000) {
  d <- data.frame(k1 = ts$k1, k2 = ts$k2, call = factor(D$asg[names(ts$k1), "call"], names(callcols)))
  set.seed(2); d <- d[sample(nrow(d), min(sub_n, nrow(d))), ]
  ggplot(d, aes(k1, k2, colour = call)) + annotate("rect", xmin = 0.25, xmax = 0.75, ymin = 0.25, ymax = 0.75, fill = NA, colour = "black", linetype = 2) +
    geom_point(size = 0.5, alpha = 0.5) + geom_point(data = D$comp, aes(mean_k1, mean_k2), inherit.aes = FALSE, shape = 4, size = 5, stroke = 1.5) +
    scale_colour_manual(values = callcols, drop = FALSE, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
    coord_equal() + theme_bw(base_size = 14) +
    labs(x = "CNT1-end program (1 = CNT1-end level)", y = "CNT2-end program (1 = CNT2-end level)", title = title,
         subtitle = sprintf("Gaussian mixture, K = %d by BIC (X = component centres); dashed box = both 0.25-0.75", nrow(D$comp)))
}
um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
hd <- data.frame(UMAP_1 = sc$UMAP_1, UMAP_2 = sc$UMAP_2, call = factor(HD$q15$asg[hcells, "call"], names(callcols)))
hd$is <- hd$call == "both (CNTt)"
pu1 <- ggplot(hd[order(hd$call != "uncertain"), ], aes(UMAP_1, UMAP_2, colour = call)) + geom_point(size = 0.35) +
  scale_colour_manual(values = callcols, drop = FALSE, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "Discovered groups")
pu2 <- ggplot(hd[order(hd$is), ], aes(UMAP_1, UMAP_2, colour = is)) + geom_point(size = 0.35) +
  scale_colour_manual(values = c(`FALSE` = "grey88", `TRUE` = "#009E73"), labels = c("other", "human CNTt (both)"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = sprintf("Human CNTt: %.0f%% of nuclei", 100 * mean(hd$is)))
p <- (sp(H$q15, HD$q15, "Human confident CNT") | pu1 | pu2) + plot_layout(widths = c(1.1, 1, 1))
ggsave(file.path(out, "human_cntt_discovery.png"), p, width = 20, height = 6.5, dpi = 230, bg = "white")
ggsave(file.path(out, "human_cntt_discovery.pdf"), p, width = 20, height = 6.5, bg = "white", useDingbats = FALSE)
pm <- sp(M, MD, "Mouse VEH positive control") +
  (as.data.frame(round(100 * prop.table(pc, 1), 1)) |> ggplot(aes(discovered, annotation, fill = Freq)) + geom_tile(colour = "white") +
     geom_text(aes(label = sprintf("%.0f%%", Freq)), size = 4.5) + scale_fill_gradient(low = "white", high = "#009E73", limits = c(0, 100), guide = "none") +
     scale_y_discrete(limits = rev) + theme_classic(base_size = 14) + theme(axis.text.x = element_text(angle = 25, hjust = 1)) +
     labs(x = "Discovered (mixture model)", y = "Annotation", title = "% of each annotated state"))
ggsave(file.path(out, "mouse_positive_control.png"), pm, width = 14, height = 6.5, dpi = 230, bg = "white")
cat("done\n")
