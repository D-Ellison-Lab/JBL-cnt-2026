# Transfer method functions (sourced by the transfer scripts)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#

library(Seurat)
library(Matrix)
library(dplyr)

# ============================================================================
# Functions
# ============================================================================

# Strict CNT1 / CNTt / CNT2 transfer method (no clustering). Rules fixed before running:
#  1. Features: reference pairwise markers (CNT1 vs CNTt, CNTt vs CNT2, CNT1 vs CNT2; Wilcoxon, padj < 0.05,
#     |log2FC| >= 0.25, min.pct 0.10), computed on the reference given, restricted to genes detected in >= 5% of query units.
#  2. Dimension consensus: Seurat CCA label transfer at 10, 20 and 30 dims; the same top state at all three.
#  3. Method agreement: Seurat call must equal the correlation call (Spearman correlation of each query unit's
#     gene-centered log expression with the z-scored reference pseudo-bulk profiles of the three states).
#  4. Confidence: Seurat top score >= 0.5 at every dims, and correlation winner beats runner-up by >= 0.05.
#     Anything failing 2-4 = "uncertain".
#  5. Tracks: (i) single nuclei; (i-s) single nuclei with kNN smoothing (k = 30) of all scores before rules 2-4;
#     (ii) metacells (~20 units, built within donor/sample and, for the reference, within state x replicate,
#     by k-means on the embedding), counts summed, rules 1-4 applied to metacells.
STATES <- c("CNT1", "CNTt", "CNT2")
cp10k <- function(m) { n <- m %*% Diagonal(x = 1e4 / pmax(Matrix::colSums(m), 1)); dimnames(n) <- dimnames(m); n }

ref_markers <- function(R, state) {
  so <- CreateSeuratObject(R); so <- NormalizeData(so, verbose = FALSE); Idents(so) <- factor(state[colnames(R)], STATES)
  pr <- list(c("CNT1", "CNTt"), c("CNTt", "CNT2"), c("CNT1", "CNT2"))
  unique(unlist(lapply(pr, function(p) { m <- FindMarkers(so, ident.1 = p[1], ident.2 = p[2], min.pct = 0.10, logfc.threshold = 0.25, verbose = FALSE)
    rownames(m)[m$p_val_adj < 0.05] })))
}

# k-means metacells within groups; returns list(counts = summed matrix, members = list, group = vector)
make_metacells <- function(counts, emb, group, size = 20, seed = 1) {
  set.seed(seed); ids <- character(0); mem <- list()
  for (g in unique(group)) {
    cc <- names(group)[group == g]; k <- max(1, round(length(cc) / size))
    cl <- if (k == 1) rep(1, length(cc)) else kmeans(emb[cc, , drop = FALSE], centers = k, iter.max = 50, nstart = 3)$cluster
    for (j in unique(cl)) { id <- paste0("mc_", gsub("[^A-Za-z0-9]", "", g), "_", j); mem[[id]] <- cc[cl == j] }
  }
  M <- sapply(mem, function(cc) Matrix::rowSums(counts[, cc, drop = FALSE]))
  M <- as(M, "CsparseMatrix"); rownames(M) <- rownames(counts)
  list(counts = M, members = mem, group = setNames(sapply(names(mem), function(id) group[mem[[id]][1]]), names(mem)))
}

seurat_scores <- function(Rc, rstate, Qc, feats, dims) {
  rso <- CreateSeuratObject(Rc[feats, ], meta.data = data.frame(state = rstate[colnames(Rc)], row.names = colnames(Rc))); rso <- NormalizeData(rso, verbose = FALSE)
  qso <- CreateSeuratObject(Qc[feats, ]); qso <- NormalizeData(qso, verbose = FALSE)
  kf <- min(200, ncol(Qc) - 1, ncol(Rc) - 1)
  a <- FindTransferAnchors(reference = rso, query = qso, features = feats, reduction = "cca", dims = 1:dims, k.filter = kf, verbose = FALSE)
  kw <- min(50, max(5, nrow(a@anchors) %/% 4))
  p <- TransferData(anchorset = a, refdata = rso$state, weight.reduction = "cca", dims = 1:dims, k.weight = kw, verbose = FALSE)
  S <- as.matrix(p[colnames(Qc), paste0("prediction.score.", STATES)]); colnames(S) <- STATES; S
}
cor_scores <- function(Rc, rstate, Qc, feats) {
  Rn <- cp10k(Rc[feats, ]); ref <- sapply(STATES, function(s) log2(Matrix::rowMeans(Rn[, names(rstate)[rstate == s], drop = FALSE]) + 1))
  refz <- t(scale(t(ref))); refz[!is.finite(refz)] <- 0
  Ql <- as.matrix(log1p(cp10k(Qc[feats, ]))); Ql <- Ql - rowMeans(Ql)
  C <- cor(Ql, refz, method = "spearman"); C[!is.finite(C)] <- 0; colnames(C) <- STATES; C
}
strict_call <- function(Slist, C) {
  tops <- sapply(Slist, function(S) STATES[max.col(S, ties.method = "first")])
  minscore <- apply(sapply(Slist, function(S) apply(S, 1, max)), 1, min)
  same <- apply(tops, 1, function(v) length(unique(v)) == 1)
  ctop <- STATES[max.col(C, ties.method = "first")]; cm <- apply(C, 1, function(v) { s <- sort(v, decreasing = TRUE); s[1] - s[2] })
  ok <- same & minscore >= 0.5 & ctop == tops[, 1] & cm >= 0.05
  data.frame(seurat_top = tops[, 1], dims_agree = same, min_top_score = minscore, cor_top = ctop, cor_margin = cm,
             call = ifelse(ok, tops[, 1], "uncertain"), row.names = rownames(C))
}
smooth_mat <- function(M, idx) { out <- sapply(seq_len(ncol(M)), function(j) rowMeans(matrix(M[idx, j], nrow = nrow(idx)))); dimnames(out) <- dimnames(M); out }

# Full method. R / Q: genes x cells counts; rstate: named states; q_emb: query embedding (rows = query cells);
# q_group: query metacell groups (donor/sample); r_emb, r_group: reference embedding and metacell groups (state x rep).
run_transfer <- function(R, rstate, Q, q_emb, q_group, r_emb, r_group, dims = c(10, 20, 30), k_smooth = 30, mc_size = 20) {
  genes <- intersect(rownames(R), rownames(Q)); R <- R[genes, ]; Q <- Q[genes, ]
  mk <- ref_markers(R, rstate)
  det <- Matrix::rowMeans(Q > 0); feats <- intersect(mk, names(det)[det >= 0.05])
  # (i) single nuclei
  Sl <- lapply(dims, function(d) seurat_scores(R, rstate, Q, feats, d)); C <- cor_scores(R, rstate, Q, feats)
  sn <- strict_call(Sl, C)
  # (i-s) smoothed
  idx <- FindNeighbors(q_emb[colnames(Q), ], k.param = k_smooth + 1, return.neighbor = TRUE, verbose = FALSE)@nn.idx
  sns <- strict_call(lapply(Sl, smooth_mat, idx = idx), smooth_mat(C, idx))
  # (ii) metacells
  rmc <- make_metacells(R, r_emb, r_group, mc_size); rmc_state <- setNames(as.character(rstate[sapply(rmc$members, `[`, 1)]), names(rmc$members))
  qmc <- make_metacells(Q, q_emb, q_group, mc_size)
  detm <- Matrix::rowMeans(qmc$counts > 0); feats_mc <- intersect(mk, names(detm)[detm >= 0.05])
  Slm <- lapply(dims, function(d) seurat_scores(rmc$counts, rmc_state, qmc$counts, feats_mc, d)); Cm <- cor_scores(rmc$counts, rmc_state, qmc$counts, feats_mc)
  mc <- strict_call(Slm, Cm)
  list(features = length(feats), features_mc = length(feats_mc), single = sn, smoothed = sns, metacell = mc,
       qmc = qmc, rmc = rmc, rmc_state = rmc_state, raw_scores_20 = Sl[[which(dims == 20)]], markers = mk)
}
share <- function(v) round(100 * prop.table(table(factor(v, c(STATES, "uncertain")))), 1)
