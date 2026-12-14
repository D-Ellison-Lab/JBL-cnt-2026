# Supplemental Figure 18. Direct projection of mouse CNT labels to human and mouse whole-kidney snRNA-seq
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Panels A-C and D-F: the last two sections (human UMAPs with the CNT1 end on the left, as in Figure 5).
# Panels G-I: atlas_marker_transfer_10dims_umap from the first section, which also writes the smoothed calls used for A-C.
# The D-F sections use objects made in data_preparation/human_kpmp/08_confident_cnt.R.

library(ggplot2)
library(patchwork)
library(dplyr)

# ============================================================================
# Supplemental Figure 18A-C (human) and 18G-I (mouse atlas)
# ============================================================================

# Figures for the final transfer method (marker genes, CCA dims chosen by two-fold cross-validation = 10, kNN smoothing k = 30).
# Main: 10 dims. Supplementary: smoothed calls at 10 / 20 / 30 dims.
source("data_preparation/transfer_method/strict_transfer_functions.R")
K <- 30; cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00")
um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
smooth_call <- function(S, emb) { idx <- FindNeighbors(emb[rownames(S), ], k.param = K + 1, return.neighbor = TRUE, verbose = FALSE)@nn.idx
  M <- smooth_mat(S, idx); list(scores = M, call = STATES[max.col(M, ties.method = "first")]) }

make_figs <- function(tag, scores_file, emb, umap_xy, first_panel, title, outdir, pt) {
  S <- readRDS(scores_file)$S
  res <- lapply(S, smooth_call, emb = emb)
  base <- data.frame(UMAP_1 = umap_xy[, 1], UMAP_2 = umap_xy[, 2], row.names = rownames(umap_xy))
  pcall <- function(call, t) { d <- base; d$v <- factor(call[rownames(d)], STATES); set.seed(1); d <- d[sample(nrow(d)), ]
    ggplot(d, aes(UMAP_1, UMAP_2, colour = v)) + geom_point(size = pt) + scale_colour_manual(values = cols, name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = t) }
  shr <- function(call) { s <- round(100 * prop.table(table(factor(call, STATES)))); sprintf("CNT1 %d%% / CNTt %d%% / CNT2 %d%%", s[["CNT1"]], s[["CNTt"]], s[["CNT2"]]) }
  r10 <- res[["10"]]; raw10 <- setNames(STATES[max.col(S[["10"]], ties.method = "first")], rownames(S[["10"]]))
  sm10 <- setNames(r10$call, rownames(r10$scores))
  d <- base; d$axis <- (r10$scores[, "CNT2"] - r10$scores[, "CNT1"])[rownames(d)]; d$cntt <- r10$scores[rownames(d), "CNTt"]
  pax <- ggplot(d[order(abs(d$axis)), ], aes(UMAP_1, UMAP_2, colour = axis)) + geom_point(size = pt) +
    scale_colour_gradient2(low = "#0072B2", mid = "grey88", high = "#D55E00", midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("CNT1", "0", "CNT2"), name = NULL) +
    um + labs(title = "Smoothed CNT2 − CNT1 score")
  pt_ <- ggplot(d[order(d$cntt), ], aes(UMAP_1, UMAP_2, colour = cntt)) + geom_point(size = pt) +
    scale_colour_gradient(low = "grey88", high = "#009E73", limits = c(0, 1), name = NULL) + um + labs(title = "Smoothed CNTt score")
  dc <- base; dc$is <- sm10[rownames(dc)] == "CNTt"; dc <- dc[order(dc$is), ]
  pcntt <- ggplot(dc, aes(UMAP_1, UMAP_2, colour = is)) + geom_point(size = pt) +
    scale_colour_manual(values = c(`FALSE` = "grey88", `TRUE` = "#009E73"), labels = c(`FALSE` = "other", `TRUE` = "CNTt"), name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "CNTt only (smoothed calls)")
  main <- (first_panel | pcall(raw10, "Marker transfer, raw") | pcall(sm10, paste0("Marker transfer + smoothing\n", shr(sm10)))) / (pcntt | pax | pt_) +
    plot_annotation(title = title, subtitle = "Seurat CCA label transfer, 10 dims (chosen by two-fold cross-validation), reference CNT1/CNTt/CNT2 marker genes; smoothing over 30 nearest neighbours")
  ggsave(file.path(outdir, paste0(tag, "_marker_transfer_10dims_umap.png")), main, width = 18, height = 12, dpi = 230, bg = "white")
  ggsave(file.path(outdir, paste0(tag, "_marker_transfer_10dims_umap.pdf")), main, width = 18, height = 12, bg = "white", useDingbats = FALSE)
  for (dm in names(res)) write.csv(data.frame(cell = rownames(res[[dm]]$scores), call = res[[dm]]$call, res[[dm]]$scores),
                                   file.path(outdir, paste0(tag, "_smoothed_calls_", dm, "dims.csv")), row.names = FALSE)
  sup <- wrap_plots(lapply(names(res), function(dm) { cl <- setNames(res[[dm]]$call, rownames(res[[dm]]$scores))
    pcall(cl, paste0(dm, " dims\n", shr(cl))) }), nrow = 1) +
    plot_annotation(title = paste(title, "— smoothed calls by number of transfer dimensions"))
  ggsave(file.path(outdir, paste0(tag, "_marker_transfer_by_dims_supp.png")), sup, width = 18, height = 6.5, dpi = 230, bg = "white")
  ggsave(file.path(outdir, paste0(tag, "_marker_transfer_by_dims_supp.pdf")), sup, width = 18, height = 6.5, bg = "white", useDingbats = FALSE)
}

# mouse atlas
me <- readRDS("results/transfer_method/mouse/cache/atlas_embedding.rds")
obs <- read.csv("data/mouse_atlas/normal_distal_obs.csv", check.names = FALSE); rownames(obs) <- obs$cell
dA <- data.frame(UMAP_1 = me$umap[, 1], UMAP_2 = me$umap[, 2], atlas = obs[rownames(me$umap), "SubclassLevel3"]); set.seed(1); dA <- dA[sample(nrow(dA)), ]
pA <- ggplot(dA, aes(UMAP_1, UMAP_2, colour = atlas)) + geom_point(size = 1) + scale_colour_manual(values = c(CNT = "#009E73", `CNT-PC` = "#E6AB02"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "Atlas label")
make_figs("atlas", "results/transfer_method/mouse/cache/scores_atlas_allVEH.rds", me$integrated[, 1:6], me$umap, pA,
          "Mouse whole-kidney atlas (2,149 CNT nuclei): CALB1-INTACT VEH transfer", "results/transfer_method/mouse", 1)

# human
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv"); rownames(sc) <- sc$cell
he <- readRDS("results/transfer_method/human/cache/human_embedding.rds")
dH <- sc[, c("UMAP_1", "UMAP_2", "state")]; set.seed(1); dH <- dH[sample(nrow(dH)), ]
pH <- ggplot(dH, aes(UMAP_1, UMAP_2, colour = state)) + geom_point(size = 0.35) +
  scale_colour_manual(values = c(CNT1 = "#0072B2", `CNT1/CNT2 intermediate` = "#8E6BBF", CNT2 = "#D55E00", unassigned = "grey70"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "Report cluster-level state")
make_figs("human", "results/transfer_method/human/cache/scores_human_allVEH.rds", he[, 1:17], as.matrix(sc[, c("UMAP_1", "UMAP_2")]), pH,
          "Human confident CNT (12,559 nuclei): CALB1-INTACT VEH transfer (one-to-one orthologs)", "results/transfer_method/human", 0.35)
cat("done\n")

# ============================================================================
# Supplemental Figure 18D-F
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
# Supplemental Figure 18D-F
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
# Supplemental Figure 18D-F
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
# Supplemental Figure 18A-C (UMAP mirrored, CNT1 end on the left)
# ============================================================================

out <- "results/human_atlas_CNT/mirrored_umaps"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv"); rownames(sc) <- sc$cell
sc$UMAP_1 <- -sc$UMAP_1   # mirror left-right so the CNT1 end is on the left (as in Figure 5)

um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
# ---------------- S18A-C: smoothed transfer calls by dims ----------------
STATES <- c("CNT1", "CNTt", "CNT2"); cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00"); pt <- 0.35
base <- data.frame(UMAP_1 = sc$UMAP_1, UMAP_2 = sc$UMAP_2, row.names = rownames(sc))
pcall <- function(call, t) { d <- base; d$v <- factor(call[rownames(d)], STATES); set.seed(1); d <- d[sample(nrow(d)), ]
  ggplot(d, aes(UMAP_1, UMAP_2, colour = v)) + geom_point(size = pt) + scale_colour_manual(values = cols, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = t) }
shr <- function(call) { s <- round(100 * prop.table(table(factor(call, STATES)))); sprintf("CNT1 %d%% / CNTt %d%% / CNT2 %d%%", s[["CNT1"]], s[["CNTt"]], s[["CNT2"]]) }
dims_panels <- lapply(c("10", "20", "30"), function(dm) {
  x <- read.csv(file.path("results/transfer_method/human", paste0("human_smoothed_calls_", dm, "dims.csv")))
  cl <- setNames(x$call, x$cell); pcall(cl, paste0(dm, " dims\n", shr(cl))) })
sup <- wrap_plots(dims_panels, nrow = 1)
ggsave(file.path(out, "FigureS18A-C_human_marker_transfer_by_dims_CNT1left.png"), sup, width = 18, height = 6.5, dpi = 230, bg = "white")
ggsave(file.path(out, "FigureS18A-C_human_marker_transfer_by_dims_CNT1left.pdf"), sup, width = 18, height = 6.5, bg = "white", useDingbats = FALSE)

# ============================================================================
# Supplemental Figure 18D-F (UMAP mirrored, CNT1 end on the left)
# ============================================================================

out <- "results/human_atlas_CNT/mirrored_umaps"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv"); rownames(sc) <- sc$cell
sc$UMAP_1 <- -sc$UMAP_1   # mirror left-right so the CNT1 end is on the left (as in Figure 5)

# ---------------- S18D-F: human program usage ----------------
prog_colors <- c(`CNT1-like program` = "#0072B2", `CNTt-like program` = "#009E73", `CNT2-like program` = "#D55E00")
umap_theme <- theme_classic(base_size = 12) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        panel.border = element_rect(colour = "grey80", fill = NA), plot.title = element_text(face = "bold"))
pt <- 0.25
usage_panel <- function(d, prog, size) ggplot(d[order(d[[prog]]), ], aes(UMAP_1, UMAP_2, colour = .data[[prog]])) +
  geom_point(size = size) + scale_colour_gradient(low = "grey88", high = prog_colors[[prog]], limits = c(0, 1), name = "Usage") +
  umap_theme + labs(title = prog)
hdf <- sc |> transmute(UMAP_1, UMAP_2, state, `CNT1-like program` = prog_CNT1, `CNTt-like program` = prog_CNTt,
                       `CNT2-like program` = prog_CNT2, axis = prog_axis, cluster)
ph_row <- usage_panel(hdf, "CNT1-like program", pt) + usage_panel(hdf, "CNTt-like program", pt) + usage_panel(hdf, "CNT2-like program", pt) +
  plot_layout(nrow = 1)
ggsave(file.path(out, "FigureS18D-F_human_program_usage_umap_CNT1left.png"), ph_row, width = 12.75, height = 4.6, dpi = 300, bg = "white")
ggsave(file.path(out, "FigureS18D-F_human_program_usage_umap_CNT1left.pdf"), ph_row, width = 12.75, height = 4.6, bg = "white", useDingbats = FALSE)
