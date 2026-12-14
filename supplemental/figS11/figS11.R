# Supplemental Figure 11. Program-level concordance between snRNA-seq and Xenium
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Programs: Xenium-gene cNMF (K = 6) and starCAT, data_preparation/mouse_cnt_cnmf_xenium_genes.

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
  reference_rds = "data/CALB1_INTACT_VEH_CNT_only_cNMF.rds",
  xenium_rep1 = "data/xen_obj.qs",
  xenium_rep2 = "data/xen_obj2.qs",
  starcat_usage_rep1 = "cnmf/xenium_projection/xenium_K6_program_usage.csv",
  starcat_usage_rep2 = "cnmf/xenium_projection2/xenium_K6_program_usage.csv",
  cnt2_sublabel_rep1 = "subclass.distal.l1",
  cnt2_sublabel_rep2 = "subclass2.distal",
  cnt2_exclude_label = "CNT2-2",
  min_detect_primary = 0.10,
  min_detect_sensitivity = 0.05,
  min_ncount_sensitivity = 200,
  min_pct = 0.10,
  logfc_threshold = 0.25,
  padj_cutoff = 0.05,
  n_split_half = 20
)

# ============================================================================
# Prerequisite
# ============================================================================

options(stringsAsFactors = FALSE)
project_root <- params$project_root
knitr::opts_knit$set(root.dir = project_root)
knitr::opts_chunk$set(
  echo = TRUE, message = FALSE, warning = FALSE,
  fig.align = "center", dpi = 160, out.width = "100%"
)


set.seed(20261109)

cnt_states <- c("CNT1", "CNTt", "CNT2")
cnt_colors <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00")
pairs <- list(c("CNT1", "CNTt"), c("CNTt", "CNT2"), c("CNT1", "CNT2"))
pair_names <- vapply(pairs, paste, character(1), collapse = " vs ")

output_dir <- file.path(project_root, "results", "CNT_pairwise_marker_concordance")
figure_dir <- file.path(output_dir, "figures")
table_dir <- file.path(output_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

datatable_compact <- function(x, caption = NULL, page_length = 10) {
  DT::datatable(x, rownames = FALSE, filter = "top", caption = caption,
                options = list(pageLength = page_length, scrollX = TRUE, autoWidth = TRUE))
}

# CP10K (not logged); used for Seurat-style log2FC.
cp10k <- function(counts) {
  out <- counts %*% Matrix::Diagonal(x = 1e4 / pmax(Matrix::colSums(counts), 1))
  dimnames(out) <- dimnames(counts)
  out
}

# Seurat's avg_log2FC definition: log2(mean(CP10K) + 1) difference.
lfc <- function(norm, a, b) {
  log2(Matrix::rowMeans(norm[, a, drop = FALSE]) + 1) -
    log2(Matrix::rowMeans(norm[, b, drop = FALSE]) + 1)
}

detect_rate <- function(counts, cells) Matrix::rowMeans(counts[, cells, drop = FALSE] > 0)

# ============================================================================
# Prerequisite
# ============================================================================

ref <- readRDS(file.path(project_root, params$reference_rds))
SeuratObject::DefaultAssay(ref) <- "RNA"
ref$state <- as.character(ref$new_annotations)
ref <- subset(ref, cells = colnames(ref)[ref$state %in% cnt_states])
ref <- Seurat::NormalizeData(ref, normalization.method = "LogNormalize",
                             scale.factor = 1e4, verbose = FALSE)
Seurat::Idents(ref) <- factor(ref$state, levels = cnt_states)

ref_counts <- SeuratObject::LayerData(ref[["RNA"]], layer = "counts")
ref_norm <- cp10k(ref_counts)
ref_cells <- split(colnames(ref), ref$state)[cnt_states]

# ============================================================================
# Prerequisite
# ============================================================================

load_xenium <- function(path, sublabel_col) {
  x <- qs::qread(file.path(project_root, path))
  m <- x@meta.data
  l3 <- as.character(m$subclass.distal.l3)
  is_cnt <- m$subclass.distal.l4 %in% "CNT" & l3 %in% cnt_states
  counts <- SeuratObject::LayerData(x[["Xenium"]], layer = "counts")[, is_cnt]
  # Original whole-object UMAP coordinates, kept as they are (CNT cells only).
  umap <- SeuratObject::Embeddings(x, "umap")[colnames(counts), 1:2, drop = FALSE]
  rm(x); invisible(gc())
  qc <- data.frame(
    cell = colnames(counts),
    sublabel = as.character(m[[sublabel_col]])[is_cnt],
    cell_area = if ("cell_area" %in% colnames(m)) m$cell_area[is_cnt] else NA_real_,
    segmentation_method = if ("segmentation_method" %in% colnames(m)) as.character(m$segmentation_method)[is_cnt] else NA_character_
  )
  list(
    counts = counts,
    norm = cp10k(counts),
    state = setNames(l3[is_cnt], colnames(counts)),
    sub = setNames(qc$sublabel, colnames(counts)),
    ncount = Matrix::colSums(counts),
    umap = umap,
    qc = qc
  )
}

xen <- list(
  rep1 = load_xenium(params$xenium_rep1, params$cnt2_sublabel_rep1),
  rep2 = load_xenium(params$xenium_rep2, params$cnt2_sublabel_rep2)
)

cell_counts <- bind_rows(
  data.frame(dataset = "snRNA-seq reference", state = ref$state),
  bind_rows(lapply(names(xen), function(r) data.frame(dataset = paste("Xenium", r), state = xen[[r]]$state)))
) |>
  count(dataset, state) |>
  pivot_wider(names_from = state, values_from = n) |>
  select(dataset, all_of(cnt_states))

datatable_compact(cell_counts, caption = "CNT cells per state", page_length = 5)

# ============================================================================
# Prerequisite
# ============================================================================

program_cols <- c(P1 = "CNTt_like_program", P2 = "CNT1_like_program", P3 = "CNT2_like_program")
program_titles <- c(
  CNT1_like_program = "CNT1-like program",
  CNTt_like_program = "CNTt-like program",
  CNT2_like_program = "CNT2-like program"
)
program_colors <- c(
  CNT1_like_program = unname(cnt_colors["CNT1"]),
  CNTt_like_program = unname(cnt_colors["CNTt"]),
  CNT2_like_program = unname(cnt_colors["CNT2"])
)

renorm <- function(m) {
  m <- as.matrix(m)
  storage.mode(m) <- "double"
  out <- m / rowSums(m)
  colnames(out) <- unname(program_cols)
  out
}

# Reference: stored UMAP and cNMF_P1-P3 from the RDS.
ref_umap_df <- data.frame(
  cell = colnames(ref),
  SeuratObject::Embeddings(ref, "umap")[, 1:2],
  sublabel = NA_character_,
  state = ref$state,
  renorm(ref@meta.data[, paste0("cNMF_P", 1:3)]),
  dataset = "snRNA-seq"
)
colnames(ref_umap_df)[2:3] <- c("UMAP_1", "UMAP_2")

# Xenium: the object's original UMAP coordinates for the CNT cells (no new
# embedding), plus the existing starCAT usages.
xenium_cnt_umap <- function(x, usage_csv, label) {
  cells <- rownames(x$umap)
  usage <- utils::read.csv(file.path(project_root, usage_csv), row.names = 1, check.names = FALSE)
  usage <- usage[cells, 1:3]
  emb <- x$umap
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  data.frame(cell = cells, emb, state = x$state[cells], sublabel = x$sub[cells],
             renorm(usage), dataset = label)
}

umap_df <- bind_rows(
  ref_umap_df,
  xenium_cnt_umap(xen$rep1, params$starcat_usage_rep1, "Xenium rep1"),
  xenium_cnt_umap(xen$rep2, params$starcat_usage_rep2, "Xenium rep2")
) |>
  mutate(
    state = factor(state, levels = cnt_states),
    dataset = factor(dataset, levels = c("snRNA-seq", "Xenium rep1", "Xenium rep2"))
  )

# Cells with zero P1-P3 usage cannot be renormalized; drop and report them.
no_usage <- !stats::complete.cases(umap_df[, unname(program_cols)])
dropped_no_usage <- table(umap_df$dataset[no_usage])
umap_df <- umap_df[!no_usage, ]

utils::write.csv(umap_df, file.path(table_dir, "cnt_only_umap_usage.csv"), row.names = TRUE)

# ============================================================================
# Prerequisite
# ============================================================================

point_size <- function(d) ifelse(d == "snRNA-seq", 0.35, 0.7)

umap_theme <- theme_classic(base_size = 11) +
  theme(
    axis.text = element_blank(), axis.ticks = element_blank(),
    axis.title = element_blank(), axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "grey80"),
    plot.title = element_text(face = "bold", size = 12)
  )

label_panel <- function(d) {
  ggplot(d, aes(UMAP_1, UMAP_2, colour = state)) +
    geom_point(size = point_size(as.character(d$dataset[1])), alpha = 0.8) +
    scale_colour_manual(values = cnt_colors, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    umap_theme +
    labs(title = "Annotation", colour = NULL)
}

usage_panel <- function(d, prog) {
  d <- d[order(d[[prog]]), ]   # high-usage cells drawn on top
  ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[prog]])) +
    geom_point(size = point_size(as.character(d$dataset[1]))) +
    scale_colour_gradient(low = "grey88", high = program_colors[[prog]],
                          limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    umap_theme +
    labs(title = program_titles[[prog]], colour = "Usage")
}

row_label <- function(txt) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = txt, angle = 90, fontface = "bold", size = 5) +
    theme_void()
}

usage_rows <- lapply(levels(umap_df$dataset), function(ds) {
  d <- umap_df[umap_df$dataset == ds, ]
  row_label(ds) + label_panel(d) +
    usage_panel(d, "CNT1_like_program") + usage_panel(d, "CNTt_like_program") + usage_panel(d, "CNT2_like_program") +
    plot_layout(widths = c(0.12, 1, 1, 1, 1))
})

p_usage_umap <- wrap_plots(usage_rows, ncol = 1) +
  plot_annotation(
    title = "cNMF program usage on CNT cells only",
    subtitle = "Renormalized usage (three programs sum to 1); same colour and 0-1 scale for each program in every dataset"
  )

print(p_usage_umap)
ggsave(file.path(figure_dir, "cnt_only_umap_program_usage.png"), p_usage_umap,
       width = 17, height = 12.5, dpi = 300, bg = "white")

# ============================================================================
# Prerequisite
# ============================================================================

umap_df <- umap_df |> mutate(axis_CNT2_minus_CNT1 = CNT2_like_program - CNT1_like_program)

axis_panel <- function(d) {
  d <- d[order(abs(d$axis_CNT2_minus_CNT1)), ]   # strongest cells drawn on top
  ggplot(d, aes(UMAP_1, UMAP_2, colour = axis_CNT2_minus_CNT1)) +
    geom_point(size = point_size(as.character(d$dataset[1]))) +
    scale_colour_gradient2(low = cnt_colors[["CNT1"]], mid = "grey85", high = cnt_colors[["CNT2"]],
                           midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                           labels = c("-1 (CNT1-like)", "0", "+1 (CNT2-like)")) +
    umap_theme +
    labs(title = "CNT2-like − CNT1-like program", colour = NULL)
}

axis_box <- function(d) {
  ggplot(d, aes(state, axis_CNT2_minus_CNT1, fill = state)) +
    geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85) +
    scale_fill_manual(values = cnt_colors, guide = "none") +
    coord_cartesian(ylim = c(-1, 1)) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12)) +
    labs(title = "By annotation", x = NULL, y = "CNT2-like − CNT1-like")
}

axis_rows <- lapply(levels(umap_df$dataset), function(ds) {
  d <- umap_df[umap_df$dataset == ds, ]
  row_label(ds) + label_panel(d) + axis_panel(d) + axis_box(d) +
    plot_layout(widths = c(0.12, 1, 1, 0.75))
})

p_axis_umap <- wrap_plots(axis_rows, ncol = 1) +
  plot_annotation(
    title = "CNT1-to-CNT2 program axis on CNT cells only",
    subtitle = "CNT2-like minus CNT1-like program usage (renormalized); same colour scale in every dataset"
  )

print(p_axis_umap)
ggsave(file.path(figure_dir, "cnt_only_umap_CNT2_minus_CNT1_program_axis.png"), p_axis_umap,
       width = 13, height = 12.5, dpi = 300, bg = "white")

# ============================================================================
# Prerequisite: font size (as in Supplemental Figure 10)
# ============================================================================

pub_base <- 13

# ============================================================================
# Supplemental Figure 11A-F
# ============================================================================

pub_umap_theme <- theme_classic(base_size = pub_base) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
        axis.line = element_blank(), panel.border = element_rect(fill = NA, colour = "grey80"),
        plot.title = element_text(face = "bold", hjust = 0.5), legend.key.height = unit(0.45, "cm"))
ds_levels <- levels(umap_df$dataset)
pt_pub <- function(ds) if (ds == "snRNA-seq") 0.15 else 0.35
col_title <- function(ds, i) if (i == 1) ds else NULL

ann_p <- function(ds, i, j = 1) { d <- umap_df[umap_df$dataset == ds, ]
  ggplot(d[sample(nrow(d)), ], aes(UMAP_1, UMAP_2, colour = state)) + geom_point(size = pt_pub(ds), alpha = 0.85) +
    scale_colour_manual(values = cnt_colors, drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) + pub_umap_theme + labs(title = col_title(ds, i)) }
prog_p <- function(ds, prog, i, j = 1) { d <- umap_df[umap_df$dataset == ds, ]; d <- d[order(d[[prog]]), ]
  ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[prog]])) + geom_point(size = pt_pub(ds)) +
    scale_colour_gradient(low = "grey88", high = program_colors[[prog]], limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Usage") +
    pub_umap_theme + labs(title = col_title(ds, i)) }
score_p <- function(ds, i, j = 1) { d <- umap_df[umap_df$dataset == ds, ]; d <- d[order(abs(d$axis_CNT2_minus_CNT1)), ]
  ggplot(d, aes(UMAP_1, UMAP_2, colour = axis_CNT2_minus_CNT1)) + geom_point(size = pt_pub(ds)) +
    scale_colour_gradient2(low = cnt_colors[["CNT1"]], mid = "grey85", high = cnt_colors[["CNT2"]], midpoint = 0,
                           limits = c(-1, 1), breaks = c(-1, 0, 1), labels = c("-1", "0", "+1"), name = "Score") +
    pub_umap_theme + labs(title = col_title(ds, i)) }
box_p <- function(ds, i, j = 1) { d <- umap_df[umap_df$dataset == ds, ]
  ggplot(d, aes(state, axis_CNT2_minus_CNT1, fill = state)) +
    geom_hline(yintercept = 0, colour = "grey60", linetype = 2) +
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.9) +
    scale_fill_manual(values = cnt_colors, guide = "none") + coord_cartesian(ylim = c(-1, 1)) +
    scale_y_continuous(breaks = c(-1, 0, 1)) +
    theme_classic(base_size = pub_base) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = NULL, y = NULL) }
row_lab <- function(txt) ggplot() + annotate("text", x = 0, y = 0, label = txt, angle = 90, fontface = "bold", size = 4.6, lineheight = 0.9) +
  theme_void()

make_row <- function(lab, fun, first_row = FALSE) {
  ps <- lapply(seq_along(ds_levels), function(i) fun(ds_levels[i], if (first_row) 1 else 0, i))
  row_lab(lab) + ps[[1]] + ps[[2]] + ps[[3]] + plot_layout(widths = c(0.16, 1, 1, 1), guides = "collect")
}
rows_b <- list(
  make_row("Annotation", ann_p, first_row = TRUE),
  make_row("CNT1-like\nprogram", function(ds, i, j) prog_p(ds, "CNT1_like_program", i, j)),
  make_row("CNTt-like\nprogram", function(ds, i, j) prog_p(ds, "CNTt_like_program", i, j)),
  make_row("CNT2-like\nprogram", function(ds, i, j) prog_p(ds, "CNT2_like_program", i, j)),
  make_row("CNT1-to-CNT2\nprogram score", score_p),
  make_row("Score by\nannotation", box_p))
fig_b <- wrap_plots(rows_b, ncol = 1)
print(fig_b)
ggsave(file.path(figure_dir, "Figure_B_program_umaps.png"), fig_b, width = 8.5, height = 11, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "Figure_B_program_umaps.pdf"), fig_b, width = 8.5, height = 11, bg = "white", useDingbats = FALSE)
