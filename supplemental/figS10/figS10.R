# Supplemental Figure 10. Pairwise CNT marker concordance between snRNA-seq and Xenium
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Reference: data/CALB1_INTACT_VEH_CNT_only_cNMF.rds; Xenium: data/xen_obj.qs and data/xen_obj2.qs.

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

panel_genes <- Reduce(intersect, lapply(xen, function(x) rownames(x$counts)))
candidate_genes <- intersect(rownames(ref), panel_genes)

xen_detect <- sapply(xen, function(x) detect_rate(x$counts[candidate_genes, ], colnames(x$counts)))
ref_detect <- detect_rate(ref_counts[candidate_genes, ], colnames(ref))
min_xen_detect <- apply(xen_detect, 1, min)

gene_sets <- list(
  primary = candidate_genes[min_xen_detect >= params$min_detect_primary],
  sensitivity = candidate_genes[min_xen_detect >= params$min_detect_sensitivity]
)

gene_detection <- data.frame(
  gene = candidate_genes,
  snRNA_CNT_detect = ref_detect,
  Xenium_rep1_CNT_detect = xen_detect[, "rep1"],
  Xenium_rep2_CNT_detect = xen_detect[, "rep2"],
  in_primary = candidate_genes %in% gene_sets$primary,
  in_sensitivity = candidate_genes %in% gene_sets$sensitivity
)
utils::write.csv(gene_detection, file.path(table_dir, "gene_detection.csv"), row.names = FALSE)

datatable_compact(
  data.frame(
    gene_set = c("Reference genes on the Xenium panel",
                 paste0("Primary: Xenium detection >= ", 100 * params$min_detect_primary, "% (both reps)"),
                 paste0("Sensitivity: Xenium detection >= ", 100 * params$min_detect_sensitivity, "% (both reps)")),
    n_genes = c(length(candidate_genes), length(gene_sets$primary), length(gene_sets$sensitivity))
  ),
  caption = "Genes available for marker testing", page_length = 5
)

# ============================================================================
# Prerequisite
# ============================================================================

ref_pair_markers <- lapply(gene_sets, function(g) {
  bind_rows(lapply(pairs, function(p) {
    r <- Seurat::FindMarkers(
      ref, ident.1 = p[1], ident.2 = p[2], features = g,
      min.pct = params$min_pct, logfc.threshold = params$logfc_threshold,
      test.use = "wilcox", verbose = FALSE
    )
    r$gene <- rownames(r)
    r$contrast <- paste(p, collapse = " vs ")
    r[r$p_val_adj < params$padj_cutoff, ]
  }))
})

utils::write.csv(bind_rows(ref_pair_markers, .id = "gene_set"),
                 file.path(table_dir, "reference_pairwise_markers.csv"), row.names = FALSE)

datatable_compact(
  bind_rows(ref_pair_markers, .id = "gene_set") |>
    mutate(direction = ifelse(avg_log2FC > 0, "up in first state", "up in second state")) |>
    count(gene_set, contrast, direction) |>
    pivot_wider(names_from = direction, values_from = n),
  caption = "Reference pairwise markers (adjusted p < 0.05)", page_length = 10
)

# ============================================================================
# Prerequisite
# ============================================================================

ref_pair_lfc <- setNames(lapply(pairs, function(p) lfc(ref_norm, ref_cells[[p[1]]], ref_cells[[p[2]]])), pair_names)

pairwise_concordance <- function(markers, min_ncount = 0, label, exclude_sublabel = NULL) {
  bind_rows(lapply(names(xen), function(r) {
    x <- xen[[r]]
    keep <- names(x$ncount)[x$ncount >= min_ncount & !(x$sub %in% exclude_sublabel)]
    xc <- split(keep, x$state[keep])
    bind_rows(lapply(seq_along(pairs), function(i) {
      p <- pairs[[i]]
      g <- intersect(markers$gene[markers$contrast == pair_names[i]], rownames(x$norm))
      xl <- lfc(x$norm, xc[[p[1]]], xc[[p[2]]])[g]
      rl <- ref_pair_lfc[[i]][g]
      data.frame(
        analysis = label, replicate = r, contrast = pair_names[i], n_markers = length(g),
        n_first = length(xc[[p[1]]]), n_second = length(xc[[p[2]]]),
        rho = stats::cor(xl, rl, method = "spearman"),
        sign_agreement = mean(sign(xl) == sign(rl)),
        slope_xenium_on_reference = unname(stats::coef(stats::lm(xl ~ rl))[2])
      )
    }))
  }))
}

pair_lfc_long <- function(markers) {
  bind_rows(lapply(names(xen), function(r) {
    x <- xen[[r]]
    xc <- split(names(x$state), x$state)
    bind_rows(lapply(seq_along(pairs), function(i) {
      p <- pairs[[i]]
      g <- intersect(markers$gene[markers$contrast == pair_names[i]], rownames(x$norm))
      data.frame(replicate = r, contrast = pair_names[i], gene = g,
                 reference_log2FC = ref_pair_lfc[[i]][g],
                 xenium_log2FC = lfc(x$norm, xc[[p[1]]], xc[[p[2]]])[g])
    }))
  }))
}

# ============================================================================
# Prerequisite
# ============================================================================

split_half <- bind_rows(lapply(seq_len(params$n_split_half), function(it) {
  half <- lapply(ref_cells, function(cc) { s <- sample(cc); list(a = s[c(TRUE, FALSE)], b = s[c(FALSE, TRUE)]) })
  bind_rows(lapply(seq_along(pairs), function(i) {
    p <- pairs[[i]]
    g <- ref_pair_markers$primary$gene[ref_pair_markers$primary$contrast == pair_names[i]]
    la <- lfc(ref_norm, half[[p[1]]]$a, half[[p[2]]]$a)[g]
    lb <- lfc(ref_norm, half[[p[1]]]$b, half[[p[2]]]$b)[g]
    data.frame(contrast = pair_names[i], rho = stats::cor(la, lb, method = "spearman"))
  }))
})) |>
  group_by(contrast) |>
  summarise(split_half_rho_median = median(rho), split_half_rho_min = min(rho), .groups = "drop")

# ============================================================================
# Prerequisite
# ============================================================================

primary <- pairwise_concordance(ref_pair_markers$primary, label = "primary") |>
  left_join(split_half, by = "contrast")
utils::write.csv(primary, file.path(table_dir, "pairwise_concordance_primary.csv"), row.names = FALSE)

datatable_compact(
  primary |> mutate(across(where(is.double), ~ round(.x, 3))),
  caption = "Pairwise concordance, primary gene set (split-half columns: reference-vs-reference ceiling)",
  page_length = 10
)

# ============================================================================
# Prerequisite
# ============================================================================

state_means <- function(norm, cells_by_state, genes) {
  sapply(cnt_states, function(s) log2(Matrix::rowMeans(norm[genes, cells_by_state[[s]], drop = FALSE]) + 1))
}
row_z <- function(m) {
  z <- t(scale(t(m)))
  z[!is.finite(z)] <- 0
  z
}

heat_genes <- unique(ref_pair_markers$primary$gene)
heat_genes <- Reduce(intersect, c(list(heat_genes), lapply(xen, function(x) rownames(x$norm))))

z_list <- c(
  list(`snRNA-seq` = row_z(state_means(ref_norm, ref_cells, heat_genes))),
  lapply(xen, function(x) row_z(state_means(x$norm, split(names(x$state), x$state), heat_genes)))
)
names(z_list) <- c("snRNA-seq", "Xenium rep1", "Xenium rep2")

# Group genes by the reference state where they peak; within a group, order by
# specificity: log2 margin of the peak state over the next-highest state in the
# reference (a z-score over three states saturates and cannot rank genes).
ref_z <- z_list[["snRNA-seq"]]
ref_log_means <- state_means(ref_norm, ref_cells, heat_genes)
peak_state <- factor(cnt_states[max.col(ref_log_means, ties.method = "first")], levels = cnt_states)
peak_strength <- apply(ref_log_means, 1, function(v) { s <- sort(v, decreasing = TRUE); s[1] - s[2] })
gene_order <- heat_genes[order(peak_state, -peak_strength)]

heat_long <- bind_rows(lapply(names(z_list), function(d) {
  as.data.frame(as.table(z_list[[d]])) |>
    setNames(c("gene", "state", "z")) |>
    mutate(dataset = d)
})) |>
  mutate(
    gene = factor(gene, levels = rev(gene_order)),
    state = factor(state, levels = cnt_states),
    dataset = factor(dataset, levels = names(z_list)),
    peak_group = factor(paste(peak_state[match(as.character(gene), heat_genes)], "-high"),
                        levels = paste(cnt_states, "-high"))
  )

# Per-gene agreement: correlation of the 3-state pattern, reference vs each replicate.
gene_agreement <- bind_rows(lapply(names(xen), function(r) {
  xz <- z_list[[paste("Xenium", r)]]
  data.frame(
    replicate = r, gene = heat_genes,
    reference_peak = peak_state,
    pattern_r = vapply(seq_along(heat_genes), function(i) stats::cor(ref_z[i, ], xz[i, ]), numeric(1)),
    same_peak_state = max.col(xz, ties.method = "first") == as.integer(peak_state)
  )
}))
utils::write.csv(gene_agreement, file.path(table_dir, "heatmap_gene_pattern_agreement.csv"), row.names = FALSE)

# ============================================================================
# Prerequisite
# ============================================================================

summary_long <- primary |>
  select(replicate, contrast, rho, sign_agreement, slope_xenium_on_reference) |>
  pivot_longer(c(rho, sign_agreement, slope_xenium_on_reference), names_to = "metric", values_to = "value") |>
  mutate(
    metric = factor(metric, levels = c("rho", "sign_agreement", "slope_xenium_on_reference"),
                    labels = c("Spearman rho", "Same direction", "Slope (Xenium / reference)")),
    contrast = factor(contrast, levels = pair_names),
    label = ifelse(metric == "Same direction", sprintf("%.0f%%", 100 * value), sprintf("%.2f", value))
  )

p_summary_heat <- ggplot(summary_long, aes(contrast, replicate, fill = value)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = label), size = 4) +
  scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1)) +
  scale_y_discrete(limits = rev) +
  facet_wrap(~ metric, nrow = 1) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), strip.text = element_text(face = "bold")) +
  labs(title = "Pairwise concordance summary", x = NULL, y = NULL, fill = NULL)
print(p_summary_heat)
ggsave(file.path(figure_dir, "pairwise_concordance_summary_heatmap.png"), p_summary_heat,
       width = 10, height = 3.6, dpi = 300, bg = "white")

# ============================================================================
# Supplemental Figure 10A (heatmap) and 10B (concordance)
# ============================================================================

pub_base <- 13
p_heat_pub <- ggplot(heat_long, aes(state, gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-1.2, 1.2), oob = scales::squish, breaks = c(-1, 0, 1)) +
  facet_grid(peak_group ~ dataset, scales = "free_y", space = "free_y", switch = "y") +
  theme_minimal(base_size = pub_base) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "bold"),
        strip.text.x = element_text(face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1),
        panel.spacing = unit(0.3, "lines"), legend.position = "bottom", plot.title = element_text(face = "bold")) +
  labs(title = sprintf("CNT markers (%d genes)", length(heat_genes)), x = NULL, y = NULL, fill = "Row z-score")

metric_tile <- function(m, show_x) {
  ggplot(dplyr::filter(summary_long, metric == m), aes(contrast, replicate, fill = value)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = label), size = 4.8) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 1), breaks = c(0, 0.5, 1), name = NULL) +
    scale_y_discrete(limits = rev) +
    theme_classic(base_size = pub_base) +
    theme(axis.text.x = if (show_x) element_text(angle = 35, hjust = 1) else element_blank(),
          axis.ticks.x = if (show_x) element_line() else element_blank(),
          plot.title = element_text(face = "bold"), legend.position = "right") +
    labs(title = m, x = NULL, y = NULL)
}
metrics <- levels(summary_long$metric)
p_tiles <- metric_tile(metrics[1], FALSE) / metric_tile(metrics[2], FALSE) / metric_tile(metrics[3], TRUE) /
  plot_spacer() + plot_layout(heights = c(1, 1, 1, 1.6), guides = "collect")

fig_a <- (p_heat_pub | p_tiles) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = list(c("a", "b"))) & theme(plot.tag = element_text(face = "bold", size = 16))
print(fig_a)
ggsave(file.path(figure_dir, "Figure_A_heatmap_and_concordance.png"), fig_a, width = 8.5, height = 11, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "Figure_A_heatmap_and_concordance.pdf"), fig_a, width = 8.5, height = 11, bg = "white", useDingbats = FALSE)
