# Figure 3E. CNT1-like, CNTT-like and CNT2-like program usage on the whole snRNA-seq UMAP
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Programs: full-gene cNMF (K = 5), data_preparation/mouse_cnt_cnmf_full_genes.

library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)

# ============================================================================
# Prerequisite: whole-object UMAP and labels of all VEH cells
# ============================================================================

# Extract all CALB1-INTACT VEH cells: raw counts (all genes with counts), the whole-object UMAP and labels.
out <- "data/calb1_veh_whole"; dir.create(out, showWarnings = FALSE)
x <- readRDS("data/05_CALB1_INTACT_cNMF_Programs.rds")
cells <- colnames(x)[x$Treatment == "VEH"]
cn <- LayerData(x, assay = "RNA", layer = "counts")[, cells]; cn <- cn[Matrix::rowSums(cn) > 0, ]
Matrix::writeMM(t(cn), file.path(out, "veh_counts_cells_x_genes.mtx"))
writeLines(rownames(cn), file.path(out, "veh_genes.tsv")); writeLines(cells, file.path(out, "veh_barcodes.tsv"))
um <- Embeddings(x, "umap")[cells, 1:2]
write.csv(data.frame(cell = cells, UMAP_1 = um[, 1], UMAP_2 = um[, 2], celltype = as.character(x$final_annotations[cells]),
                     Rep = as.character(x$Rep[cells])), file.path(out, "veh_umap_labels.csv"), row.names = FALSE)
cat("VEH cells:", length(cells), " genes:", nrow(cn), "\n"); print(table(x$final_annotations[cells]))

# ============================================================================
# Figure 3E
# ============================================================================

# Original full-gene cNMF usage (K = 5, no projection) for the 6,892 VEH CNT cells, shown on the whole VEH UMAP;
# all other cells drawn in light gray. Usage normalized to sum to 1 over the five programs (as in the cNMF output).
d0 <- "data/calb1_veh_whole"; out <- "results/human_atlas_CNT/confident_cnt_figures/figures/individual_umaps"
lab <- read.csv(file.path(d0, "veh_umap_labels.csv"))
u <- read.delim("cnmf/full_genes/results/cnt_full_cnmf/cnt_full_cnmf.usages.k_5.dt_0_1.consensus.txt", row.names = 1, check.names = FALSE)
u <- u / rowSums(u); colnames(u) <- paste0("P", colnames(u))
d <- lab; d$CNT1 <- u[d$cell, "P2"]; d$CNTt <- u[d$cell, "P1"]; d$CNT2 <- u[d$cell, "P3"]
cat("CNT cells with usage:", sum(!is.na(d$CNT1)), "\n")
print(aggregate(cbind(CNT1, CNTt, CNT2) ~ celltype, d, function(v) round(median(v), 2)))
cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00")
rx <- range(d$UMAP_1); ry <- range(d$UMAP_2); ax <- 0.16 * diff(rx); ay <- 0.16 * diff(ry)
x0 <- rx[1] - 0.04 * diff(rx); y0 <- ry[1] - 0.04 * diff(ry)
axes <- list(
  annotate("segment", x = x0, xend = x0 + ax, y = y0, yend = y0, linewidth = 0.6, arrow = arrow(length = unit(1.6, "mm"), type = "closed")),
  annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + ay, linewidth = 0.6, arrow = arrow(length = unit(1.6, "mm"), type = "closed")),
  annotate("text", x = x0 + ax / 2, y = y0 - 0.05 * diff(ry), label = "UMAP 1", size = 4.5),
  annotate("text", x = x0 - 0.04 * diff(rx), y = y0 + ay / 2, label = "UMAP 2", size = 4.5, angle = 90),
  coord_cartesian(xlim = c(x0 - 0.07 * diff(rx), rx[2]), ylim = c(y0 - 0.09 * diff(ry), ry[2]), expand = FALSE, clip = "off"))
th <- theme_void(base_size = 17) + theme(plot.title = element_text(face = "bold", size = 18, hjust = 0.5, margin = margin(b = 2)),
  legend.text = element_text(size = 14), legend.title = element_text(size = 14), legend.box.spacing = unit(1, "mm"),
  plot.margin = margin(4, 4, 8, 14), aspect.ratio = (diff(ry) * 1.13) / (diff(rx) * 1.11))
bg <- d[is.na(d$CNT1), ]; fg <- d[!is.na(d$CNT1), ]
prog <- function(col, title) ggplot() + geom_point(data = bg, aes(UMAP_1, UMAP_2), colour = "grey92", size = 0.35, stroke = 0) +
  geom_point(data = fg[order(fg[[col]]), ], aes(UMAP_1, UMAP_2, colour = .data[[col]]), size = 0.45, stroke = 0) +
  scale_colour_gradient(low = "grey80", high = cols[[col]], limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Usage") +
  guides(colour = guide_colourbar(barwidth = unit(4, "mm"), barheight = unit(22, "mm"))) + axes + th + labs(title = title)
ps <- list(CNT1_like = prog("CNT1", "CNT1-like program"), CNTt_like = prog("CNTt", "CNTt-like program"), CNT2_like = prog("CNT2", "CNT2-like program"))
p <- ps[[1]] / ps[[2]] / ps[[3]]
ggsave(file.path(out, "mouse_programs_whole_umap_vertical.png"), p, width = 4.6, height = 12.5, dpi = 300, bg = "white")
ggsave(file.path(out, "mouse_programs_whole_umap_vertical.pdf"), p, width = 4.6, height = 12.5, bg = "white", useDingbats = FALSE)
for (n in names(ps)) ggsave(file.path(out, paste0("mouse_program_whole_umap_", n, ".png")), ps[[n]], width = 4.6, height = 4.3, dpi = 300, bg = "white")
cat("done\n")
