# Supplemental Figure 19. Canonical CNT genes across human CNT
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: KPMP Atlas v2 human snRNA-seq (healthy reference) and the CALB1-INTACT mouse CNT nuclei.

library(Seurat)
library(ggplot2)

# ============================================================================
# Data
# ============================================================================

data_dir <- "."

human_cnt <- readRDS(file.path(data_dir, "data/human_atlas/human_confident_cnt.rds"))
human_cnt <- NormalizeData(human_cnt, verbose = FALSE)   # counts per 10,000, then log

out_dir <- "."

# ============================================================================
# Colors and plot style
# ============================================================================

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
# Figure S19A–F: Canonical CNT genes on the UMAP
# ============================================================================

figs19_genes <- c("AQP2", "CALB1", "TRPV5", "SLC8A1", "SCNN1G", "HSD11B2")
figs19_panels <- c("A", "B", "C", "D", "E", "F")

figs19_data <- FetchData(human_cnt, vars = c("umap_1", "umap_2", figs19_genes), layer = "data")
figs19_data$umap_1 <- -figs19_data$umap_1   # mirror left-right so the CNT1 end is on the left (as in Figure 5)

# Percentage of nuclei with at least one count of each gene
round(100 * colMeans(figs19_data[, figs19_genes] > 0), 1)

# ============================================================================
# Figure S19A–F: Canonical CNT genes on the UMAP
# ============================================================================

point_size <- 0.45

# One UMAP per gene
plot_gene <- function(gene) {
  gene_data <- figs19_data[, c("umap_1", "umap_2", gene)]
  names(gene_data)[3] <- "expression"
  gene_data <- gene_data[order(gene_data$expression), ]   # highest expression drawn last

  ggplot(gene_data, aes(x = umap_1, y = umap_2, color = expression)) +
    geom_point(size = point_size, stroke = 0.15) +
    scale_color_gradient(low = expression_colors[["low"]], high = expression_colors[["high"]],
                         name = NULL) +
    guides(color = guide_colorbar(barwidth = unit(2.5, "mm"), barheight = unit(14, "mm"))) +
    add_umap_arrows(gene_data) +
    labs(title = gene) +
    theme_void(base_size = 11, base_family = plot_font) +
    theme(plot.title = element_text(face = "italic", hjust = 0.5, size = 12),
          legend.text = element_text(size = 10),
          plot.margin = margin(4, 4, 4, 8))
}

figs19 <- list()
for (gene in figs19_genes) {
  figs19[[gene]] <- plot_gene(gene)
}

figs19

# ============================================================================
# Figure S19A–F: Canonical CNT genes on the UMAP
# ============================================================================

figs19_width  <- 4.2
figs19_height <- 2.7

for (i in seq_along(figs19_genes)) {
  file_name <- paste0("FigureS19", figs19_panels[i], "_UMAP_", figs19_genes[i], ".png")
  ggsave(file.path(out_dir, file_name), figs19[[figs19_genes[i]]],
         width = figs19_width, height = figs19_height, dpi = 600, bg = "white", device = ragg::agg_png)
}

# ============================================================================
# Session info
# ============================================================================

sessionInfo()
