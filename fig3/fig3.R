# Figure 3. Calcium, sodium, and water transport-associated expression varies across CNT populations
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: CALB1-INTACT snRNA-seq Seurat object SO_Calb_INTACT.rds (GEO accession GSE358436).

library(dplyr)
library(Seurat)
library(knitr)
library(ggplot2)
library(BiocManager)
library(here)
library(EnhancedVolcano)
library(DESeq2)
library(tidyverse)
library(kableExtra)
library(RColorBrewer)
library(sctransform)
library(glmGamPoi)
library(cowplot)
library(patchwork)
library(openxlsx)
library(monocle3)
library(SeuratWrappers)
library(ComplexHeatmap)
library(circlize)
library(igraph)
library(grid)

# ============================================================================
# Setup: packages and seed
# ============================================================================

set.seed(12345)
here()

# ============================================================================
# Load data
# ============================================================================

SO_1 <- readRDS("SO_Calb_INTACT.rds")
#SO_1 <- readRDS(here("Dataset", "SO_vehicle.rds"))
SO_1

# An object of class Seurat 
# 24798 features across 64911 samples within 1 assay 
# Active assay: RNA (24798 features, 2000 variable features)
# 7 layers present: data, counts, scale.data.1, scale.data.2, scale.data.3, scale.data.4, scale.data
# 4 dimensional reductions calculated: pca, umap.unintegrated, integrated.cca, umap
#An object of class Seurat 

# ============================================================================
# Fig. 3A: UMAP of DCT1, DCT2, CNT1, CNTT, CNT2 and PC-CD (also creates class_CNT_Ellison)
# ============================================================================

# ------------------------------------------------------------------
# 1. Create metadata column and annotate cell types
# ------------------------------------------------------------------

# Copy original Seurat cluster identities
SO_1$class_CNT_Ellison <- SO_1$seurat_clusters

# Assign cell-type annotations based on original Seurat clusters
SO_1@meta.data <- SO_1@meta.data %>%
  mutate(
    class_CNT_Ellison = dplyr::case_when(
      as.character(class_CNT_Ellison) %in% c("0", "2", "4", "10") ~ "DCT1",
      as.character(class_CNT_Ellison) == "1"  ~ "DCT2",
      as.character(class_CNT_Ellison) == "3"  ~ "CNT1",
      as.character(class_CNT_Ellison) == "5"  ~ "CNT_T",
      as.character(class_CNT_Ellison) == "6"  ~ "CNT2",
      as.character(class_CNT_Ellison) == "7"  ~ "PC-CD",
      as.character(class_CNT_Ellison) %in% as.character(8:19) ~ "Others",
      .default = NA_character_
    )
  )

# Define cell-type order for visualization
celltype_order <- c(
  "DCT1", "DCT2", "CNT1", "CNT_T",
  "CNT2", "PC-CD", "Others"
)

SO_1$class_CNT_Ellison <- factor(
  SO_1$class_CNT_Ellison,
  levels = celltype_order
)

# Verify cell-type annotations
table(SO_1$class_CNT_Ellison, useNA = "ifany")


# ------------------------------------------------------------------
# 2. Define cell-type color palette
# ------------------------------------------------------------------

celltype_colors.3 <- c(
  "DCT1"   = "#179A8E",
  "DCT2"   = "#C33C2E",
  "CNT1"   = "#56B4E9",
  "CNT_T"  = "#2F73B7",
  "CNT2"   = "#4DBBD5",
  "PC-CD"  = "#232E62",
  "Others" = "#E0E0E0"
)


# ------------------------------------------------------------------
# 3. Generate UMAP
# ------------------------------------------------------------------

f3 <- DimPlot(
  SO_1,
  group.by = "class_CNT_Ellison",
  label = FALSE,
  reduction = "umap"
) +
  scale_color_manual(values = celltype_colors.3) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 14),
    legend.key.size = unit(0.8, "cm")
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 5)
    )
  )

f3


# ------------------------------------------------------------------
# 4. Export figure
# ------------------------------------------------------------------

ggsave(
  here("Figure3A_class_CNT_Ellison_umap.tiff"),
  device = "tiff",
  plot = f3,
  width = 6.5,
  height = 5,
  units = "in",
  dpi = 700,
  compression = "lzw"
)

# ============================================================================
# Fig. 3B-C: dot plots of calcium (3B) and sodium/potassium and water (3C) transport genes
# ============================================================================

head(SO_1@meta.data)

markers.to.plot.Ca <- c(
                      "Slc8a1",       # DCT2, CNT
                      "Calb1",        # DCT2, CNT
                      "Trpv5",
                      "S100g", 
                      "Kl", 
                      "Vdr",
                      "Pth1r",
                      "Casr" 
                      )   


markers.to.plot.Na <- c(
                      "Scnn1a",       # Distal
                      "Scnn1b",       # Distal
                      "Scnn1g",       # Distal
                      "Hsd11b2",
                      "Nr3c2", # PC
                      "Aqp2", 
                      "Aqp3", 
                      "Apq4",
                      "Avpr2"
                      )       


f2<-DotPlot(SO_1,
        features = markers.to.plot.Ca, group.by = "class_CNT_Ellison", 
        cols = c("lightgrey", "darkblue"),
        dot.scale = 8,
        dot.min = 0,
        scale.max = 100,
        scale.min = 0,
        col.min = -0.4,
        col.max = 0.4) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

f2


ggsave(here("Dotplot_Ca_casette_JBL.svg"), plot = f2, device = "svg")


f2<-DotPlot(SO_1,
        features = markers.to.plot.Na, group.by = "class_CNT_Ellison", 
        cols = c("lightgrey", "darkblue"),
        dot.scale = 8,
        dot.min = 0,
        scale.max = 100,
        scale.min = 0,
        col.min = -0.4,
        col.max = 0.4) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

f2


ggsave(here("Dotplot_Na.Water_cassete_JBL.svg"), plot = f2, device = "svg")

# ============================================================================
# Fig. 3D (part 1): Monocle3 pseudotime rooted in DCT2
# ============================================================================

# convertir seurat a monocle 
cds <- as.cell_data_set(SO_1) 

# Transferir embedding UMAP de Seurat 
reducedDims(cds)$UMAP <- Embeddings(SO_1, "umap")


# Filtrar población tubular de interés
cells_use <- colnames(cds)[
  colData(cds)$class_CNT_Ellison %in%
    c("DCT2","CNT1","CNT_T","CNT2","PC-CD")
]

cds <- cds[, cells_use]

# revisar cuántas células quedaron
print(ncol(cds))
print(table(colData(cds)$class_CNT_Ellison))

# clustering monocle
cds <- cluster_cells( cds, reduction_method = "UMAP" )

# aprender trayectoria
cds <- learn_graph(
  cds,
  use_partition = FALSE
)

# función para seleccionar root automáticamente
get_root_node <- function(cds, cluster_name = "DCT2") {

  cell_ids <- colnames(cds)[
    colData(cds)$class_CNT_Ellison == cluster_name
  ]

  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex

  closest_vertex <- as.matrix(
    closest_vertex[colnames(cds), ]
  )

  root_pr_nodes <-
    igraph::V(
      principal_graph(cds)[["UMAP"]]
    )$name[
      as.numeric(
        names(
          which.max(
            table(closest_vertex[cell_ids, ])
          )
        )
      )
    ]

  return(root_pr_nodes)
}

# ordenar pseudotime
cds <- order_cells(
  cds,
  root_pr_nodes = get_root_node(cds, "DCT2")
)

# visualizar pseudotime
plot_cells(
  cds,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  cell_size = 0.5
) + scale_color_viridis_c()

# verificar clusters biológicos
plot_cells(
  cds,
  color_cells_by = "class_CNT_Ellison",
  label_groups_by_cluster = FALSE,
  show_trajectory_graph = TRUE
)

# ============================================================================
# Fig. 3D (part 2): pseudotime-ordered heatmaps
# ============================================================================

# ============================================================
# 1. Load libraries
# ============================================================


# ============================================================
# 2. Define gene sets
# ============================================================

Ca_cassette_JBL <- list(c(
  "Slc8a1",
  "Calb1",
  "Trpv5",
  "S100g",
  "Kl",
  "Vdr",
  "Pth1r",
  "Casr"
))

Na_cassette <- list(c(
  "Slc12a3",
  "Scnn1a",
  "Scnn1b",
  "Scnn1g",
  "Hsd11b2",
  "Sgk1",
  "Nedd4l",
  "Nr3c2",
  "Kcnj1"
))

water_cassette <- list(c(
  "Aqp2",
  "Aqp3",
  "Aqp4",
  "Avpr2"
))


# Define gene order: Calcium → Sodium/Potassium → Water
ordered_genes <- c(
  Ca_cassette_JBL[[1]],
  Na_cassette[[1]],
  water_cassette[[1]]
)


# ============================================================
# 3. Check gene availability and cell annotations
# ============================================================

missing_genes <- setdiff(
  ordered_genes,
  rownames(cds)
)

if (length(missing_genes) > 0L) {
  stop(
    "The following genes are missing from cds: ",
    paste(missing_genes, collapse = ", ")
  )
}

if (!"class_CNT_Ellison" %in% colnames(SummarizedExperiment::colData(cds))) {
  stop("The 'class_CNT_Ellison' column is missing from colData(cds).")
}


# ============================================================
# 4. Order cells by pseudotime
# ============================================================

# Extract pseudotime values from Monocle3
pt <- monocle3::pseudotime(
  cds,
  reduction_method = "UMAP"
)

# Match pseudotime values to cell identifiers
pt <- pt[colnames(cds)]

# Exclude cells with missing or non-finite pseudotime values
valid_cells <- names(pt)[is.finite(pt)]

if (length(valid_cells) < 4L) {
  stop("Fewer than four cells have valid pseudotime values.")
}

message(
  "Cells included: ", length(valid_cells),
  " | Cells excluded: ",
  sum(!is.finite(pt))
)

# Sort cells in ascending pseudotime order
cells_ordered <- valid_cells[
  order(pt[valid_cells])
]


# ============================================================
# 5. Extract normalized gene expression matrix
# ============================================================

# Extract normalized, log-transformed expression values
expr_matrix <- monocle3::normalized_counts(
  cds,
  norm_method = "log"
)[
  ordered_genes,
  cells_ordered,
  drop = FALSE
]

# Convert to a standard matrix
expr_matrix <- as.matrix(expr_matrix)

# Check matrix dimensions
dim(expr_matrix)

# Check gene names
rownames(expr_matrix)

# Check for missing or non-finite values
if (any(!is.finite(expr_matrix))) {
  stop("The expression matrix contains NA, NaN, or Inf values.")
}


# ============================================================
# 6. Smooth gene expression and calculate Z-scores
# ============================================================

# Smooth gene expression across cells ordered by pseudotime
# A smoothing spline with 3 degrees of freedom is applied
# independently to each gene
#
# Note: Smoothing is performed using ordered cell positions
# rather than actual numerical pseudotime distances

pt.matrix <- t(
  apply(
    expr_matrix,
    1,
    function(y) {

      # Handle genes with no expression variability
      if (!is.finite(stats::sd(y)) || stats::sd(y) == 0) {
        return(rep(NA_real_, length(y)))
      }

      # Apply smoothing spline
      y_smooth <- stats::smooth.spline(
        x = seq_along(y),
        y = y,
        df = 3
      )$y

      # Calculate Z-score for each gene
      gene_sd <- stats::sd(y_smooth)

      if (!is.finite(gene_sd) || gene_sd < 1e-8) {
        return(rep(NA_real_, length(y)))
      }

      (y_smooth - mean(y_smooth)) / gene_sd
    }
  )
)

# Assign gene and cell identifiers
dimnames(pt.matrix) <- list(
  ordered_genes,
  cells_ordered
)

# Identify genes with insufficient variability
genes_without_variation <- rownames(pt.matrix)[
  rowSums(is.finite(pt.matrix)) == 0L
]

if (length(genes_without_variation) > 0L) {
  warning(
    "Genes with insufficient variability for Z-score calculation: ",
    paste(genes_without_variation, collapse = ", ")
  )
}


# ============================================================
# 7. Define gene categories for heatmap row splitting
# ============================================================

group_labels <- c(
  "Calcium\ntransport",
  "Sodium/Potassium\ntransport",
  "Water\ntransport"
)

row_split <- factor(
  rep(
    group_labels,
    times = c(
      length(Ca_cassette_JBL[[1]]),
      length(Na_cassette[[1]]),
      length(water_cassette[[1]])
    )
  ),
  levels = group_labels
)


# ============================================================
# 8. Define cell-type annotation
# ============================================================

# Extract cell-type annotations in pseudotime order
cell_type <- as.character(
  SummarizedExperiment::colData(cds)[
    cells_ordered,
    "class_CNT_Ellison"
  ]
)

# Define cell-type order
cell_type_levels <- c(
  "DCT2",
  "CNT1",
  "CNT_T",
  "CNT2",
  "PC-CD"
)

# Check for missing or unexpected cell-type annotations
if (anyNA(cell_type) ||
    any(!cell_type %in% cell_type_levels)) {
  stop(
    "Missing or unexpected cell-type annotations. Expected: ",
    paste(cell_type_levels, collapse = ", ")
  )
}

# Convert cell types to an ordered factor
cell_type <- factor(
  cell_type,
  levels = cell_type_levels
)

# Define cell-type colors
# Color names must match the metadata labels exactly
cell_type_colors <- c(
  "DCT2"  = "#C0392B",
  "CNT1"  = "#56B4E9",
  "CNT_T" = "#3478B8",
  "CNT2"  = "#4DBBD5",
  "PC-CD" = "#253469"
)

# Define labels for the figure legend
cell_type_labels <- c(
  "DCT2",
  "CNT1",
  "CNT_T",
  "CNT2",
  "PC-CD"
)

# Create top annotation displaying cell types along pseudotime
top_ha <- ComplexHeatmap::HeatmapAnnotation(

  Cell_type = cell_type,

  col = list(
    Cell_type = cell_type_colors
  ),

  show_annotation_name = FALSE,

  simple_anno_size = grid::unit(3, "mm"),

  gp = grid::gpar(col = NA),

  border = TRUE,

  annotation_legend_param = list(
    Cell_type = list(
      title = "Cell type",

      at = cell_type_levels,
      labels = cell_type_labels,

      title_gp = grid::gpar(
        fontsize = 10,
        fontface = "bold"
      ),

      labels_gp = grid::gpar(
        fontsize = 9
      )
    )
  )
)


# ============================================================
# 9. Define heatmap color scale
# ============================================================

# Use reversed Spectral palette
# Red: higher relative expression
# Yellow: intermediate expression
# Purple: lower relative expression

col_fun <- circlize::colorRamp2(
  seq(-2, 2, length.out = 11),
  rev(RColorBrewer::brewer.pal(11, "Spectral"))
)


# ============================================================
# 10. Generate pseudotime heatmap
# ============================================================

ht <- ComplexHeatmap::Heatmap(

  pt.matrix,

  name = "z_score",

  # Expression color scale
  col = col_fun,

  na_col = "grey85",

  # Display cell-type annotation
  top_annotation = top_ha,

  # Split genes into functional categories
  row_split = row_split,

  row_gap = grid::unit(2.5, "mm"),

  # Preserve predefined gene and pseudotime order
  cluster_rows = FALSE,

  cluster_row_slices = FALSE,

  cluster_columns = FALSE,

  # Remove dendrograms
  show_row_dend = FALSE,

  show_column_dend = FALSE,

  # Display gene names on the right
  show_row_names = TRUE,

  row_names_side = "right",

  row_names_gp = grid::gpar(
    fontsize = 10,
    fontface = "italic"
  ),

  # Hide individual cell names
  show_column_names = FALSE,

  # Display functional categories on the left
  row_title_side = "left",

  row_title_rot = 90,

  row_title_gp = grid::gpar(
    fontsize = 10,
    fontface = "bold"
  ),

  # Indicate increasing pseudotime
  column_title = "DCT2 → Increasing pseudotime → PC-CD",

  column_title_gp = grid::gpar(
    fontsize = 11,
    fontface = "bold"
  ),

  # Configure expression legend
  heatmap_legend_param = list(

    title = "Expression\nZ-score",

    at = c(-2, -1, 0, 1, 2),

    labels = c("-2", "-1", "0", "1", "2"),

    legend_height = grid::unit(28, "mm"),

    title_gp = grid::gpar(
      fontsize = 10,
      fontface = "bold"
    ),

    labels_gp = grid::gpar(
      fontsize = 9
    )
  ),

  # Disable rasterization to avoid temporary PNG errors
  use_raster = FALSE,

  # Remove borders between individual cells
  rect_gp = grid::gpar(col = NA),

  # Add borders around heatmap sections
  border = TRUE
)


# ============================================================
# 11. Draw heatmap
# ============================================================

ComplexHeatmap::draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)
