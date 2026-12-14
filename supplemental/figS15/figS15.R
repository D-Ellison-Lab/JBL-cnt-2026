# Supplemental Figure 15. Regional distribution and pseudospatial expression from DCT2 to PC-CD
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: reanalyzed public mouse kidney Xenium data (two male kidneys; sample 1 = Region 1, sample 2 = Region 7),
# as the annotated .qs objects and cell-annotation CSVs made by the scripts in data_preparation/.

library(dplyr)
library(Seurat)
library(knitr)
library(ggplot2)
library(here)
library(paletteer)
library(grDevices)
library(tidyverse)
library(tibble)
library(ggrepel)
library(gghighlight)
library(ggpmisc)
library(ggupset)
library(RColorBrewer)
library(viridis)
library(qs)
library(arrow)
library(openxlsx)
library(gplots)
library(ggvenn)
library(BPCells)
library(presto)
library(glmGamPoi)
library(monocle3)
library(Matrix)
library(igraph)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(tidyr)
library(svglite)

# ============================================================================
# Setup: packages
# ============================================================================

options(future.globals.maxSize = 64 * 1024^3) # 55 GB
getOption("future.globals.maxSize") #59055800320


set.seed(12345)
here()

# ============================================================================
# Load both samples and harmonize cell-type labels
# ============================================================================

# ==========================================
# 1. CARGAR LAS DOS MUESTRAS
# ==========================================

SO_R7 <- qread(
  "region7_xenium_distance_spatial_JBL_DISTAL_october.13.2026.qs"
)

SO_R1 <- qread(
  "region1_xenium_distance_spatial_JBL_DISTAL_MAY14.2026.qs"
)

# ==========================================
# 2. REVISAR INFORMACIÓN GENERAL
# ==========================================

cat("\n========== REGION 7 ==========\n")

print(dim(SO_R7))
print(Assays(SO_R7))
print(DefaultAssay(SO_R7))
print(colnames(SO_R7@meta.data))
print(head(SO_R7@meta.data, 3))

cat("\n========== REGION 1 ==========\n")

print(dim(SO_R1))
print(Assays(SO_R1))
print(DefaultAssay(SO_R1))
print(colnames(SO_R1@meta.data))
print(head(SO_R1@meta.data, 3))

# ==========================================
# 3. COMPARAR GENES
# ==========================================

cat("\nGenes compartidos:\n")
print(length(intersect(rownames(SO_R7), rownames(SO_R1))))

cat("\nGenes exclusivos Region 7:\n")
print(length(setdiff(rownames(SO_R7), rownames(SO_R1))))

cat("\nGenes exclusivos Region 1:\n")
print(length(setdiff(rownames(SO_R1), rownames(SO_R7))))


DimPlot(SO_R1)
DimPlot(SO_R7)
DimPlot(SO_R1, group.by = "subclass.distal.l3", split.by = "region")
DimPlot(SO_R7, group.by = "subclass3.distal", split.by = "region")


# ============================================================
# UNIFICAR ANOTACIONES CELULARES
# REGION 7 + REGION 1
# Nueva columna: subclass.CNT
# ============================================================

# -----------------------------
# REGION 7
# -----------------------------

SO_R7$subclass.CNT <- as.character(
  SO_R7$subclass3.distal
)

SO_R7$subclass.CNT[
  SO_R7$subclass.CNT == "CD"
] <- "PC-CD"


# -----------------------------
# REGION 1
# -----------------------------

SO_R1$subclass.CNT <- as.character(
  SO_R1$subclass.distal.l3
)

SO_R1$subclass.CNT[
  SO_R1$subclass.CNT %in% c("PC-C", "PC-M")
] <- "PC-CD"


# -----------------------------
# ORDEN COMÚN DE CELL TYPES
# -----------------------------

celltype_order <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD",
  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

# Uniformar mayúsculas de Doublet
SO_R7$subclass.CNT[
  toupper(SO_R7$subclass.CNT) == "DOUBLET"
] <- "Doublet"

SO_R1$subclass.CNT[
  toupper(SO_R1$subclass.CNT) == "DOUBLET"
] <- "Doublet"

# Comprobar que no haya etiquetas inesperadas
stopifnot(
  all(na.omit(SO_R7$subclass.CNT) %in% celltype_order),
  all(na.omit(SO_R1$subclass.CNT) %in% celltype_order)
)

# Convertir a factores con el mismo orden
SO_R7$subclass.CNT <- factor(
  SO_R7$subclass.CNT,
  levels = celltype_order
)

SO_R1$subclass.CNT <- factor(
  SO_R1$subclass.CNT,
  levels = celltype_order
)

# -----------------------------
# IDENTIFICADOR DE MUESTRA
# -----------------------------

SO_R7$sample_id <- "Region7"
SO_R1$sample_id <- "Region1"

# -----------------------------
# VERIFICAR RESULTADO
# -----------------------------

cat("\n===== REGION 7 =====\n")
print(table(SO_R7$subclass.CNT, useNA = "ifany"))

cat("\n===== REGION 1 =====\n")
print(table(SO_R1$subclass.CNT, useNA = "ifany"))


DimPlot(SO_R1, group.by = "subclass.CNT", split.by = "region")
DimPlot(SO_R7, group.by = "subclass.CNT", split.by = "region")

# ============================================================================
# Fig. S15B (part 1): combined Monocle3 pseudotime of cortical DCT2 to PC-CD, rooted in DCT2
# ============================================================================

# ============================================================
# CORTICAL DISTAL NEPHRON - COMBINED PSEUDOTIME ANALYSIS
# Samples: Region 7 + Region 1
# Method: Monocle3
# Root: DCT2
# ============================================================


set.seed(12345)


# ============================================================
# 1. DEFINE CELL TYPES
# ============================================================

celltypes_CNT <- c(
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD"
)


# ============================================================
# 2. SELECT CORTICAL CELLS FROM BOTH SAMPLES
# ============================================================

cells_R7 <- colnames(SO_R7)[
  !is.na(SO_R7$region) &
  SO_R7$region == "cortex" &
  as.character(SO_R7$subclass.CNT) %in% celltypes_CNT
]

cells_R1 <- colnames(SO_R1)[
  !is.na(SO_R1$region) &
  SO_R1$region == "cortex" &
  as.character(SO_R1$subclass.CNT) %in% celltypes_CNT
]

stopifnot(
  length(cells_R7) > 0,
  length(cells_R1) > 0
)

SO_R7_cortex <- subset(
  SO_R7,
  cells = cells_R7
)

SO_R1_cortex <- subset(
  SO_R1,
  cells = cells_R1
)


# ============================================================
# 3. CHECK CELL COUNTS
# ============================================================

cat("\n===== REGION 7 CORTEX =====\n")

print(table(
  SO_R7_cortex$subclass.CNT
))

cat("\n===== REGION 1 CORTEX =====\n")

print(table(
  SO_R1_cortex$subclass.CNT
))


# ============================================================
# 4. IDENTIFY SHARED GENES
# ============================================================

genes_comunes <- intersect(
  rownames(SO_R7_cortex[["Xenium"]]),
  rownames(SO_R1_cortex[["Xenium"]])
)

cat("\nShared genes:", length(genes_comunes), "\n")

stopifnot(length(genes_comunes) > 0)


# ============================================================
# 5. EXTRACT ORIGINAL XENIUM COUNTS
# ============================================================

counts_R7 <- GetAssayData(
  SO_R7_cortex,
  assay = "Xenium",
  layer = "counts"
)[genes_comunes, , drop = FALSE]

counts_R1 <- GetAssayData(
  SO_R1_cortex,
  assay = "Xenium",
  layer = "counts"
)[genes_comunes, , drop = FALSE]


# ============================================================
# 6. CREATE SEURAT OBJECTS
# ============================================================

R7_cortex <- CreateSeuratObject(
  counts = counts_R7,
  meta.data = SO_R7_cortex[[]],
  assay = "Xenium",
  project = "Region7"
)

R1_cortex <- CreateSeuratObject(
  counts = counts_R1,
  meta.data = SO_R1_cortex[[]],
  assay = "Xenium",
  project = "Region1"
)

R7_cortex$sample_id <- "Region7"
R1_cortex$sample_id <- "Region1"


# ============================================================
# 7. MERGE CORTICAL SAMPLES
# ============================================================

SO_CNT_cortex <- merge(
  x = R7_cortex,
  y = R1_cortex,
  add.cell.ids = c("R7", "R1"),
  project = "CNT_Cortex"
)

cat("\n===== COMBINED OBJECT =====\n")

print(SO_CNT_cortex)

print(table(
  SO_CNT_cortex$sample_id,
  SO_CNT_cortex$subclass.CNT
))


# ============================================================
# 8. JOIN SEURAT V5 COUNT LAYERS
# ============================================================

cat("\nLayers before joining:\n")
print(Layers(SO_CNT_cortex[["Xenium"]]))

SO_CNT_cortex <- JoinLayers(
  object = SO_CNT_cortex,
  assay = "Xenium"
)

cat("\nLayers after joining:\n")
print(Layers(SO_CNT_cortex[["Xenium"]]))


# ============================================================
# 9. EXTRACT COMBINED COUNTS
# ============================================================

counts_CNT <- GetAssayData(
  SO_CNT_cortex,
  assay = "Xenium",
  layer = "counts"
)

cat("\nCombined count matrix dimensions:\n")
print(dim(counts_CNT))


# ============================================================
# 10. CREATE MONOCLE3 OBJECT
# ============================================================

cell_metadata_CNT <- SO_CNT_cortex[[]][
  colnames(counts_CNT),
  ,
  drop = FALSE
]

gene_metadata_CNT <- data.frame(
  gene_short_name = rownames(counts_CNT),
  row.names = rownames(counts_CNT)
)

stopifnot(
  identical(
    rownames(cell_metadata_CNT),
    colnames(counts_CNT)
  )
)

cds_CNT_cortex <- new_cell_data_set(
  expression_data = counts_CNT,
  cell_metadata = cell_metadata_CNT,
  gene_metadata = gene_metadata_CNT
)


# ============================================================
# 11. PREPROCESS EXPRESSION - PCA
# ============================================================

cds_CNT_cortex <- preprocess_cds(
  cds_CNT_cortex,
  num_dim = 30,
  method = "PCA",
  norm_method = "log"
)


# ============================================================
# 12. COMPUTE UMAP
# ============================================================

set.seed(12345)

cds_CNT_cortex <- reduce_dimension(
  cds_CNT_cortex,
  reduction_method = "UMAP",
  preprocess_method = "PCA"
)


# ============================================================
# 13. PLOT UMAP BY CELL TYPE
# ============================================================

CNT_colors <- c(
  "DCT2" = "#E69F00",
  "CNT1" = "#B5A800",
  "CNTt" = "#28A745",
  "CNT2" = "#00B894",
  "PC-CD" = "#008DCC"
)

p_cortex_celltypes <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "subclass.CNT",
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  cell_size = 0.6
) +
  scale_color_manual(
    values = CNT_colors
  ) +
  ggtitle(
    "Cortical distal nephron - Combined samples"
  )

print(p_cortex_celltypes)


# ============================================================
# 14. PLOT UMAP BY SAMPLE
# ============================================================

p_cortex_samples <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "sample_id",
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  cell_size = 0.6
) +
  ggtitle(
    "Cortical distal nephron - Region 7 vs Region 1"
  )

print(p_cortex_samples)


# ============================================================
# 15. UNSUPERVISED CLUSTERING
# ============================================================

cds_CNT_cortex <- cluster_cells(
  cds_CNT_cortex,
  reduction_method = "UMAP"
)


# ============================================================
# 16. CHECK PARTITIONS
# ============================================================

cat("\n===== PARTITIONS BY CELL TYPE =====\n")

print(table(
  partition = partitions(cds_CNT_cortex),
  celltype = colData(cds_CNT_cortex)$subclass.CNT
))

cat("\n===== PARTITIONS BY SAMPLE =====\n")

print(table(
  partition = partitions(cds_CNT_cortex),
  sample = colData(cds_CNT_cortex)$sample_id
))


# ============================================================
# 17. LEARN PRINCIPAL GRAPH
# ============================================================

cds_CNT_cortex <- learn_graph(
  cds_CNT_cortex,
  use_partition = TRUE,
  close_loop = FALSE
)

stopifnot(
  !is.null(principal_graph(cds_CNT_cortex)[["UMAP"]]),
  !is.null(
    cds_CNT_cortex@principal_graph_aux[["UMAP"]]$
      pr_graph_cell_proj_closest_vertex
  )
)


# ============================================================
# 18. PLOT PRINCIPAL GRAPH
# ============================================================

p_CNT_graph <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "subclass.CNT",
  show_trajectory_graph = TRUE,
  label_cell_groups = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  cell_size = 0.6,
  graph_label_size = 3
) +
  scale_color_manual(
    values = CNT_colors
  ) +
  ggtitle(
    "Cortical distal nephron - Principal graph"
  )

print(p_CNT_graph)


# ============================================================
# 19. IDENTIFY DCT2 ROOT
# ============================================================

root_cells <- colnames(cds_CNT_cortex)[
  as.character(
    colData(cds_CNT_cortex)$subclass.CNT
  ) == "DCT2"
]

stopifnot(length(root_cells) > 0)

closest_vertex <- as.matrix(
  cds_CNT_cortex@principal_graph_aux[["UMAP"]]$
    pr_graph_cell_proj_closest_vertex
)

closest_vertex <- closest_vertex[
  colnames(cds_CNT_cortex),
  ,
  drop = FALSE
]

root_vertex <- names(
  which.max(
    table(closest_vertex[root_cells, 1])
  )
)

graph_nodes <- igraph::V(
  principal_graph(cds_CNT_cortex)[["UMAP"]]
)$name

root_DCT2 <- graph_nodes[
  as.integer(root_vertex)
]

stopifnot(
  length(root_DCT2) == 1,
  !is.na(root_DCT2)
)

cat("\nSelected DCT2 root node:", root_DCT2, "\n")


# ============================================================
# 20. CALCULATE DCT2-ROOTED PSEUDOTIME
# ============================================================

cds_CNT_cortex <- order_cells(
  cds_CNT_cortex,
  reduction_method = "UMAP",
  root_pr_nodes = root_DCT2
)


# ============================================================
# 21. PLOT PSEUDOTIME
# ============================================================

p_CNT_pseudotime <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 0.6
) +
  ggtitle(
    "Cortical distal nephron - DCT2-rooted pseudotime"
  )

print(p_CNT_pseudotime)


# ============================================================
# 22. EXTRACT PSEUDOTIME
# ============================================================

CNT_pseudotime <- pseudotime(
  cds_CNT_cortex
)

cat("\n===== PSEUDOTIME SUMMARY =====\n")

print(summary(CNT_pseudotime))


# ============================================================
# 23. CREATE PSEUDOTIME DATA FRAME
# ============================================================

CNT_pseudotime_df <- data.frame(
  cell_id = colnames(cds_CNT_cortex),

  pseudotime = as.numeric(
    CNT_pseudotime[colnames(cds_CNT_cortex)]
  ),

  celltype = as.character(
    colData(cds_CNT_cortex)$subclass.CNT
  ),

  sample_id = as.character(
    colData(cds_CNT_cortex)$sample_id
  )
)

# Identify disconnected or non-finite cells
cat("\n===== FINITE PSEUDOTIME BY SAMPLE =====\n")

print(table(
  sample = CNT_pseudotime_df$sample_id,
  finite = is.finite(CNT_pseudotime_df$pseudotime)
))


# ============================================================
# 24. SUMMARIZE PSEUDOTIME BY SAMPLE AND CELL TYPE
# ============================================================

CNT_pseudotime_summary <- CNT_pseudotime_df %>%
  group_by(sample_id, celltype) %>%
  summarise(
    n_total = n(),

    n_finite = sum(
      is.finite(pseudotime)
    ),

    median_pseudotime = if (any(is.finite(pseudotime))) {
      median(pseudotime[is.finite(pseudotime)])
    } else {
      NA_real_
    },

    mean_pseudotime = if (any(is.finite(pseudotime))) {
      mean(pseudotime[is.finite(pseudotime)])
    } else {
      NA_real_
    },

    .groups = "drop"
  )

print(CNT_pseudotime_summary)


# ============================================================
# 25. PLOT PSEUDOTIME DISTRIBUTION
# ============================================================

p_CNT_boxplot <- CNT_pseudotime_df %>%
  filter(is.finite(pseudotime)) %>%
  mutate(
    celltype = factor(
      celltype,
      levels = celltypes_CNT
    )
  ) %>%
  ggplot(
    aes(
      x = celltype,
      y = pseudotime,
      fill = sample_id
    )
  ) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.75
  ) +
  scale_fill_manual(
    values = c(
      "Region1" = "#F8766D",
      "Region7" = "#00BFC4"
    )
  ) +
  labs(
    title = "Pseudotime distribution by cell type and sample",
    x = "Cell type",
    y = "Pseudotime",
    fill = "Sample"
  ) +
  theme_classic(
    base_size = 14
  )

print(p_CNT_boxplot)


# ============================================================
# 26. ADD PSEUDOTIME TO SEURAT OBJECT
# ============================================================

pt_named <- CNT_pseudotime[
  colnames(SO_CNT_cortex)
]

SO_CNT_cortex$pseudotime_DCT2 <- as.numeric(
  pt_named
)

cat("\nPseudotime added to SO_CNT_cortex metadata.\n")

# ============================================================
# END
# ============================================================

# ============================================================================
# Fig. S15B (part 2): pseudotime-ordered heatmaps
# ============================================================================

# ============================================================
# 1. GENES OF INTEREST - MOUSE
# ============================================================

Ca_genes <- c(
  "Slc8a1", "Calb1", "Trpv5", "Kl",
  "Vdr", "Pth1r", "Casr"
)

Na_genes <- c(
  "Slc12a3", "Scnn1a", "Scnn1b",
  "Scnn1g", "Nedd4l", "Nr3c2"
)

Water_genes <- c(
  "Aqp2", "Aqp3", "Aqp4", "Avpr2"
)

ordered_genes <- c(Ca_genes, Na_genes, Water_genes)

cell_type_order <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

cell_type_colors <- c(
  "DCT2"  = "#C85C43",
  "CNT1"  = "#56B4E9",
  "CNTt"  = "#E4007C",
  "CNT2"  = "#2962FF",
  "PC-CD" = "#3A6380"
)

# ============================================================
# 2. EXTRACT SHARED PSEUDOTIME AND METADATA
# ============================================================

stopifnot(exists("cds_CNT_cortex"))

pt <- monocle3::pseudotime(cds_CNT_cortex)

metadata <- as.data.frame(
  SummarizedExperiment::colData(cds_CNT_cortex)
)

metadata$cell_id <- rownames(metadata)

metadata$pseudotime <- as.numeric(
  pt[metadata$cell_id]
)

metadata$celltype <- as.character(
  metadata$subclass.CNT
)

metadata$sample_id <- as.character(
  metadata$sample_id
)

metadata <- metadata %>%
  filter(
    is.finite(pseudotime),
    sample_id %in% c("Region1", "Region7"),
    celltype %in% cell_type_order
  )

cat("\n===== CELLS WITH VALID PSEUDOTIME =====\n")

print(table(
  metadata$sample_id,
  metadata$celltype
))

stopifnot(
  all(c("Region1", "Region7") %in% metadata$sample_id)
)

# ============================================================
# 3. VERIFY GENES ARE PRESENT IN BOTH PANELS
# ============================================================

# genes_comunes was defined when merging the samples.
# This avoids treating genes absent from a panel as zero.

stopifnot(exists("genes_comunes"))

genes_present <- ordered_genes[
  ordered_genes %in% rownames(cds_CNT_cortex) &
  ordered_genes %in% genes_comunes
]

genes_missing <- setdiff(
  ordered_genes,
  genes_present
)

cat("\nGenes present in both samples:\n")
print(genes_present)

cat("\nMissing genes:\n")
print(genes_missing)

stopifnot(length(genes_present) >= 2)

# ============================================================
# 4. EXTRACT NORMALIZED GENE EXPRESSION
# ============================================================

expr_matrix <- monocle3::normalized_counts(
  cds_CNT_cortex,
  norm_method = "log"
)[
  genes_present,
  metadata$cell_id,
  drop = FALSE
]

expr_matrix <- as.matrix(expr_matrix)

stopifnot(
  identical(
    colnames(expr_matrix),
    metadata$cell_id
  )
)

# ============================================================
# 5. DEFINE COMMON PSEUDOTIME GRID
# ============================================================

# Use the overlapping pseudotime range.
# Quantiles reduce the influence of extreme values.

pt_ranges <- lapply(
  c("Region1", "Region7"),
  function(s) {
    quantile(
      metadata$pseudotime[metadata$sample_id == s],
      probs = c(0.01, 0.99),
      names = FALSE
    )
  }
)

pt_min <- max(
  vapply(pt_ranges, function(x) x[1], numeric(1))
)

pt_max <- min(
  vapply(pt_ranges, function(x) x[2], numeric(1))
)

stopifnot(
  is.finite(pt_min),
  is.finite(pt_max),
  pt_max > pt_min
)

n_bins <- 150

pt_grid <- seq(
  pt_min,
  pt_max,
  length.out = n_bins
)

cat("\nShared pseudotime range:\n")
print(c(pt_min, pt_max))

# ============================================================
# 6. FIT EXPRESSION CURVES PER SAMPLE
# ============================================================

smooth_df <- 3

smooth_sample <- function(sample_name) {

  sample_meta <- metadata %>%
    filter(
      sample_id == sample_name,
      pseudotime >= pt_min,
      pseudotime <= pt_max
    ) %>%
    arrange(pseudotime)

  x <- sample_meta$pseudotime
  cells <- sample_meta$cell_id

  if (length(cells) < 30) {
    stop(paste("Too few cells in", sample_name))
  }

  result <- matrix(
    NA_real_,
    nrow = length(genes_present),
    ncol = n_bins,
    dimnames = list(
      genes_present,
      paste0("Bin_", seq_len(n_bins))
    )
  )

  for (gene in genes_present) {

    y <- as.numeric(expr_matrix[gene, cells])

    if (
      length(unique(x)) < 5 ||
      !is.finite(sd(y)) ||
      sd(y) < 1e-8
    ) {
      next
    }

    fit <- tryCatch(
      stats::smooth.spline(
        x = x,
        y = y,
        df = smooth_df
      ),
      error = function(e) NULL
    )

    if (is.null(fit)) next

    result[gene, ] <- predict(
      fit,
      x = pt_grid
    )$y
  }

  return(result)
}

# ============================================================
# 7. GENERATE INDIVIDUAL EXPRESSION PROFILES
# ============================================================

profile_R1 <- smooth_sample("Region1")

profile_R7 <- smooth_sample("Region7")

# Only retain genes modeled in both samples
valid_genes <- genes_present[
  rowSums(is.finite(profile_R1[genes_present, , drop = FALSE])) == n_bins &
  rowSums(is.finite(profile_R7[genes_present, , drop = FALSE])) == n_bins
]

profile_R1 <- profile_R1[valid_genes, , drop = FALSE]
profile_R7 <- profile_R7[valid_genes, , drop = FALSE]

stopifnot(length(valid_genes) >= 2)

# ============================================================
# 8. COMBINE PROFILES - EQUAL SAMPLE WEIGHT
# ============================================================

profile_combined <- (
  profile_R1 + profile_R7
) / 2

# ============================================================
# 9. STANDARDIZE USING A COMMON Z-SCORE SCALE
# ============================================================

# Derive mean and SD from the combined expression profile.
# Apply identical parameters to all three profiles.

gene_means <- rowMeans(profile_combined)

gene_sds <- apply(
  profile_combined,
  1,
  sd
)

keep <- is.finite(gene_sds) & gene_sds > 1e-8

profile_R1 <- profile_R1[keep, , drop = FALSE]
profile_R7 <- profile_R7[keep, , drop = FALSE]
profile_combined <- profile_combined[keep, , drop = FALSE]

gene_means <- gene_means[keep]
gene_sds <- gene_sds[keep]

stopifnot(nrow(profile_combined) >= 2)

make_zscore <- function(mat) {

  z <- sweep(mat, 1, gene_means, "-")
  z <- sweep(z, 1, gene_sds, "/")

  pmax(pmin(z, 2), -2)
}

z_R1 <- make_zscore(profile_R1)
z_R7 <- make_zscore(profile_R7)
z_combined <- make_zscore(profile_combined)

# ============================================================
# 10. GENE GROUPS
# ============================================================

row_group <- dplyr::case_when(
  rownames(z_combined) %in% Ca_genes ~
    "Calcium transport",

  rownames(z_combined) %in% Na_genes ~
    "Sodium/Potassium transport",

  rownames(z_combined) %in% Water_genes ~
    "Water transport"
)

row_group <- factor(
  row_group,
  levels = c(
    "Calcium transport",
    "Sodium/Potassium transport",
    "Water transport"
  )
)

# ============================================================
# 11. TOP ANNOTATION BY SAMPLE
# ============================================================

# Find the dominant identity among the 40 nearest
# cells to each pseudotime position.

get_annotation <- function(sample_names) {

  result <- character(length(pt_grid))

  for (i in seq_along(pt_grid)) {

    selected_types <- character()

    for (s in sample_names) {

      m <- metadata[
        metadata$sample_id == s,
        ,
        drop = FALSE
      ]

      distances <- abs(
        m$pseudotime - pt_grid[i]
      )

      idx <- head(
        order(distances),
        40
      )

      selected_types <- c(
        selected_types,
        m$celltype[idx]
      )
    }

    counts <- table(
      factor(
        selected_types,
        levels = cell_type_order
      )
    )

    result[i] <- names(which.max(counts))
  }

  factor(
    result,
    levels = cell_type_order
  )
}

annotation_R1 <- get_annotation("Region1")
annotation_R7 <- get_annotation("Region7")

annotation_combined <- get_annotation(
  c("Region1", "Region7")
)

# ============================================================
# 12. HEATMAP COLORS - ORIGINAL SPECTRAL
# ============================================================

col_fun <- circlize::colorRamp2(
  seq(-2, 2, length.out = 11),
  rev(RColorBrewer::brewer.pal(11, "Spectral"))
)

# ============================================================
# 13. FUNCTION TO GENERATE HEATMAPS
# ============================================================

make_heatmap <- function(mat, annotation, title) {

  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Cell_type = annotation,

    col = list(
      Cell_type = cell_type_colors
    ),

    show_annotation_name = FALSE,

    simple_anno_size = grid::unit(3, "mm")
  )

  ComplexHeatmap::Heatmap(
    mat,

    name = "Z-score",

    col = col_fun,

    top_annotation = top_ha,

    row_split = row_group,
    row_gap = grid::unit(2.5, "mm"),

    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,

    show_row_names = TRUE,
    row_names_side = "right",

    row_names_gp = grid::gpar(
      fontsize = 11,
      fontface = "italic"
    ),

    show_column_names = FALSE,

    row_title_side = "left",
    row_title_rot = 90,

    row_title_gp = grid::gpar(
      fontsize = 11,
      fontface = "bold"
    ),

    column_title = title,

    column_title_gp = grid::gpar(
      fontsize = 12,
      fontface = "bold"
    ),

    heatmap_legend_param = list(
      title = "Z-score",
      at = c(-2, -1, 0, 1, 2)
    ),

    use_raster = FALSE,
    rect_gp = grid::gpar(col = NA),
    border = TRUE
  )
}

# ============================================================
# 14. CREATE THREE HEATMAPS
# ============================================================

ht_R1 <- make_heatmap(
  z_R1,
  annotation_R1,
  "Region 1 | DCT2 --> PC-CD"
)

ht_R7 <- make_heatmap(
  z_R7,
  annotation_R7,
  "Region 7 | DCT2 --> PC-CD"
)

ht_combined <- make_heatmap(
  z_combined,
  annotation_combined,
  "Combined samples | DCT2 --> PC-CD"
)

# ============================================================
# 15. DISPLAY HEATMAPS
# ============================================================

ComplexHeatmap::draw(
  ht_R1,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

ComplexHeatmap::draw(
  ht_R7,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

ComplexHeatmap::draw(
  ht_combined,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# ============================================================
# 16. OPTIONAL: EXAMINE DIFFERENCES BETWEEN SAMPLES
# ============================================================

# These are differences in normalized expression,
# before z-score scaling.

profile_difference <- profile_R7 - profile_R1

cat("\n===== PROFILE DIMENSIONS =====\n")

print(dim(profile_R1))
print(dim(profile_R7))
print(dim(profile_combined))

# ============================================================

# 18. SAVE HEATMAPS AS PNG - 600 DPI
# ============================================================

save_heatmap_png <- function(ht, filename) {

  png(
    filename = here::here(filename),
    width = 10,
    height = 8,
    units = "in",
    res = 600,
    type = "cairo"
  )

  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )

  dev.off()

  cat("Saved:", here::here(filename), "\n")
}

# Region 1
save_heatmap_png(
  ht_R1,
  "Figure_Cortex_Pseudotime_Region1.png"
)

# Region 7
save_heatmap_png(
  ht_R7,
  "Figure_Cortex_Pseudotime_Region7.png"
)

# Combined biological replicates
save_heatmap_png(
  ht_combined,
  "Figure_Cortex_Pseudotime_Combined.png"
)


## Opcional: guardar también en PDF vectorial

save_heatmap_pdf <- function(ht, filename) {

  pdf(
    file = here::here(filename),
    width = 10,
    height = 6,
    useDingbats = FALSE
  )

  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )

  dev.off()

  cat("Saved:", here::here(filename), "\n")
}

save_heatmap_pdf(
  ht_R1,
  "Figure_Cortex_Pseudotime_Region1.pdf"
)

save_heatmap_pdf(
  ht_R7,
  "Figure_Cortex_Pseudotime_Region7.pdf"
)

save_heatmap_pdf(
  ht_combined,
  "Figure_Cortex_Pseudotime_Combined.pdf"
)

# ============================================================================
# Fig. S15B (part 3): cell-type annotation bar
# ============================================================================

# ============================================================
# 1. CELL TYPE COLORS
# ============================================================

cell_type_order <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

cell_type_colors <- c(
  "DCT2"  = "#C85C43",
  "CNT1"  = "#56B4E9",
  "CNTt"  = "#E4007C",
  "CNT2"  = "#2962FF",
  "PC-CD" = "#3A6380"
)

# ============================================================
# 2. USE THE SAME PSEUDOTIME AXIS AS THE HEATMAP
# ============================================================

# z_combined has 150 pseudotime positions.
# Assign one real cell to each position:
# the closest cell in the combined dataset.

annotation_cells <- character(length(pt_grid))

for (i in seq_along(pt_grid)) {

  distances <- abs(
    metadata$pseudotime - pt_grid[i]
  )

  annotation_cells[i] <- metadata$cell_id[
    which.min(distances)
  ]
}

cell_type_lines <- factor(
  metadata$celltype[
    match(annotation_cells, metadata$cell_id)
  ],
  levels = cell_type_order
)

stopifnot(
  length(cell_type_lines) == ncol(z_combined)
)

# ============================================================
# 3. GENERATE CELL TYPE ANNOTATION
# ============================================================

top_ha_lines <- HeatmapAnnotation(
  Cell_type = cell_type_lines,

  col = list(
    Cell_type = cell_type_colors
  ),

  show_annotation_name = FALSE,
  simple_anno_size = unit(3, "mm")
)

# ============================================================
# 4. RECREATE COMBINED HEATMAP
# ============================================================

ht_combined_lines <- make_heatmap(
  z_combined,
  cell_type_lines,
  "Combined samples | DCT2 --> PC-CD"
)

# ============================================================
# 5. DISPLAY
# ============================================================

ComplexHeatmap::draw(
  ht_combined_lines,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# ============================================================================
# Fig. S15A: regional distribution of each population (mean of two samples)
# ============================================================================

# ============================================================
# FIGURE B
# ANATOMICAL DISTRIBUTION OF DISTAL TUBULE CELL TYPES
#
# Xenium Region1 + Region7
# Biological replicates: n = 2
#
# Percentage calculated separately per sample
# Final values = mean of both biological replicates
# ============================================================


# ============================================================
# 1. CELL TYPES AND COLORS
# ============================================================

cell_types <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC",
  "ICA",
  "ICB"
)

cell_colors <- c(
  DCT1 = "#5CAE8B",
  DCT2 = "#C85C43",
  CNT1 = "#56B4E9",
  CNTt = "#E4007C",
  CNT2 = "#2962FF",
  PC   = "#3A6380",
  ICA  = "#AD649F",
  ICB  = "#B8A65D"
)

# ============================================================
# CORREGIR REGIONES ANATÓMICAS
# Region1 y Region7
# ============================================================


regions <- c(
  "Cortex",
  "OSOM",
  "ISOM",
  "Inner medulla"
)

region_map <- c(
  cortex = "Cortex",
  outer_medulla = "OSOM",
  inner_medulla = "ISOM",
  papilla = "Inner medulla"
)


region_map <- c(
  cortex = "Cortex",
  outer_medulla = "OSOM",
  inner_medulla = "ISOM",
  papilla = "Inner medulla"
)

# ============================================================
# HARMONIZE CELL TYPE ANNOTATIONS
# AGREGAR AQUI
# ============================================================

harmonize_type <- function(x) {

  x <- as.character(x)

  # Harmonize PC annotations
  x[x %in% c("PC-CD", "PC-M", "PC")] <- "PC"

  # Keep selected cell types
  x[!x %in% c(
    "DCT1",
    "DCT2",
    "CNT1",
    "CNTt",
    "CNT2",
    "PC",
    "ICA",
    "ICB"
  )] <- NA_character_

  return(x)
}


# REEMPLAZAR LA FUNCIÓN ANTERIOR
extract_sample <- function(object, sample_name, annotation_col) {

  md <- object[[]]

  df <- data.frame(
    Sample = sample_name,
    Original_type = as.character(md[[annotation_col]]),
    Original_region = as.character(md$region)
  )

  # Clasificación celular original
  df$CellType <- harmonize_type(df$Original_type)

  # Excluir FAT antes de comprobar regiones
  n_fat <- sum(df$Original_region == "fat", na.rm = TRUE)

  df <- df %>%
    filter(
      !is.na(Original_region),
      Original_region != "fat"
    )

  # Comprobar que no haya otras regiones desconocidas
  unknown <- setdiff(
    unique(df$Original_region),
    names(region_map)
  )

  if (length(unknown) > 0) {
    stop(
      sample_name,
      ": regiones desconocidas: ",
      paste(unknown, collapse = ", ")
    )
  }

  # Renombrar regiones
  df$Compartment <- unname(
    region_map[df$Original_region]
  )

  # Excluir tipos celulares no incluidos
  df <- df %>%
    filter(!is.na(CellType))

  df$Compartment <- factor(
    df$Compartment,
    levels = regions
  )

  cat("\n==============================\n")
  cat("Sample:", sample_name, "\n")
  cat("Fat cells excluded:", n_fat, "\n")
  cat("Final anatomical regions:\n")
  print(table(df$Compartment))

  return(df)
}

# ============================================================
# VOLVER A PROCESAR LAS DOS MUESTRAS
# ============================================================

df_R1 <- extract_sample(
  SO_R1,
  "Region1",
  "subclass.distal.l3"
)

df_R7 <- extract_sample(
  SO_R7,
  "Region7",
  "subclass3.distal"
)

df_all <- bind_rows(df_R1, df_R7)


# ============================================================
# 3. HARMONIZE CELL TYPE NAMES
# ============================================================

# Convert Xenium annotations into 8 cell types
# Used in both Region1 and Region7.

harmonize_type <- function(x) {

  x <- trimws(as.character(x))

  out <- rep(NA_character_, length(x))

  for (type in c(
    "DCT1", "DCT2",
    "CNT1", "CNTt", "CNT2",
    "ICA", "ICB"
  )) {

    pattern <- paste0("^", type, "($|[-_. ])")

    out[
      !is.na(x) & grepl(pattern, x)
    ] <- type

  }

  # Combine PC and CD labels
  out[
    !is.na(x) &
      grepl("^(PC|CD)($|[-_. ])", x)
  ] <- "PC"

  return(out)
}

# ============================================================
# 4. EXTRACT METADATA FROM EACH SAMPLE
# ============================================================

extract_sample <- function(
    object,
    sample_name,
    annotation_col
) {

  md <- object[[]]

  stopifnot(
    annotation_col %in% colnames(md),
    "region" %in% colnames(md)
  )

  df <- data.frame(
    Sample = sample_name,
    Original_type = as.character(md[[annotation_col]]),
    Original_region = as.character(md$region),
    stringsAsFactors = FALSE
  )

  # Harmonize cell type names
  df$CellType <- harmonize_type(df$Original_type)

  # ============================================================
  # EXCLUDE FAT BEFORE RENAMING
  # ============================================================

  n_fat <- sum(
    df$Original_region == "fat",
    na.rm = TRUE
  )

  df <- df %>%
    filter(
      !is.na(Original_region),
      Original_region != "fat"
    )

  # Verify unknown anatomical regions
  unknown_regions <- setdiff(
    unique(df$Original_region),
    names(region_map)
  )

  if (length(unknown_regions) > 0) {

    stop(
      sample_name,
      ": regiones anatómicas desconocidas: ",
      paste(unknown_regions, collapse = ", ")
    )

  }

  # ============================================================
  # RENAME ANATOMICAL REGIONS
  # ============================================================

  df$Compartment <- unname(
    region_map[df$Original_region]
  )

  # Exclude unknown cell populations
  df <- df %>%
    filter(
      !is.na(CellType),
      !is.na(Compartment)
    )

  df$CellType <- factor(
    df$CellType,
    levels = cell_types
  )

  df$Compartment <- factor(
    df$Compartment,
    levels = regions
  )

  # ============================================================
  # REPORT
  # ============================================================

  cat("\n======================================\n")
  cat("SAMPLE:", sample_name, "\n")
  cat("======================================\n")

  cat("\nFat cells excluded:", n_fat, "\n")

  cat("\nFinal anatomical distribution:\n")
  print(table(df$Compartment))

  cat("\nCell types:\n")
  print(table(df$CellType))

  return(df)
}

# ============================================================
# 5. EXTRACT THE TWO BIOLOGICAL REPLICATES
# ============================================================

df_R1 <- extract_sample(
  SO_R1,
  "Region1",
  "subclass.distal.l3"
)

df_R7 <- extract_sample(
  SO_R7,
  "Region7",
  "subclass3.distal"
)

df_all <- bind_rows(
  df_R1,
  df_R7
)

# ============================================================
# 6. COUNT CELLS PER TYPE AND ANATOMICAL REGION
# CORREGIDO
# ============================================================

# Reconstruir la tabla de las dos muestras
df_all <- dplyr::bind_rows(
  df_R1,
  df_R7
)

# Verificar estructura
print(class(df_all))
print(colnames(df_all))

stopifnot(
  is.data.frame(df_all),
  all(c(
    "Sample",
    "CellType",
    "Compartment"
  ) %in% colnames(df_all))
)

# Contar células por muestra, tipo y región anatómica
cell_counts <- dplyr::count(
  df_all,
  Sample,
  CellType,
  Compartment,
  name = "N_cells"
)

# Incluir combinaciones con cero células
all_combinations <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  CellType = cell_types,
  Compartment = regions
)

cell_counts <- dplyr::left_join(
  all_combinations,
  cell_counts,
  by = c(
    "Sample",
    "CellType",
    "Compartment"
  )
)

cell_counts$N_cells <- dplyr::coalesce(
  cell_counts$N_cells,
  0L
)

# Comprobar resultados
print(cell_counts, n = Inf)

# ============================================================
# 7. CALCULATE PERCENTAGES WITHIN EACH CELL TYPE
# ============================================================

sample_percentages <- cell_counts %>%
  group_by(
    Sample,
    CellType
  ) %>%
  mutate(
    Total_type = sum(N_cells),

    Percent = ifelse(
      Total_type > 0,
      100 * N_cells / Total_type,
      NA_real_
    )
  ) %>%
  ungroup()

# Verify that each cell type exists in both samples
if (any(sample_percentages$Total_type == 0)) {

  print(
    sample_percentages %>%
      filter(Total_type == 0) %>%
      distinct(Sample, CellType)
  )

  stop(
    "Una o más poblaciones no están representadas ",
    "en ambas muestras. Revisar anotaciones."
  )
}

# ============================================================
# 8. CALCULATE MEAN AND SD ACROSS BIOLOGICAL REPLICATES
# ============================================================

average_percentages <- sample_percentages %>%
  group_by(
    CellType,
    Compartment
  ) %>%
  summarise(
    Mean = mean(Percent),
    SD = sd(Percent),
    n_replicates = n(),
    .groups = "drop"
  ) %>%
  mutate(
    CellType = factor(
      CellType,
      levels = cell_types
    ),

    Compartment = factor(
      Compartment,
      levels = regions
    )
  )

cat("\n======================================\n")
cat("AVERAGE DISTRIBUTION (%)\n")
cat("======================================\n")

print(
  average_percentages,
  n = Inf
)

# ============================================================
# 9. GENERATE FIGURE
# ============================================================

p_distribution_combined <- ggplot(
  average_percentages,
  aes(
    x = Compartment,
    y = Mean,
    fill = CellType
  )
) +

  geom_col(
    width = 0.8,
    color = NA
  ) +

  facet_wrap(
    ~ CellType,
    ncol = 2
  ) +

  scale_fill_manual(
    values = cell_colors
  ) +

  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.05))
  ) +

  coord_cartesian(
    ylim = c(0, 100)
  ) +

  labs(
    title = "Anatomical distribution of distal nephron cell types",
    subtitle = "Mean of two biological replicates",
    x = NULL,
    y = "Percent of each cell type"
  ) +

  theme_classic(
    base_size = 13
  ) +

  theme(
    legend.position = "none",

    strip.background = element_blank(),

    strip.text = element_text(
      size = 12,
      face = "bold"
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black",
      size = 10
    ),

    axis.text.y = element_text(
      color = "black",
      size = 9
    ),

    axis.title.y = element_text(
      size = 14
    ),

    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    panel.spacing = grid::unit(
      1.2,
      "lines"
    )
  )

print(p_distribution_combined)

# ============================================================
# 10. OPTIONAL: SHOW BOTH BIOLOGICAL REPLICATES
# ============================================================

p_distribution_replicates <- p_distribution_combined +

  geom_point(
    data = sample_percentages,
    aes(
      x = Compartment,
      y = Percent
    ),
    inherit.aes = FALSE,

    position = position_jitter(
      width = 0.07,
      height = 0,
      seed = 123
    ),

    size = 1.6,
    color = "black",
    alpha = 0.7
  )

print(p_distribution_replicates)

# ============================================================
# 11. EXPORT FIGURES AND DATA
# ============================================================


# SVG - Average of two biological replicates
ggsave(
  filename = "Xenium_Anatomical_Distribution_Combined.svg",
  plot = p_distribution_combined,
  device = svglite::svglite,
  width = 9,
  height = 12,
  units = "in",
  bg = "white"
)

# SVG - Average + replicate points
ggsave(
  filename = "Xenium_Anatomical_Distribution_Replicates.svg",
  plot = p_distribution_replicates,
  device = svglite::svglite,
  width = 9,
  height = 12,
  units = "in",
  bg = "white"
)

# CSV - Per-sample percentages
write.csv(
  sample_percentages,
  "Xenium_Anatomical_Distribution_PerSample.csv",
  row.names = FALSE
)

# CSV - Mean and SD of the two samples
write.csv(
  average_percentages,
  "Xenium_Anatomical_Distribution_Mean_SD.csv",
  row.names = FALSE
)

cat("\n======================================\n")
cat("EXPORT COMPLETED\n")
cat("======================================\n")

cat("\nFiles saved in:\n")
cat(getwd(), "\n")

cat("\nExported files:\n")
cat("Xenium_Anatomical_Distribution_Combined.svg\n")
cat("Xenium_Anatomical_Distribution_Replicates.svg\n")
cat("Xenium_Anatomical_Distribution_PerSample.csv\n")
cat("Xenium_Anatomical_Distribution_Mean_SD.csv\n")
