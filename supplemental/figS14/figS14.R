# Supplemental Figure 14. Heterotypic spatial adjacency of distal tubule cell types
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
library(tidyr)
library(dbscan)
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
# Fig. S14A (part 1): heterotypic neighbors within 20 um, cortical DCT2, CNT1, CNTT, CNT2, PC-CD
# ============================================================================

# ============================================================
# 1. PARAMETERS
# ============================================================

cell_types <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

radius_um <- 20

# ============================================================
# 2. EXTRACT SPATIAL DATA
# ============================================================

get_spatial_cells <- function(obj, sample_name) {

  df <- obj[[]]

  df$cell_id <- rownames(df)
  df$celltype <- as.character(df$subclass.CNT)

  df <- df %>%
    filter(
      region == "cortex",
      celltype %in% cell_types,
      is.finite(x_centroid),
      is.finite(y_centroid)
    ) %>%
    mutate(sample_id = sample_name)

  if (nrow(df) < 2) {
    stop(paste("Too few cells in", sample_name))
  }

  df
}

spatial_R1 <- get_spatial_cells(SO_R1, "Region1")
spatial_R7 <- get_spatial_cells(SO_R7, "Region7")

print(table(spatial_R1$celltype))
print(table(spatial_R7$celltype))

# ============================================================
# 3. COMPUTE HETEROTYPIC NEIGHBOR MATRIX
# ============================================================

calculate_neighbors <- function(df, radius_um) {

  coords <- as.matrix(
    df[, c("x_centroid", "y_centroid")]
  )

  # Find cells within the spatial radius
  nn <- dbscan::frNN(
    coords,
    eps = radius_um,
    sort = FALSE
  )

  counts <- matrix(
    0,
    nrow = length(cell_types),
    ncol = length(cell_types),
    dimnames = list(cell_types, cell_types)
  )

  source_types <- df$celltype

  for (i in seq_len(nrow(df))) {

    neighbors <- nn$id[[i]]

    # Exclude self
    neighbors <- neighbors[neighbors != i]

    if (length(neighbors) == 0) next

    source <- source_types[i]
    neighbor_types <- source_types[neighbors]

    # Count only heterotypic relationships
    neighbor_types <- neighbor_types[
      neighbor_types != source
    ]

    if (length(neighbor_types) == 0) next

    tab <- table(
      factor(neighbor_types, levels = cell_types)
    )

    counts[source, ] <- counts[source, ] +
      as.numeric(tab)
  }

  # Row-normalize: fraction of heterotypic neighbors
  fractions <- counts

  totals <- rowSums(counts)

  for (i in seq_along(cell_types)) {

    if (totals[i] > 0) {
      fractions[i, ] <- counts[i, ] / totals[i]
    } else {
      fractions[i, ] <- NA_real_
    }
  }

  diag(fractions) <- NA_real_

  list(
    counts = counts,
    fractions = fractions,
    totals = totals
  )
}

# ============================================================
# 4. CALCULATE EACH BIOLOGICAL REPLICATE
# ============================================================

neighbors_R1 <- calculate_neighbors(
  spatial_R1,
  radius_um
)

neighbors_R7 <- calculate_neighbors(
  spatial_R7,
  radius_um
)

# ============================================================
# 5. EQUAL-WEIGHT COMBINED MATRIX
# ============================================================

matrix_R1 <- neighbors_R1$fractions
matrix_R7 <- neighbors_R7$fractions

# Only average entries estimable in both replicates
matrix_combined <- (matrix_R1 + matrix_R7) / 2

diag(matrix_combined) <- NA_real_

cat("\n===== REGION 1 =====\n")
print(round(matrix_R1 * 100, 1))

cat("\n===== REGION 7 =====\n")
print(round(matrix_R7 * 100, 1))

cat("\n===== COMBINED =====\n")
print(round(matrix_combined * 100, 1))

cat("\n===== ELIGIBLE HETEROTYPIC CONNECTIONS =====\n")
print(data.frame(
  CellType = cell_types,
  Region1 = neighbors_R1$totals,
  Region7 = neighbors_R7$totals
))


# ============================================================
# VERIFY CORTEX-ONLY SPATIAL ANALYSIS
# ============================================================

spatial_R1 <- get_spatial_cells(SO_R1, "Region1")
spatial_R7 <- get_spatial_cells(SO_R7, "Region7")

# Confirm all selected cells are cortical
stopifnot(
  all(spatial_R1$region == "cortex"),
  all(spatial_R7$region == "cortex")
)

# Number of cells by sample
cat("\n===== REGION 1 =====\n")
print(table(spatial_R1$region, spatial_R1$celltype))

cat("\n===== REGION 7 =====\n")
print(table(spatial_R7$region, spatial_R7$celltype))

# ============================================================================
# Fig. S14A (part 2): per-sample heatmaps (the combined heatmap is Fig. 5C)
# ============================================================================

# ============================================================
# SPATIAL NEIGHBOR HEATMAPS
# Region1, Region7 and Combined Biological Replicates
#
# X axis: DCT2 -> CNT1 -> CNTt -> CNT2 -> PC-CD
# Y axis: DCT2 (bottom) -> PC-CD (top)
#
# Export: SVG vectorial
# ============================================================


# ============================================================
# 1. CELL TYPE ORDER
# ============================================================

cell_types <- c(
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD"
)

# ============================================================
# 2. HEATMAP FUNCTION
# ============================================================

plot_neighbor_matrix <- function(mat, title) {

  # Verify that all cell types exist in the matrix
  stopifnot(
    all(cell_types %in% rownames(mat)),
    all(cell_types %in% colnames(mat))
  )

  # Reorder matrix rows and columns
  mat <- mat[
    cell_types,
    cell_types,
    drop = FALSE
  ]

  # Convert matrix to long format
  df <- as.data.frame(as.table(mat))

  colnames(df) <- c(
    "Source",
    "Neighbor",
    "Fraction"
  )

  # X axis: LEFT TO RIGHT
  df$Neighbor <- factor(
    df$Neighbor,
    levels = cell_types
  )

  # Y axis: BOTTOM TO TOP
  # DCT2 will appear at the bottom
  df$Source <- factor(
    df$Source,
    levels = cell_types
  )

  # Percentage labels
  df$Label <- ifelse(
    is.na(df$Fraction),
    "",
    paste0(round(df$Fraction * 100), "%")
  )

  # Build heatmap
  p <- ggplot(
    df,
    aes(
      x = Neighbor,
      y = Source,
      fill = Fraction
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 1
    ) +

    geom_text(
      aes(label = Label),
      size = 4,
      color = "black",
      na.rm = TRUE
    ) +

    scale_fill_gradient(
      low = "#FFFDF5",
      high = "#D88A00",
      limits = c(0, 1),
      na.value = "white",
      name = "Fraction of\nheterotypic\nneighbors"
    ) +

    scale_x_discrete(
      limits = cell_types,
      drop = FALSE
    ) +

    scale_y_discrete(
      limits = cell_types,
      drop = FALSE
    ) +

    coord_fixed() +

    labs(
      title = title,
      x = "Neighbor cell type",
      y = "Source cell type"
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 11,
        color = "black"
      ),

      axis.text.y = element_text(
        size = 11,
        color = "black"
      ),

      axis.title = element_text(
        size = 12,
        color = "black"
      ),

      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 13
      ),

      legend.title = element_text(
        size = 10
      ),

      legend.text = element_text(
        size = 10
      )
    )

  return(p)
}

# ============================================================
# 3. GENERATE ALL THREE HEATMAPS
# ============================================================

p_neighbors_R1 <- plot_neighbor_matrix(
  matrix_R1,
  "Region 1 - Spatial adjacency"
)

p_neighbors_R7 <- plot_neighbor_matrix(
  matrix_R7,
  "Region 7 - Spatial adjacency"
)

p_neighbors_combined <- plot_neighbor_matrix(
  matrix_combined,
  "Combined biological replicates - Spatial adjacency"
)

# ============================================================
# 4. DISPLAY
# ============================================================

print(p_neighbors_R1)

print(p_neighbors_R7)

print(p_neighbors_combined)

# ============================================================
# 5. VERIFY CNT2 ROW
# ============================================================

cat("\n===== CNT2 row - Region1 =====\n")

print(
  round(matrix_R1["CNT2", cell_types] * 100, 1)
)

cat("\n===== CNT2 row - Region7 =====\n")

print(
  round(matrix_R7["CNT2", cell_types] * 100, 1)
)

cat("\n===== CNT2 row - Combined =====\n")

print(
  round(matrix_combined["CNT2", cell_types] * 100, 1)
)

# ============================================================
# 6. EXPORT ALL THREE HEATMAPS AS SVG
# ============================================================

# Install svglite if needed

plots <- list(
  Region1 = p_neighbors_R1,
  Region7 = p_neighbors_R7,
  Combined = p_neighbors_combined
)

for (nm in names(plots)) {

  ggsave(
    filename = paste0(nm, "_Spatial_Adjacency.svg"),
    plot = plots[[nm]],
    device = svglite::svglite,
    width = 4,
    height = 3,
    units = "in",
    bg = "white"
  )

}

# ============================================================
# 7. CONFIRM OUTPUT LOCATION
# ============================================================

cat("\n========================================\n")
cat("ALL SVG FILES EXPORTED SUCCESSFULLY\n")
cat("========================================\n")

cat("Output directory:\n")
cat(getwd(), "\n")

cat("\nFiles:\n")
cat("Region1_Spatial_Adjacency.svg\n")
cat("Region7_Spatial_Adjacency.svg\n")
cat("Combined_Spatial_Adjacency.svg\n")

# ============================================================================
# Fig. S14B: heterotypic adjacency among all distal populations, both samples combined
# ============================================================================

# ============================================================
# SPATIAL NEIGHBOR ANALYSIS - ALL CELL TYPES
#
# Samples: Region1 and Region7
# Mouse Xenium spatial transcriptomics
#
# Radius: 20 um
# Heterotypic neighbors only
# Combined: equal-weight biological replicate mean
#
# Outputs:
#  - Region1 adjacency matrix
#  - Region7 adjacency matrix
#  - Combined adjacency matrix
#  - SVG + PNG (600 dpi)
#  - CSV tables
# ============================================================


stopifnot(
  exists("SO_R1"),
  exists("SO_R7")
)

# ============================================================
# 1. CONFIGURATION
# ============================================================

radius_um <- 20

# "all" = Cortex, OSOM, ISOM, Inner medulla
# "cortex" = only cortical cells, as in the previous analysis

analysis_scope <- "all"

# Original Xenium annotation columns
annotation_cols <- c(
  Region1 = "subclass.distal.l3",
  Region7 = "subclass3.distal"
)

# Preferred cell-type order
preferred_types <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC",
  "ICA",
  "ICB",
  "URO"
)

# Anatomical regions to include
valid_regions <- c(
  "cortex",
  "outer_medulla",
  "inner_medulla",
  "papilla"
)

# Output directory
out_dir <- file.path(
  getwd(),
  paste0(
    "Xenium_All_CellTypes_Neighbors_",
    analysis_scope
  )
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 2. HARMONIZE CELL-TYPE ANNOTATIONS
# ============================================================

harmonize_neighbor_types <- function(x) {

  x <- trimws(as.character(x))
  out <- x

  # Merge subclusters belonging to the same cell type
  for (type in c(
    "DCT1", "DCT2",
    "CNT1", "CNTt", "CNT2",
    "ICA", "ICB", "URO"
  )) {

    pattern <- paste0(
      "^", type, "($|[-_. ])"
    )

    idx <- !is.na(x) & grepl(
      pattern, x
    )

    out[idx] <- type
  }

  # Broad collecting-duct / PC group
  # Note: CD in Region7 is not necessarily only PC-CD.
  pc_idx <- !is.na(x) & grepl(
    "^(CD|PC)($|[-_. ])",
    x
  )

  out[pc_idx] <- "PC"

  # Exclude ambiguous annotations, but retain
  # other recognized types without silently dropping them.
  exclude <- !is.na(x) & grepl(
    "doublet|multiplet|unassigned|unknown",
    x,
    ignore.case = TRUE
  )

  out[exclude] <- NA_character_
  out[!is.na(out) & !nzchar(out)] <- NA_character_

  out
}

# ============================================================
# 3. EXTRACT SPATIAL DATA
# ============================================================

extract_spatial_cells <- function(
    object,
    sample_name,
    annotation_col
) {

  md <- object[[]]

  required_cols <- c(
    annotation_col,
    "region",
    "x_centroid",
    "y_centroid"
  )

  stopifnot(
    all(required_cols %in% colnames(md))
  )

  original_regions <- as.character(md$region)

  unknown_regions <- setdiff(
    unique(original_regions[!is.na(original_regions)]),
    c(valid_regions, "fat")
  )

  if (length(unknown_regions) > 0) {
    stop(
      sample_name,
      ": unknown anatomical regions: ",
      paste(unknown_regions, collapse = ", ")
    )
  }

  df <- data.frame(
    Cell = rownames(md),
    Sample = sample_name,
    CellType = harmonize_neighbor_types(
      md[[annotation_col]]
    ),
    OriginalType = as.character(
      md[[annotation_col]]
    ),
    Region = original_regions,
    X = as.numeric(md$x_centroid),
    Y = as.numeric(md$y_centroid),
    stringsAsFactors = FALSE
  )

  # Exclude fat and unknown anatomical regions
  keep <- !is.na(df$Region) &
    df$Region %in% valid_regions

  if (analysis_scope == "cortex") {
    keep <- keep & df$Region == "cortex"
  }

  # Exclude unassigned cell types and invalid coordinates
  keep <- keep &
    !is.na(df$CellType) &
    is.finite(df$X) &
    is.finite(df$Y)

  df <- df[keep, , drop = FALSE]

  if (nrow(df) < 2L) {
    stop(sample_name, ": fewer than two eligible cells.")
  }

  cat("\n======================================\n")
  cat("SAMPLE:", sample_name, "\n")
  cat("======================================\n")

  cat("Cells included:", nrow(df), "\n")

  cat("\nCell types:\n")
  print(sort(table(df$CellType), decreasing = TRUE))

  cat("\nAnatomical regions:\n")
  print(table(df$Region))

  df
}

# ============================================================
# 4. EXTRACT BOTH BIOLOGICAL REPLICATES
# ============================================================

spatial_R1 <- extract_spatial_cells(
  SO_R1,
  "Region1",
  annotation_cols[["Region1"]]
)

spatial_R7 <- extract_spatial_cells(
  SO_R7,
  "Region7",
  annotation_cols[["Region7"]]
)

# ============================================================
# 5. BUILD COMMON CELL-TYPE LIST
# ============================================================

all_detected_types <- sort(unique(c(
  spatial_R1$CellType,
  spatial_R7$CellType
)))

additional_types <- setdiff(
  all_detected_types,
  preferred_types
)

cell_types_all <- c(
  preferred_types[
    preferred_types %in% all_detected_types
  ],
  additional_types
)

cat("\n======================================\n")
cat("CELL TYPES USED IN THE ANALYSIS\n")
cat("======================================\n")

print(cell_types_all)

if (length(additional_types) > 0L) {
  cat("\nAdditional annotated types retained:\n")
  print(additional_types)
}

# ============================================================
# 6. CALCULATE SPATIAL NEIGHBORS
# ============================================================

calculate_neighbor_matrix <- function(
    df,
    cell_types,
    radius_um = 20
) {

  # Coordinates in micrometers
  coords <- as.matrix(
    df[, c("X", "Y")]
  )

  storage.mode(coords) <- "double"

  # Fixed-radius nearest neighbors
  nn <- dbscan::frNN(
    coords,
    eps = radius_um,
    sort = FALSE
  )

  # Source-cell and neighbor-cell types
  types <- as.character(df$CellType)

  # Directed heterotypic contact counts
  count_mat <- matrix(
    0,
    nrow = length(cell_types),
    ncol = length(cell_types),
    dimnames = list(
      Source = cell_types,
      Neighbor = cell_types
    )
  )

  for (i in seq_along(nn$id)) {

    neighbors <- nn$id[[i]]

    if (length(neighbors) == 0L) {
      next
    }

    # Exclude self
    neighbors <- neighbors[neighbors != i]

    if (length(neighbors) == 0L) {
      next
    }

    source_type <- types[i]
    neighbor_types <- types[neighbors]

    # Exclude homotypic neighbors
    neighbor_types <- neighbor_types[
      neighbor_types != source_type
    ]

    if (length(neighbor_types) == 0L) {
      next
    }

    # Count heterotypic neighbors by type
    additions <- tabulate(
      match(neighbor_types, cell_types),
      nbins = length(cell_types)
    )

    count_mat[source_type, ] <-
      count_mat[source_type, ] + additions
  }

  # ==========================================================
  # NORMALIZE EACH SOURCE ROW
  # ==========================================================

  fraction_mat <- matrix(
    NA_real_,
    nrow = length(cell_types),
    ncol = length(cell_types),
    dimnames = dimnames(count_mat)
  )

  row_totals <- rowSums(count_mat)

  for (i in seq_along(cell_types)) {

    if (row_totals[i] > 0) {

      fraction_mat[i, ] <-
        count_mat[i, ] / row_totals[i]
    }
  }

  # Same-type cells excluded
  diag(fraction_mat) <- NA_real_

  # Verify that every informative row sums to 1
  informative <- row_totals > 0

  if (any(informative)) {
    stopifnot(
      all(
        abs(
          rowSums(
            fraction_mat[informative, , drop = FALSE],
            na.rm = TRUE
          ) - 1
        ) < 1e-8
      )
    )
  }

  list(
    counts = count_mat,
    fractions = fraction_mat,
    cells_per_type = table(
      factor(types, levels = cell_types)
    ),
    heterotypic_contacts = sum(count_mat),
    neighbor_radius_um = radius_um
  )
}

# ============================================================
# 7. RUN REGION1 AND REGION7
# ============================================================

neighbors_R1_all <- calculate_neighbor_matrix(
  spatial_R1,
  cell_types_all,
  radius_um
)

neighbors_R7_all <- calculate_neighbor_matrix(
  spatial_R7,
  cell_types_all,
  radius_um
)

# ============================================================
# 8. EXTRACT FRACTION MATRICES
# ============================================================

matrix_R1_alltypes <- neighbors_R1_all$fractions

matrix_R7_alltypes <- neighbors_R7_all$fractions

cat("\n======================================\n")
cat("REGION1 - SPATIAL ADJACENCY (%)\n")
cat("======================================\n")

print(
  round(matrix_R1_alltypes * 100, 1)
)

cat("\n======================================\n")
cat("REGION7 - SPATIAL ADJACENCY (%)\n")
cat("======================================\n")

print(
  round(matrix_R7_alltypes * 100, 1)
)

# ============================================================
# 9. COMBINE BIOLOGICAL REPLICATES
# ============================================================

# Equal-weight mean of sample-level fractions.
# If a source type has no heterotypic contacts in one
# sample, its combined row remains NA rather than
# treating the missing sample as zero.

matrix_combined_alltypes <- (
  matrix_R1_alltypes +
  matrix_R7_alltypes
) / 2

diag(matrix_combined_alltypes) <- NA_real_

cat("\n======================================\n")
cat("COMBINED BIOLOGICAL REPLICATES (%)\n")
cat("======================================\n")

print(
  round(matrix_combined_alltypes * 100, 1)
)

# ============================================================
# 10. HEATMAP FUNCTION
# ============================================================

plot_neighbor_matrix_all <- function(
    mat,
    title
) {

  df <- as.data.frame(
    as.table(mat)
  )

  colnames(df) <- c(
    "Source",
    "Neighbor",
    "Fraction"
  )

  # X: left to right
  df$Neighbor <- factor(
    df$Neighbor,
    levels = cell_types_all
  )

  # Y: bottom to top
  # DCT1 at bottom, followed by DCT2, CNT1, etc.
  df$Source <- factor(
    df$Source,
    levels = cell_types_all
  )

  df$Label <- ifelse(
    is.na(df$Fraction),
    "",
    paste0(round(df$Fraction * 100), "%")
  )

  ggplot(
    df,
    aes(
      x = Neighbor,
      y = Source,
      fill = Fraction
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.7
    ) +

    geom_text(
      aes(label = Label),
      size = 3.2,
      na.rm = TRUE
    ) +

    scale_fill_gradient(
      low = "#FFFDF5",
      high = "#D88A00",
      limits = c(0, 1),
      na.value = "white",
      name = "Fraction of\nheterotypic\nneighbors"
    ) +

    scale_x_discrete(
      limits = cell_types_all,
      drop = FALSE
    ) +

    scale_y_discrete(
      limits = cell_types_all,
      drop = FALSE
    ) +

    coord_fixed() +

    labs(
      title = title,
      subtitle = paste(
        "Radius:", radius_um,
        "µm | Heterotypic neighbors"
      ),
      x = "Neighbor cell type",
      y = "Source cell type"
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        color = "black"
      ),

      axis.text.y = element_text(
        color = "black"
      ),

      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),

      plot.subtitle = element_text(
        hjust = 0.5
      )
    )
}

# ============================================================
# 11. GENERATE THREE HEATMAPS
# ============================================================

p_neighbors_R1_alltypes <- plot_neighbor_matrix_all(
  matrix_R1_alltypes,
  "Region 1 - All cell types"
)

p_neighbors_R7_alltypes <- plot_neighbor_matrix_all(
  matrix_R7_alltypes,
  "Region 7 - All cell types"
)

p_neighbors_combined_alltypes <- plot_neighbor_matrix_all(
  matrix_combined_alltypes,
  "Combined biological replicates - All cell types"
)

print(p_neighbors_R1_alltypes)
print(p_neighbors_R7_alltypes)
print(p_neighbors_combined_alltypes)

# ============================================================
# 12. EXPORT SVG AND PNG 600 DPI
# ============================================================

plots_all <- list(
  Region1 = p_neighbors_R1_alltypes,
  Region7 = p_neighbors_R7_alltypes,
  Combined = p_neighbors_combined_alltypes
)

plot_width <- max(
  9,
  length(cell_types_all) * 0.95
)

plot_height <- max(
  8,
  length(cell_types_all) * 0.85
)

for (nm in names(plots_all)) {

  svg_file <- file.path(
    out_dir,
    paste0(nm, "_All_CellTypes_Neighbors.svg")
  )

  png_file <- file.path(
    out_dir,
    paste0(nm, "_All_CellTypes_Neighbors.png")
  )

  ggplot2::ggsave(
    filename = svg_file,
    plot = plots_all[[nm]],
    device = svglite::svglite,
    width = plot_width,
    height = plot_height,
    units = "in",
    bg = "white"
  )

  ggplot2::ggsave(
    filename = png_file,
    plot = plots_all[[nm]],
    device = "png",
    width = plot_width,
    height = plot_height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

# ============================================================
# 13. EXPORT MATRICES
# ============================================================

write.csv(
  matrix_R1_alltypes,
  file.path(out_dir, "Region1_AllTypes_Fractions.csv")
)

write.csv(
  matrix_R7_alltypes,
  file.path(out_dir, "Region7_AllTypes_Fractions.csv")
)

write.csv(
  matrix_combined_alltypes,
  file.path(out_dir, "Combined_AllTypes_Fractions.csv")
)

# Raw directional neighbor counts
write.csv(
  neighbors_R1_all$counts,
  file.path(out_dir, "Region1_Neighbor_Counts.csv")
)

write.csv(
  neighbors_R7_all$counts,
  file.path(out_dir, "Region7_Neighbor_Counts.csv")
)

# Cells included per type and sample
celltype_counts <- data.frame(
  CellType = cell_types_all,
  Region1 = as.integer(neighbors_R1_all$cells_per_type),
  Region7 = as.integer(neighbors_R7_all$cells_per_type)
)

write.csv(
  celltype_counts,
  file.path(out_dir, "CellType_Counts_PerSample.csv"),
  row.names = FALSE
)

cat("\n======================================\n")
cat("ANALYSIS COMPLETED\n")
cat("======================================\n")

cat("\nCells per type:\n")
print(celltype_counts)

cat("\nResults saved in:\n")
cat(out_dir, "\n")
