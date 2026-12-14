# Supplemental Figure 16. Corticomedullary expression profiles and principal and intercalated cell distribution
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
# Fig. S16B: ICA, ICB and PC counts in 100-um distance bins
# ============================================================================

# ============================================================
# SUPPLEMENTAL FIGURE 12B
# Spatial distribution of ICA, ICB and PC
# Mean of Region1 and Region7
# ============================================================


# ============================================================
# 1. CONFIGURATION
# ============================================================

cell_types_hist <- c("ICA", "ICB", "PC")

cell_colors_hist <- c(
  ICA = "#AD649F",
  ICB = "#B8A65D",
  PC  = "#3A6380"
)

bin_width <- 100
x_min <- -3000
x_max <- 2000

bin_breaks <- seq(x_min, x_max, by = bin_width)
bin_centers <- head(bin_breaks, -1) + bin_width / 2

# ============================================================
# 2. EXTRACT DATA FROM EACH XENIUM SAMPLE
# ============================================================

extract_distance_data <- function(
    object,
    sample_name,
    annotation_col
) {

  md <- object[[]]

  stopifnot(
    annotation_col %in% colnames(md),
    "region" %in% colnames(md)
  )

  # Preferir la distancia sin signo al punto de referencia
  # y aplicar las equivalencias anatómicas actuales.

  if ("dist_from_center" %in% colnames(md)) {

    distance_abs <- abs(as.numeric(md$dist_from_center))

    distance <- ifelse(
      as.character(md$region) == "papilla",
      distance_abs,
      -distance_abs
    )

    distance[!as.character(md$region) %in% c(
      "cortex", "outer_medulla",
      "inner_medulla", "papilla"
    )] <- NA_real_

  } else {

    stop(
      sample_name,
      ": falta dist_from_center. ",
      "Revisa las columnas de distancia del objeto."
    )
  }

  original_type <- as.character(md[[annotation_col]])

  # Agrupar subtipos de ICA, ICB y PC
  cell_type <- rep(NA_character_, length(original_type))

  cell_type[grepl("^ICA($|[-_. ])", original_type)] <- "ICA"
  cell_type[grepl("^ICB($|[-_. ])", original_type)] <- "ICB"
  cell_type[grepl("^(PC|CD)($|[-_. ])", original_type)] <- "PC"

  df <- data.frame(
    Sample = sample_name,
    CellType = cell_type,
    Distance = distance
  )

  df <- df[
    !is.na(df$CellType) &
    is.finite(df$Distance),
  ]

  cat("\n========================\n")
  cat(sample_name, "\n")
  cat("========================\n")

  print(table(df$CellType))

  print(summary(df$Distance))

  return(df)
}

# ============================================================
# 3. LOAD BOTH BIOLOGICAL REPLICATES
# ============================================================

distance_R1 <- extract_distance_data(
  SO_R1,
  "Region1",
  "subclass.distal.l3"
)

distance_R7 <- extract_distance_data(
  SO_R7,
  "Region7",
  "subclass3.distal"
)

distance_all <- dplyr::bind_rows(
  distance_R1,
  distance_R7
)

# ============================================================
# 4. ASSIGN DISTANCE BINS
# ============================================================

distance_all <- distance_all %>%
  dplyr::filter(
    Distance >= x_min,
    Distance < x_max
  ) %>%
  dplyr::mutate(
    Bin_index = findInterval(Distance, bin_breaks),
    Bin_center = bin_centers[Bin_index]
  )

# ============================================================
# 5. COUNT CELLS BY SAMPLE AND BIN
# ============================================================

hist_counts <- dplyr::count(
  distance_all,
  Sample,
  CellType,
  Bin_center,
  name = "N_cells"
)

# Include bins without cells
all_bins <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  CellType = cell_types_hist,
  Bin_center = bin_centers
)

hist_counts <- dplyr::left_join(
  all_bins,
  hist_counts,
  by = c("Sample", "CellType", "Bin_center")
)

hist_counts$N_cells[is.na(hist_counts$N_cells)] <- 0L

# ============================================================
# 6. MEAN ACROSS BIOLOGICAL REPLICATES
# ============================================================

hist_average <- hist_counts %>%
  dplyr::group_by(
    CellType,
    Bin_center
  ) %>%
  dplyr::summarise(
    Mean_cells = mean(N_cells),
    SD_cells = sd(N_cells),
    .groups = "drop"
  )

hist_average$CellType <- factor(
  hist_average$CellType,
  levels = cell_types_hist
)

# ============================================================
# 7. PLOT THE THREE HISTOGRAMS
# ============================================================

p_spatial_histograms <- ggplot(
  hist_average,
  aes(
    x = Bin_center,
    y = Mean_cells,
    fill = CellType
  )
) +

  geom_col(
    width = bin_width,
    color = NA
  ) +

  geom_vline(
    xintercept = 0,
    color = "red",
    linewidth = 0.5
  ) +

  facet_grid(
    CellType ~ .,
    scales = "free_y"
  ) +

  scale_fill_manual(
    values = cell_colors_hist
  ) +

  scale_x_continuous(
    breaks = seq(-3000, 2000, 500)
  ) +

  coord_cartesian(
    xlim = c(x_min, x_max)
  ) +

  labs(
    title = "Spatial distribution of ICA, ICB and PC",
    subtitle = "Mean of two biological replicates",
    x = "Distance from ISOM-IM junction (µm)",
    y = "Mean number of cells / 100 µm"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = element_text(
      size = 9
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    panel.spacing = grid::unit(1, "lines")
  )

print(p_spatial_histograms)

# ============================================================
# 8. EXPORT SVG AND CSV
# ============================================================


ggsave(
  filename = "Xenium_ICA_ICB_PC_Spatial_Distribution.svg",
  plot = p_spatial_histograms,
  device = svglite::svglite,
  width = 10,
  height = 10,
  units = "in",
  bg = "white"
)

write.csv(
  hist_counts,
  "Xenium_Spatial_Distribution_PerSample.csv",
  row.names = FALSE
)

write.csv(
  hist_average,
  "Xenium_Spatial_Distribution_Mean_SD.csv",
  row.names = FALSE
)

cat("\nFiles saved in:\n", getwd(), "\n")


# ============================================================
# EXPORT PNG - HIGH RESOLUTION (600 DPI)
# ============================================================

ggsave(
  filename = "Xenium_ICA_ICB_PC_Spatial_Distribution.png",
  plot = p_spatial_histograms,
  device = "png",
  width = 10,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)

cat("PNG saved in:", getwd(), "\n")

# ============================================================================
# Fig. S16A: Avpr2, Aqp2, Calb1 and Trpv5 expression in 250-um distance bins
# ============================================================================

# ============================================================
# SUPPLEMENTAL FIGURE 12A
# Spatial gene expression along OM-IM axis
#
# Region1 + Region7
# Mean of two biological replicates
#
# Genes:
# Avpr2, Aqp2, Calb1, Trpv5
#
# Export: SVG + PNG 600 dpi + CSV
# ============================================================


# ============================================================
# 1. CONFIGURATION
# ============================================================

genes_plot <- c(
  "Avpr2",
  "Aqp2",
  "Calb1",
  "Trpv5"
)

# Distance settings
x_min <- -3000
x_max <- 2000

# Bin size in micrometers
bin_width <- 250

bin_breaks <- seq(
  x_min,
  x_max,
  by = bin_width
)

bin_centers <- head(bin_breaks, -1) + bin_width / 2

# Expression assay
expression_assay <- "SCT"

# Distance metadata column
distance_col <- "dist_from_center"

# Minimum number of cells per bin and sample
min_cells <- 1L

# ============================================================
# 2. EXTRACT EXPRESSION AND DISTANCE
# ============================================================

extract_gene_expression <- function(
    object,
    sample_name
) {

  md <- object[[]]

  stopifnot(
    "region" %in% colnames(md),
    distance_col %in% colnames(md)
  )

  if (!expression_assay %in%
      SeuratObject::Assays(object)) {

    stop(
      sample_name,
      ": no existe el assay ",
      expression_assay
    )
  }

  assay_obj <- object[[expression_assay]]

  if (!"data" %in% SeuratObject::Layers(
    assay_obj,
    search = NA
  )) {
    stop(
      sample_name,
      ": no existe la capa SCT/data"
    )
  }

  # Extract expression matrix
  expr <- SeuratObject::LayerData(
    assay_obj,
    layer = "data"
  )

  missing_genes <- setdiff(
    genes_plot,
    rownames(expr)
  )

  if (length(missing_genes) > 0) {
    stop(
      sample_name,
      ": faltan genes en SCT/data: ",
      paste(missing_genes, collapse = ", ")
    )
  }

  cells <- intersect(
    colnames(expr),
    rownames(md)
  )

  expr <- as.matrix(
    t(expr[genes_plot, cells, drop = FALSE])
  )

  # ==========================================================
  # DISTANCE
  # ==========================================================

  original_region <- as.character(
    md[cells, "region"]
  )

  original_distance <- as.numeric(
    md[cells, distance_col]
  )

  # Exclude fat and unknown regions
  valid_regions <- c(
    "cortex",
    "outer_medulla",
    "inner_medulla",
    "papilla"
  )

  # Same provisional sign convention as the earlier
  # histogram analysis:
  # Cortex / OSOM / ISOM: negative
  # Papilla (inner medulla): positive
  #
  # IMPORTANT: This does not establish that distance zero
  # is the true OM-IM anatomical junction.

  distance <- ifelse(
    original_region == "papilla",
    abs(original_distance),
    -abs(original_distance)
  )

  valid <- (
    original_region %in% valid_regions &
    is.finite(distance)
  )

  # ==========================================================
  # BUILD DATA FRAME
  # ==========================================================

  df <- data.frame(
    Sample = sample_name,
    Cell = cells,
    Region = original_region,
    Distance = distance,
    expr,
    check.names = FALSE
  )

  df <- df[valid, , drop = FALSE]

  # Convert to long format
  df_long <- tidyr::pivot_longer(
    df,
    cols = dplyr::all_of(genes_plot),
    names_to = "Gene",
    values_to = "Expression"
  )

  cat("\n====================================\n")
  cat("SAMPLE:", sample_name, "\n")
  cat("====================================\n")

  cat("Cells included:", sum(valid), "\n")
  cat("Distance summary:\n")
  print(summary(df$Distance))

  cat("Anatomical regions:\n")
  print(table(df$Region))

  return(df_long)
}

# ============================================================
# 3. EXTRACT BOTH BIOLOGICAL REPLICATES
# ============================================================

expression_R1 <- extract_gene_expression(
  SO_R1,
  "Region1"
)

expression_R7 <- extract_gene_expression(
  SO_R7,
  "Region7"
)

expression_all <- dplyr::bind_rows(
  expression_R1,
  expression_R7
)

# ============================================================
# 4. ASSIGN DISTANCE BINS
# ============================================================

expression_all <- expression_all %>%
  dplyr::filter(
    Distance >= x_min,
    Distance < x_max,
    is.finite(Expression)
  ) %>%
  dplyr::mutate(
    Bin_index = floor(
      (Distance - x_min) / bin_width
    ) + 1L,
    Bin_center = bin_centers[Bin_index]
  )

# ============================================================
# 5. MEAN EXPRESSION PER SAMPLE AND BIN
# ============================================================

sample_expression <- expression_all %>%
  dplyr::group_by(
    Sample,
    Gene,
    Bin_center
  ) %>%
  dplyr::summarise(
    Mean_expression = mean(Expression),
    N_cells = dplyr::n(),
    .groups = "drop"
  )

# ============================================================
# 6. COMPLETE ALL BINS
# ============================================================

all_combinations <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  Gene = genes_plot,
  Bin_center = bin_centers
)

sample_expression <- dplyr::left_join(
  all_combinations,
  sample_expression,
  by = c(
    "Sample",
    "Gene",
    "Bin_center"
  )
)

sample_expression$N_cells[
  is.na(sample_expression$N_cells)
] <- 0L

# Do not treat missing bins as zero expression
sample_expression$Mean_expression[
  sample_expression$N_cells < min_cells
] <- NA_real_

# ============================================================
# 7. MEAN OF TWO BIOLOGICAL REPLICATES
# ============================================================

average_expression <- sample_expression %>%
  dplyr::group_by(
    Gene,
    Bin_center
  ) %>%
  dplyr::summarise(
    N_replicates = sum(!is.na(Mean_expression)),

    Mean_expression = if (
      all(!is.na(Mean_expression))
    ) {
      mean(Mean_expression)
    } else {
      NA_real_
    },

    SD_expression = if (
      all(!is.na(Mean_expression))
    ) {
      sd(Mean_expression)
    } else {
      NA_real_
    },

    .groups = "drop"
  )

average_expression$Gene <- factor(
  average_expression$Gene,
  levels = genes_plot
)

cat("\n====================================\n")
cat("AVERAGE EXPRESSION\n")
cat("====================================\n")

print(
  average_expression,
  n = Inf
)

# ============================================================
# 8. GENERATE FIGURE 12A
# ============================================================

p_expression_combined <- ggplot(
  average_expression,
  aes(
    x = Bin_center,
    y = Mean_expression
  )
) +

  geom_line(
    color = "black",
    linewidth = 0.8
  ) +

  geom_point(
    color = "black",
    size = 1.8
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.5
  ) +

  facet_wrap(
    ~ Gene,
    ncol = 2,
    scales = "free_y"
  ) +

  scale_x_continuous(
    breaks = seq(-3000, 2000, 500)
  ) +

  coord_cartesian(
    xlim = c(x_min, x_max)
  ) +

  labs(
    title = "Spatial expression of distal tubule markers",
    subtitle = "Mean of two Xenium biological replicates",
    x = "Distance from reference",
    y = "Mean SCT expression"
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 13
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9,
      color = "black"
    ),

    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),

    axis.title = element_text(
      size = 13,
      color = "black"
    ),

    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),

    plot.subtitle = element_text(
      hjust = 0.5
    ),

    panel.spacing = grid::unit(
      1.5,
      "lines"
    )
  )

print(p_expression_combined)

# ============================================================
# 9. EXPORT SVG
# ============================================================


ggsave(
  filename = "Xenium_Spatial_Gene_Expression_Combined.svg",
  plot = p_expression_combined,
  device = svglite::svglite,
  width = 10,
  height = 7,
  units = "in",
  bg = "white"
)

# ============================================================
# 10. EXPORT PNG 600 DPI
# ============================================================

ggsave(
  filename = "Xenium_Spatial_Gene_Expression_Combined.png",
  plot = p_expression_combined,
  device = "png",
  width = 10,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ============================================================
# 11. EXPORT DATA TABLES
# ============================================================

write.csv(
  sample_expression,
  "Xenium_Gene_Expression_PerSample.csv",
  row.names = FALSE
)

write.csv(
  average_expression,
  "Xenium_Gene_Expression_Mean_SD.csv",
  row.names = FALSE
)

cat("\n====================================\n")
cat("FIGURE 12A EXPORTED\n")
cat("====================================\n")
cat("Files saved in:\n")
cat(getwd(), "\n")
