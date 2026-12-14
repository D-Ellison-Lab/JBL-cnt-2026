# Figure 2. Distal tubule enrichment resolves transcriptionally distinct epithelial populations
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
# Fig. 2A: UMAP of all annotated clusters
# ============================================================================

# ------------------------------------------------------------------
# 1. Prepare cell cluster annotations
# ------------------------------------------------------------------

# Creeated a new metadata column with contents of seurat_clusters 
SO_1$clusters <- SO_1$seurat_clusters

# Annotate original Seurat clusters
SO_1@meta.data <- SO_1@meta.data %>%
  mutate(
    clusters = dplyr::case_when(
      seurat_clusters == 0  ~ "DCT1_1",
      seurat_clusters == 1  ~ "DCT2",
      seurat_clusters == 2  ~ "DCT1_2",
      seurat_clusters == 3  ~ "CNT_1",
      seurat_clusters == 4  ~ "DCT1_3",
      seurat_clusters == 5  ~ "CNT_T",
      seurat_clusters == 6  ~ "CNT_2",
      seurat_clusters == 7  ~ "PC-CD",
      seurat_clusters == 8  ~ "ICB_1",
      seurat_clusters == 9  ~ "PC-IMCD_2",
      seurat_clusters == 10 ~ "DCT1_4",
      seurat_clusters == 11 ~ "ICA_1",
      seurat_clusters == 12 ~ "URO_1",
      seurat_clusters == 13 ~ "ICA_2",
      seurat_clusters == 14 ~ "ICB_2",
      seurat_clusters == 15 ~ "ICB_3",
      seurat_clusters == 16 ~ "PC-IMCD_1",
      seurat_clusters == 17 ~ "ICA_3",
      seurat_clusters == 18 ~ "URO_2",
      seurat_clusters == 19 ~ "Prolif",
    )
  )

# Split proliferating cells based on UMAP position
SO_1$UMAP_2 <- Embeddings(SO_1, "umap")[, 2]

SO_1@meta.data <- SO_1@meta.data %>%
  mutate(
    clusters = dplyr::case_when(
      clusters == "Prolif" & UMAP_2 < 3  ~ "CNT_Prolif",
      clusters == "Prolif" & UMAP_2 >= 3 ~ "DCT_Prolif",
      .default = clusters
    )
  )

# ------------------------------------------------------------------
# 2. Define cell type color palette
# ------------------------------------------------------------------

celltype_colors.1 <- c(

  # Distal convoluted tubule 1 (DCT1)
  "DCT1_1" = "#179A8E",
  "DCT1_2" = "#277A68",
  "DCT1_3" = "#70B69B",
  "DCT1_4" = "#A3C9A8",

  # Distal convoluted tubule 2 (DCT2)
  "DCT2" = "#C33C2E",

  # Connecting tubule (CNT)
  "CNT_1" = "#56B4E9",
  "CNT_T" = "#2F73B7",
  "CNT_2" = "#4DBBD5",

  # Principal cells (PC)
  "PC-CD"     = "#232E62",
  "PC-IMCD_1" = "#1B5E20",
  "PC-IMCD_2" = "#43A047",

  # Type A intercalated cells (ICA)
  "ICA_1" = "#C78699",
  "ICA_2" = "#E3B4BF",
  "ICA_3" = "#A76580",
  

  # Type B intercalated cells (ICB)
  "ICB_1" = "#D5B45D",
  "ICB_2" = "#E8CD87",
  "ICB_3" = "#AA8738",

  # Urothelial cells (URO)
  "URO_1" = "#B5AEB3",
  "URO_2" = "#858087",

  # Proliferating cells
  "DCT_Prolif" = "#8E44AD",
  "CNT_Prolif" = "#E4007C"
)


# ------------------------------------------------------------------
# 3. Set cluster order for the legend
# ------------------------------------------------------------------

SO_1$clusters <- factor(
  SO_1$clusters,
  levels = c(
    # DCT
    "DCT1_1",
    "DCT1_2",
    "DCT1_3",
    "DCT1_4",
    "DCT2",

    # CNT
    "CNT_1",
    "CNT_T",
    "CNT_2",

    # Principal cells
    "PC-CD",
    "PC-IMCD_1",
    "PC-IMCD_2",

    # Intercalated cells A
    "ICA_1",
    "ICA_2",
    "ICA_3",

    # Intercalated cells B
    "ICB_1",
    "ICB_2",
    "ICB_3",

    # Urothelial cells
    "URO_1",
    "URO_2",

    # Proliferating cells
    "DCT_Prolif",
    "CNT_Prolif"
  )
)


# ------------------------------------------------------------------
# 4. Generate UMAP
# ------------------------------------------------------------------

f1 <- DimPlot(
  SO_1,
  group.by = "clusters",
  label = FALSE,
  reduction = "umap"
) +
  scale_color_manual(values = celltype_colors.1) +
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

f1

# ------------------------------------------------------------------
# 5. Export figure
# ------------------------------------------------------------------

ggsave(
  filename = here("figure_2A_all_clusters.tiff"),
  plot = f1,
  device = "tiff",
  width = 8,
  height = 5,
  units = "in",
  dpi = 700,
  compression = "lzw"
)

# ============================================================================
# Fig. 2B and 2D-H: feature plots
# p1 Slc12a3 = 2B; p2 Calb1 = 2D; p3 Scnn1g = 2E; p4 Aqp2 = 2F; p5 Trpv5 = 2G; p6 Hsd11b2 = 2H
# ============================================================================

p1<-FeaturePlot(SO_1, "Slc12a3", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p2<-FeaturePlot(SO_1, "Calb1", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p3<-FeaturePlot(SO_1, "Scnn1g", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p4<-FeaturePlot(SO_1, "Aqp2", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p5<-FeaturePlot(SO_1, "Trpv5", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p6<-FeaturePlot(SO_1, "Hsd11b2", reduction = "umap",  cols = c("lightgrey", "darkblue"))

p1
p2
p3
p4
p5
p6


ggsave(here("Featureplot_NCC.tiff"), device = "tiff", plot = p1, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Calb1.tiff"), device = "tiff", plot = p2, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_ENaCg.tiff"), device = "tiff", plot = p3, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Apq2.tiff"), device = "tiff", plot = p4, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Trpv5.tiff"), device = "tiff", plot = p5, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Hsd11b2.tiff"), device = "tiff", plot = p6, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

# ============================================================================
# Fig. 2C: major epithelial populations (Chen et al. canonical marker panel)
# ============================================================================

# ------------------------------------------------------------------
# 1. Create metadata column and annotate cell types
# ------------------------------------------------------------------

# Copy original Seurat cluster identities
SO_1$class_Knepper_markers <- SO_1$seurat_clusters

# Assign broad cell-type annotations based on original Seurat clusters
SO_1@meta.data <- SO_1@meta.data %>%
  mutate(
    class_Knepper_markers = dplyr::case_when(
      as.character(class_Knepper_markers) %in% c("0", "1", "2", "4", "10") ~ "DCT",
      as.character(class_Knepper_markers) %in% c("3", "5", "6") ~ "CNT",
      as.character(class_Knepper_markers) == "7" ~ "PC-CD",
      as.character(class_Knepper_markers) %in% c("9", "16") ~ "PC-IMCD",
      as.character(class_Knepper_markers) %in% c("11", "13", "17") ~ "ICA",
      as.character(class_Knepper_markers) %in% c("8", "14", "15") ~ "ICB",
      as.character(class_Knepper_markers) %in% c("12", "18") ~ "URO",
      as.character(class_Knepper_markers) == "19" ~ "Prolif",
      .default = NA_character_
    )
  )

# Define cell-type order for visualization
celltype_order <- c(
  "DCT", "CNT", "PC-CD", "PC-IMCD",
  "ICA", "ICB", "URO", "Prolif"
)

SO_1$class_Knepper_markers <- factor(
  SO_1$class_Knepper_markers,
  levels = celltype_order
)

# Verify cell-type annotations
table(SO_1$class_Knepper_markers, useNA = "ifany")


# ------------------------------------------------------------------
# 2. Define cell-type color palette
# ------------------------------------------------------------------

celltype_colors.2 <- c(
  "DCT"     = "#E67E22",
  "CNT"     = "#2F73B7",
  "PC-CD"   = "#232E62",
  "PC-IMCD" = "#1B5E20",
  "ICA"     = "#909CC2",
  "ICB"     = "#8ED1C2",
  "URO"     = "#B5AEB3",
  "Prolif"  = "#8E44AD"
)


# ------------------------------------------------------------------
# 3. Generate UMAP
# ------------------------------------------------------------------

f2 <- DimPlot(
  SO_1,
  group.by = "class_Knepper_markers",
  label = FALSE,
  reduction = "umap"
) +
  scale_color_manual(values = celltype_colors.2) +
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

f2


# ------------------------------------------------------------------
# 4. Export figure
# ------------------------------------------------------------------

ggsave(
  here("umap_Knepper.markers.tiff"),
  device = "tiff",
  plot = f2,
  width = 6.5,
  height = 5,
  units = "in",
  dpi = 700,
  compression = "lzw"
)
