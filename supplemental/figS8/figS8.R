# Supplemental Figure 8. Nephron- and ureteric-associated marker expression across CNT populations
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
# Fig. S8A-B: feature plots; p1 Slc2a9 and p3 Hoxd10 = S8A, p2 Ache = S8B
# ============================================================================

p1<-FeaturePlot(SO_1, "Slc2a9", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p2<-FeaturePlot(SO_1, "Ache", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p3<-FeaturePlot(SO_1, "Hoxd10", reduction = "umap",  cols = c("lightgrey", "darkblue"))


p1
p2
p3


ggsave(here("Featureplot_Ache.tiff"), device = "tiff", plot = p2, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')


ggsave(here("Featureplot_Slc2a9.tiff"), device = "tiff", plot = p1, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

ggsave(here("Featureplot_Hoxd10.tiff"), device = "tiff", plot = p3, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

# ============================================================================
# Prerequisite: class_CNT_IC annotation
# ============================================================================

# ============================================================
# 1. Assign cell-type annotations based on Seurat clusters
# ============================================================

# Extract original cluster identities
cluster_ids <- as.character(SO_1$seurat_clusters)

# Define cluster-to-cell-type mapping
cluster_mapping <- c(
  "0"  = "DCT1",
  "1"  = "DCT2",
  "2"  = "DCT1",
  "3"  = "CNT1",
  "4"  = "DCT1",
  "5"  = "CNT_T",
  "6"  = "CNT2",
  "7"  = "PC-CD",
  "8"  = "ICB 1",
  "9"  = "PC-IMCD 2",
  "10" = "DCT1",
  "11" = "ICA 3",
  "12" = "URO",
  "13" = "ICA 1",
  "14" = "ICB 3",
  "15" = "ICB 2",
  "16" = "PC-IMCD 1",
  "17" = "ICA 2",
  "18" = "URO",
  "19" = "Prolif"
)

# Check for unmapped clusters
unmapped <- setdiff(
  unique(cluster_ids),
  names(cluster_mapping)
)

if (length(unmapped) > 0) {
  stop("Unmapped clusters: ", paste(unmapped, collapse = ", "))
}

# Assign cell-type annotations
SO_1$class_CNT_IC <- unname(cluster_mapping[cluster_ids])


# ============================================================
# 2. Identify proliferating cells
# ============================================================

# Identify proliferating cells using annotations
prolif_cells <- colnames(SO_1)[
  SO_1$class_CNT_IC == "Prolif"
]

# Check number of proliferating cells
print(length(prolif_cells))

if (length(prolif_cells) == 0) {
  stop("No proliferating cells found in class_CNT_IC.")
}


# ============================================================
# 3. Classify proliferating cells based on UMAP position
# ============================================================

# Extract UMAP dimension 2
umap_2 <- Embeddings(SO_1, reduction = "umap")[
  colnames(SO_1), 2
]

# Separate proliferating cells according to UMAP position
SO_1@meta.data[prolif_cells, "class_CNT_IC"] <- ifelse(
  umap_2[prolif_cells] < 3,
  "CNT_Prolif",
  "DCT_Prolif"
)


# ============================================================
# 4. Define cell-type order
# ============================================================

SO_1$class_CNT_IC <- factor(
  SO_1$class_CNT_IC,
  levels = c(
    "DCT1",
    "DCT2",
    "CNT1",
    "CNT_T",
    "CNT2",
    "PC-CD",
    "PC-IMCD 1",
    "PC-IMCD 2",
    "ICA 1",
    "ICA 2",
    "ICA 3",
    "ICB 1",
    "ICB 2",
    "ICB 3",
    "URO",
    "DCT_Prolif",
    "CNT_Prolif"
  )
)


# ============================================================
# 5. Verify cell-type annotations
# ============================================================

# Count cells in each annotated population
table(SO_1$class_CNT_IC, useNA = "ifany")

# Verify original clusters and assigned cell types
table(
  SO_1$seurat_clusters,
  SO_1$class_CNT_IC,
  useNA = "ifany"
)

# Check proliferating populations
table(
  SO_1$class_CNT_IC[prolif_cells],
  useNA = "ifany"
)

# ============================================================================
# Fig. S8C: UMAP of all annotated populations
# ============================================================================

# Definir colores con nombres
celltype_colors.3 <- c(
  "DCT1"   = "#179A8E",
  "DCT2"   = "#C33C2E",
  "CNT1" = "#56B4E9",  # CNT1
  "CNT_T" = "#2F73B7",  # CNT2
  "CNT2" = "#4DBBD5",  # CNT3
  "PC-CD"     = "#232E62",
  "PC-IMCD 1"   = "#1B5E20",
  "PC-IMCD 2"   = "#43A047",
  "ICA 1"    = "#909CC2",
  "ICA 2" = "#4F5F99",
  "ICA 3" = "#B8A6D9",
  "ICB 1"    = "#8ED1C2",
  "ICB 2"    = "#267D79",
  "ICB 3"    = "#168AAD",
  "URO"    = "#B5AEB3",
  "DCT_Prolif" = "#8E44AD",
  "CNT_Prolif" = "#E4007C"
)


f1 <- DimPlot(SO_1, group.by = "class_CNT_IC", label = FALSE, reduction = "umap") + 
   scale_color_manual(values = celltype_colors.3) +  # Use the modified palette
  theme(legend.position = "right",
        legend.text = element_text(size = 14),  legend.key.size = unit(0.8, "cm")) +  # Adjust legend text size
  guides(color = guide_legend(override.aes = list(size = 5)))  # Increase the dot size in the legend

f1

ggsave(here("umap_all_cells_Umap_Supplemental_McMahon.tiff"), device = "tiff", plot = f1, width = 6.5, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

# ============================================================================
# Fig. S8D: dot plot of lineage-associated and segment-specific markers (Ransick et al.)
# ============================================================================

f2<-DotPlot(SO_1,
        features = c("Tldc2", "Sh2d4b", "Ntrk1", "Rorb", "Rhbg", "Tshr", "Qpct", "Fetub", "Igfbp5", "Dmrt2", "Nupr1", "Slc8a1", "Slc2a9", "Trpv5", "Cd8a", "Ache", "Mgat4c", "Tmem150c", "Mcoln3"), group.by = "class_CNT_IC", 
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

ggsave(here("Dotplot_Supplemental_McMahon.markers.lineagedistinguising.svg"), plot = f2, device = "svg")
