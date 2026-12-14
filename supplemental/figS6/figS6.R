# Supplemental Figure 6. Canonical markers and sodium transport genes across major distal tubule cell types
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
library(tibble)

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
# Prerequisite: class_distal annotation (from the DEG section)
# ============================================================================

# ============================================================
# 1. Assign cell-type annotations based on Seurat clusters
# ============================================================

# Extract original cluster identities as characters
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
  "8"  = "ICB",
  "9"  = "PC-IMCD",
  "10" = "DCT1",
  "11" = "ICA",
  "12" = "URO",
  "13" = "ICA",
  "14" = "ICB",
  "15" = "ICB",
  "16" = "PC-IMCD",
  "17" = "ICA",
  "18" = "URO",
  "19" = "Prolif"
)

# Check for unmapped clusters
unmapped <- setdiff(
  unique(cluster_ids),
  names(cluster_mapping)
)

if (length(unmapped) > 0) {
  stop(
    "Unmapped clusters: ",
    paste(unmapped, collapse = ", ")
  )
}

# Assign cell-type annotations
SO_1$class_distal <- unname(
  cluster_mapping[cluster_ids]
)

# Define cell-type order
cell_type_levels <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNT_T",
  "CNT2",
  "PC-CD",
  "PC-IMCD",
  "ICA",
  "ICB",
  "URO",
  "Prolif"
)

SO_1$class_distal <- factor(
  SO_1$class_distal,
  levels = cell_type_levels
)


# ============================================================
# 2. Verify cell-type annotations
# ============================================================

# Count cells in each annotated population
print(
  table(SO_1$class_distal, useNA = "ifany")
)

# Verify original clusters and assigned cell types
print(
  table(
    SO_1$seurat_clusters,
    SO_1$class_distal
  )
)


# ============================================================
# 3. Set active identities
# ============================================================

DefaultAssay(SO_1) <- "RNA"

Idents(SO_1) <- "class_distal"

# Verify active identities
print(levels(Idents(SO_1)))

print(table(Idents(SO_1)))

# ============================================================================
# Fig. S6A: UMAP of major distal tubule cell types
# ============================================================================

# Definir colores con nombres
celltype_colors.2 <- c(
  "DCT1"   = "#179A8E",
  "DCT2"   = "#C33C2E",
  "CNT1" = "#56B4E9",  # CNT1
  "CNT_T" = "#2F73B7",  # CNT2
  "CNT2" = "#4DBBD5",  # CNT3
  "PC-CD"     = "#232E62",
  "PC-IMCD"   = "#1B5E20",
  "ICA"    = "#909CC2",
  "ICB"    = "#8ED1C2",
  "URO"    = "#B5AEB3",
  "Prolif" = "#8E44AD"
)


f1 <- DimPlot(SO_1, group.by = "class_distal", label = FALSE, reduction = "umap") + 
   scale_color_manual(values = celltype_colors.2) +  # Use the modified palette
  theme(legend.position = "right",
        legend.text = element_text(size = 14),  legend.key.size = unit(0.8, "cm")) +  # Adjust legend text size
  guides(color = guide_legend(override.aes = list(size = 5)))  # Increase the dot size in the legend

f1

ggsave(here("umap_all_cells_Supplemental.tiff"), device = "tiff", plot = f1, width = 6.5, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

# ============================================================================
# Fig. S6B (left): dot plot of canonical cell-type markers
# ============================================================================

# Targeted Marker Selection

markers.to.plot <- c("Slc12a3",
                     "Egf",          # TAL, DCT1
                      "Umod",         # TAL, DCT1
                      "Pvalb",        # DCT1# 
                      "Calb1",
                      "Slc8a1",
                      "Trpv5",
                      "S100g", 
                      "Kl", 
                      "Vdr",
                      "Pth1r",
                      "Casr", 
                      "Egfem1", 
                      "Klk1",
                     "Scnn1a", 
                     "Scnn1b", 
                      "Scnn1g",       # Distal
                      "Aqp2", 
                      "Slc14a2",
                     "Slc4a1",       # IC-A
                     "Slc26a4",      # IC-B
                     "Upk1b",        # Uro
                      "Top2a"       # SO_1eration
                      )        # Immune


f2<-DotPlot(SO_1,
        features = markers.to.plot, group.by = "class_distal", 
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

ggsave(here("Dotplot_All_cell_tpes_Knepper.svg"), plot = f2, device = "svg")

# ============================================================================
# Fig. S6B (right): dot plot of sodium transport genes
# ============================================================================

head(SO_1@meta.data)

# Targeted Marker Selection

markers.to.plot.3 <- c("Wnk4", "Wnk1", "Stk39", "Cab39", "Cab39l", "Oxsr1", "Tsc22d1", "Tsc22d2", "Tsc22d3", "Nrbp1", "Nrbp2", "Sall3",  "Klhl3", "Cul3", "Klk1", "Hsd11b2", "Nr3c2", "Sgk1", "Zbtb16", "Nedd4l", "Ndfip1", "Ndfip2", "Atp1a1", "Atp1b1", "Fxyd2", "Fxyd4", "Kcnj1", "Kcnj10", "Kcnma1")
                          

f2<-DotPlot(SO_1,
        features = markers.to.plot.3, group.by = "class_distal", 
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

ggsave(here("Dotplot_Supplemental_all.cell.types_Sodium_genes.svg"), plot = f2, device = "svg")
