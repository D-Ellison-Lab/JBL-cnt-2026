# Supplemental Figure 7. GPCR-related, epithelial identity and transcription factor genes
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
# Fig. S7 (upper left): GPCR-related genes
# ============================================================================

head(SO_1@meta.data)

# Targeted Marker Selection

markers.to.plot.3 <- c("Avpr2", "Casr", "Pth1r", "Ptger3", "Ptger1", "Lgr4", "Gprc5c", "Calcr", "Adgrg3", "Adgrf5", 
"Rgs2", "Gnas", "Gnai1",  "Gnaq", "Gng12", "Gng13",
"Adcy6", "Adcy9", "Plcb1", "Plcb4", "Plcg1")
                       
                       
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

ggsave(here("Dotplot_Supplemental_all.ccel.types_GPCRs.svg"), plot = f2, device = "svg")

# ============================================================================
# Fig. S7 (upper right): epithelial identity, ciliary function and acid-base transport genes
# ============================================================================

head(SO_1@meta.data)

# Targeted Marker Selection

markers.to.plot.3 <- c("Slc4a1", "Slc26a4", "Atp6v1b1", "Atp6v0d2", "Car2", "Car12",
                       "Muc1", "Krt8", "Krt18", "Epcam", "Ezr", "Pard3", 
                       "Pkd1", "Pkd2", "Kif3a", "Ift88", "Dync2h1", "Cep290",
                       "Pparg", "Foxa1", "Krt13", "Upk1a", "Upk2", "Upk3a")
                       
                       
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

ggsave(here("Dotplot_Supplemental_all.ccel.types_Acidbase_TJ_ureteric.svg"), plot = f2, device = "svg")

# ============================================================================
# Fig. S7 (lower left): transcription factor genes
# ============================================================================

#PROX1 / TFAP2B / ESRRB → DCT/DCT1 identity
#GATA2 / NFIA / TCF7L1 → CNT / principal / aldosterone-sensitive nephron
#PAX8 / PAX2 → identidad epitelial tubular renal general
#ZBTB16 / ZBTB7C → intercalated specialization

# Targeted Marker Selection

markers.to.plot.3 <- c("Prox1", "Arnt2", "Esrrb", "Klf12", "Tfap2b", "Hnf1b", "Gata2", "Gata3", "Ehf", "Nfia", "Tcf7l1", "Pax2", "Pax8", "Bcl6", "Nfe2l3", "Dmrt2", "Zbtb16", "Zbtb7c", "Pparg", "Runx1", "Foxq1", "Foxi1", "Klf5", "E2f3")
                          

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

ggsave(here("Dotplot_Supplemental_all.cell.types_transcription factors_genes.svg"), plot = f2, device = "svg")
