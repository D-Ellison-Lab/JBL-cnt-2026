# Supplemental Figure 5. Calcium, sodium & potassium, and water gene modules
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
# Module scores (AddModuleScore)
# ============================================================================

Ca_cassette_JBL <- list(c("Slc8a1",       # DCT2, CNT
                      "Calb1",        # DCT2, CNT
                      "Trpv5",
                      "S100g", 
                      "Kl", 
                      "Vdr",
                      "Pth1r", "Casr"
                      )) 


water_cassette <- list(c(
                      "Aqp2", 
                      "Aqp3", 
                      "Aqp4",
                      "Avpr2"))


Na_cassette <- list(c("Scnn1a",       # Distal
                      "Scnn1b",       # Distal
                      "Scnn1g",       # Distal
                      "Hsd11b2", 
                      "Nr3c2" # PC
                      ))


head(SO_1@meta.data)

SO_1 <- AddModuleScore(object = SO_1, features = Ca_cassette_JBL, name = "Ca_cassette_JBL")
SO_1 <- AddModuleScore(object = SO_1, features = water_cassette, name = "water_cassette")
SO_1 <- AddModuleScore(object = SO_1, features = Na_cassette, name = "Na_cassette")

head(SO_1@meta.data)

# ============================================================================
# Fig. S5: module-score UMAPs (calcium upper left, water upper right, sodium/potassium lower left)
# ============================================================================

f1<-FeaturePlot(
  SO_1,
  features = c("Ca_cassette_JBL1", "water_cassette1","Na_cassette1"),
  reduction = "umap",
  order = TRUE,
  min.cutoff = "q05",
  max.cutoff = "q95"
) & 
  scale_color_gradientn(
    colours = c("lightblue", "grey90", "lightyellow", "salmon", "darkred")
  )
f1
    

ggsave(here("umap_casettes.tiff"), device = "tiff", plot = f1, width = 10, height = 8, units = c("in"), dpi = 700, compression = 'lzw')
