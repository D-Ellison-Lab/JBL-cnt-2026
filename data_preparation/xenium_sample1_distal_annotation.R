# Xenium sample 1 (Region 1): distal tubule subset and annotation
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Makes the cell-annotation CSVs and .qs objects read by the Xenium figure scripts.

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
library(sf)
library(openxlsx)
library(gplots)
library(ggvenn)
library(BPCells)
library(presto)
library(glmGamPoi)
library(EnhancedVolcano)

# ============================================================================
# Setup
# ============================================================================

options(future.globals.maxSize = 74 * 1024^3) # 55 GB
getOption("future.globals.maxSize") #59055800320

set.seed(12345)
here()

# ============================================================================
# Introduction
# ============================================================================

#xenium.obj <- qread(here("region1_xenium_distance_spatial.qs"))
xenium.obj <- qread(here("..", "Datasets", "region1_xenium_distance_spatial.qs"))

xenium.obj@meta.data

# ============================================================================
# Introduction
# ============================================================================

DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "seurat_clusters") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))

DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Region Annotation for Xenium"))

FeaturePlot(xenium.obj, "dist_from_center2") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Cortex to Medulla Gradient for Xenium"))

# ============================================================================
# New annotation_JBL - Check markers
# ============================================================================

markers.to.plot1 <- c("Lrp2",         # PTS1, PTS2, PTS3
                      "Slc5a12",      # PTS1
                      "Slc13a3",      # PTS2
                      "Slc16a9",      # PTS3
                      "Epha7",        # DTL
                      "Cryab",        # DTL
                      "Slc12a1",      # TALA, TALB, MD
                      "Cldn16",       # TALB
                      "Cldn10",       # TALA/G
                      "Kcnj10",       #For TALA/G distinction
                      "Casr",
                      
                      "Nos1",         # MD
                      "Slc12a3",      # DCT1, DCT2
                      "Egf",          # DCT1
                      "Trpm6",
                      "Calb1",
                      "Trpv5",
                      "Slc8a1",
                      "Egfem1",
                      "Scnn1a",
                      "Scnn1g", 
                      "Hsd11b2", # CNT, DCT2
                      "Aqp2",         # PC
                      "Slc4a1",       # ICA
                      "Kit",          # ICA
                      "Slc26a4",      # ICB
                      "Nphs1",        # PODO
                      "Ncam1",        # PEC
                      "Upk1b",        # URO
                      "Flt1",         # EC
                      "Emcn",         # EC
                      "Lyve1",        # LYMPH
                      "Kdr",          # LYMPH
                      "Pdgfra",       # FIB
                      "Pdgfrb",       # FIB, MES, VSMC
                      "Piezo2",       # MES
                      "Acta2",        # VSMC
                      "Ptprc",        # LYMPHO, MACRO
                      "Skap1",        # LYMPHO
                      "Cd74",        # MACRO 
                      "Cidea"
)


DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = , group.by = "seurat_clusters") +  
  ggtitle(paste0("Unsuppervised clustering Xenium JWN")) + 
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )


DotPlot(xenium.obj,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "seurat_clusters") +
 theme_bw(base_size = 16) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      axis.title = element_text(size = 16),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      strip.text = element_text(size = 16)
    ) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers JWN") +
  NoLegend()

# ============================================================================
# New annotation_JBL
# ============================================================================

xenium.obj@meta.data

Idents(xenium.obj) <- "seurat_clusters"
levels(x = xenium.obj)


# Create a new metadata column called "original" with the contents of "orig.ident"
xenium.obj$subclass1.jbl <-  xenium.obj$seurat_clusters
xenium.obj$subclass2.jbl <-  xenium.obj$seurat_clusters
xenium.obj$subclass3.jbl <-  xenium.obj$seurat_clusters
# Remove the "orig.ident" metadata column
#pbmc_small$orig.ident <- NULL
# Quickly preview the metadata again
head(x = xenium.obj[[]])


xenium.obj@meta.data <- xenium.obj@meta.data %>% 
  mutate(subclass1.jbl = dplyr::case_when(
    seurat_clusters == 0  ~ "EC 1",
    seurat_clusters == 1  ~ "PT2 1",
    seurat_clusters == 2  ~ "PT3 1",
    seurat_clusters == 3  ~ "PT1 5",
    seurat_clusters == 4  ~ "TALA/G",
    seurat_clusters == 5  ~ "PT2 2",
    seurat_clusters == 6  ~ "PT2 4",
    seurat_clusters == 7  ~ "PT2 3",
    seurat_clusters == 8  ~ "PT1 4",
    seurat_clusters == 9  ~ "TALB",
    seurat_clusters == 10 ~ "FIB 1",
    seurat_clusters == 11 ~ "PT1 2",
    seurat_clusters == 12 ~ "MACRO 1",
    seurat_clusters == 13 ~ "EC 2",
    seurat_clusters == 14 ~ "TALA",
    seurat_clusters == 15 ~ "FIB 2",
    seurat_clusters == 16 ~ "PT2 5",
    seurat_clusters == 17 ~ "PC M",
    seurat_clusters == 18 ~ "PT3 2",
    seurat_clusters == 19 ~ "DCT1",
    seurat_clusters == 20 ~ "PC C",
    seurat_clusters == 21 ~ "VSMC 1",
    seurat_clusters == 22  ~ "ICB",
    seurat_clusters == 23  ~ "CNT",
    seurat_clusters == 24  ~ "PT1 1",
    seurat_clusters == 25  ~ "FIB 3",
    seurat_clusters == 26  ~ "TALA 2",
    seurat_clusters == 27  ~ "dTL 1",
    seurat_clusters == 28  ~ "MES 1",
    seurat_clusters == 29  ~ "PT2 6",
    seurat_clusters == 30  ~ "PT1 3",
    seurat_clusters == 31  ~ "EC 3",
    seurat_clusters == 32 ~ "DCT1/2",
    seurat_clusters == 33 ~ "dTL 2",
    seurat_clusters == 34 ~ "EC 4",
    seurat_clusters == 35 ~ "dTL 3",
    seurat_clusters == 36 ~ "ICA",
    seurat_clusters == 37 ~ "PODO",
    seurat_clusters == 38 ~ "PT2 7",
    seurat_clusters == 39 ~ "FAT",
    seurat_clusters == 40 ~ "URO",
    seurat_clusters == 41 ~ "DCT2",
    seurat_clusters == 42 ~ "EC 5",
    seurat_clusters == 43 ~ "TALA 3",
    seurat_clusters == 44 ~ "VSMC 1",
    seurat_clusters == 45 ~ "FIB 4",
    seurat_clusters == 46 ~ "PC M2",
    seurat_clusters == 47 ~ "MACRO 2",
    seurat_clusters == 48 ~ "LYMPH 1",
    seurat_clusters == 49 ~ "EC 6",
    seurat_clusters == 50 ~ "MACRO 3",
    seurat_clusters == 51 ~ "MD", 
    seurat_clusters == 52 ~ "VSMC 2"
    ))


xenium.obj@meta.data <- xenium.obj@meta.data %>% 
  mutate(subclass2.jbl = dplyr::case_when(
    seurat_clusters == 0  ~ "EC",
    seurat_clusters == 1  ~ "PT2",
    seurat_clusters == 2  ~ "PT3",
    seurat_clusters == 3  ~ "PT1",
    seurat_clusters == 4  ~ "TALA/G",
    seurat_clusters == 5  ~ "PT2",
    seurat_clusters == 6  ~ "PT2",
    seurat_clusters == 7  ~ "PT2",
    seurat_clusters == 8  ~ "PT1",
    seurat_clusters == 9  ~ "TALB",
    seurat_clusters == 10 ~ "FIB",
    seurat_clusters == 11 ~ "PT1",
    seurat_clusters == 12 ~ "MACRO",
    seurat_clusters == 13 ~ "EC",
    seurat_clusters == 14 ~ "TALA",
    seurat_clusters == 15 ~ "FIB",
    seurat_clusters == 16 ~ "PT2",
    seurat_clusters == 17 ~ "PC M",
    seurat_clusters == 18 ~ "PT3",
    seurat_clusters == 19 ~ "DCT1",
    seurat_clusters == 20 ~ "PC C",
    seurat_clusters == 21 ~ "VSMC",
    seurat_clusters == 22  ~ "ICB",
    seurat_clusters == 23  ~ "CNT",
    seurat_clusters == 24  ~ "PT1",
    seurat_clusters == 25  ~ "FIB",
    seurat_clusters == 26  ~ "TALA",
    seurat_clusters == 27  ~ "dTL",
    seurat_clusters == 28  ~ "MES",
    seurat_clusters == 29  ~ "PT2",
    seurat_clusters == 30  ~ "PT1",
    seurat_clusters == 31  ~ "EC",
    seurat_clusters == 32 ~ "DCT1",
    seurat_clusters == 33 ~ "dTL",
    seurat_clusters == 34 ~ "EC",
    seurat_clusters == 35 ~ "dTL",
    seurat_clusters == 36 ~ "ICA",
    seurat_clusters == 37 ~ "PODO",
    seurat_clusters == 38 ~ "PT2",
    seurat_clusters == 39 ~ "FAT",
    seurat_clusters == 40 ~ "URO",
    seurat_clusters == 41 ~ "DCT2",
    seurat_clusters == 42 ~ "EC",
    seurat_clusters == 43 ~ "TALA",
    seurat_clusters == 44 ~ "VSMC",
    seurat_clusters == 45 ~ "FIB",
    seurat_clusters == 46 ~ "PC M",
    seurat_clusters == 47 ~ "MACRO",
    seurat_clusters == 48 ~ "LYMPH",
    seurat_clusters == 49 ~ "EC",
    seurat_clusters == 50 ~ "MACRO",
    seurat_clusters == 51 ~ "MD", 
    seurat_clusters == 52 ~ "VSMC"
    ))


xenium.obj@meta.data <- xenium.obj@meta.data %>% 
  mutate(subclass3.jbl = dplyr::case_when(
    seurat_clusters == 0  ~ "EC",
    seurat_clusters == 1  ~ "PT",
    seurat_clusters == 2  ~ "PT",
    seurat_clusters == 3  ~ "PT",
    seurat_clusters == 4  ~ "TAL",
    seurat_clusters == 5  ~ "PT",
    seurat_clusters == 6  ~ "PT",
    seurat_clusters == 7  ~ "PT",
    seurat_clusters == 8  ~ "PT",
    seurat_clusters == 9  ~ "TAL",
    seurat_clusters == 10 ~ "FIB",
    seurat_clusters == 11 ~ "PT",
    seurat_clusters == 12 ~ "MACRO",
    seurat_clusters == 13 ~ "EC",
    seurat_clusters == 14 ~ "TAL",
    seurat_clusters == 15 ~ "FIB",
    seurat_clusters == 16 ~ "PT",
    seurat_clusters == 17 ~ "PC",
    seurat_clusters == 18 ~ "PT",
    seurat_clusters == 19 ~ "DCT",
    seurat_clusters == 20 ~ "PC",
    seurat_clusters == 21 ~ "VSMC",
    seurat_clusters == 22  ~ "ICB",
    seurat_clusters == 23  ~ "CNT",
    seurat_clusters == 24  ~ "PT",
    seurat_clusters == 25  ~ "FIB",
    seurat_clusters == 26  ~ "TAL",
    seurat_clusters == 27  ~ "dTL",
    seurat_clusters == 28  ~ "MES",
    seurat_clusters == 29  ~ "PT",
    seurat_clusters == 30  ~ "PT",
    seurat_clusters == 31  ~ "EC",
    seurat_clusters == 32 ~ "DCT",
    seurat_clusters == 33 ~ "dTL",
    seurat_clusters == 34 ~ "EC",
    seurat_clusters == 35 ~ "dTL",
    seurat_clusters == 36 ~ "ICA",
    seurat_clusters == 37 ~ "PODO",
    seurat_clusters == 38 ~ "PT",
    seurat_clusters == 39 ~ "FAT",
    seurat_clusters == 40 ~ "URO",
    seurat_clusters == 41 ~ "DCT",
    seurat_clusters == 42 ~ "EC",
    seurat_clusters == 43 ~ "TAL",
    seurat_clusters == 44 ~ "VSMC",
    seurat_clusters == 45 ~ "FIB",
    seurat_clusters == 46 ~ "PC",
    seurat_clusters == 47 ~ "MACRO",
    seurat_clusters == 48 ~ "LYMPH",
    seurat_clusters == 49 ~ "EC",
    seurat_clusters == 50 ~ "MACRO",
    seurat_clusters == 51 ~ "MD", 
    seurat_clusters == 52 ~ "VSMC"
    ))


xenium.obj@meta.data$subclass1.jbl <- factor(xenium.obj@meta.data$subclass1.jbl, levels = c("PT1 1", "PT1 2", "PT1 3", "PT1 4", "PT1 5", "PT2 1", "PT2 2", "PT2 3", "PT2 4", "PT2 5", "PT2 6", "PT2 7", "PT3 1", "PT3 2", "dTL 1", "dTL 2", "dTL 3", "TALA", "TALA 2", "TALA 3", "TALA/G", "TALB", "MD", "DCT1", "DCT1/2", "DCT2", "CNT", "PC C", "PC M", "PC M2", "URO", "ICA", "ICB", "PODO", "FIB 1", "FIB 2", "FIB 3", "FIB 4", "EC 1", "EC 2", "EC 3", "EC 4", "EC 5", "EC 6", "VSMC 1", "VSMC 2", "MES 1", "MACRO 1", "MACRO 2", "MACRO 3", "LYMPH 1", "FAT"))


xenium.obj$subclass2.jbl <- factor(
  xenium.obj$subclass2.jbl,
  levels = c("PT1", "PT2", "PT3", "dTL", "TALA", "TALA/G", "TALB", "MD", "DCT1", "DCT1/2", "DCT2", "CNT", "PC C", "PC M", "URO", "ICA", "ICB", "PODO", "FIB", "EC", "VSMC", "MES", "MACRO", "LYMPH", "FAT")
)


xenium.obj@meta.data$subclass3.jbl <- factor(xenium.obj@meta.data$subclass3.jbl, levels = c("PT", "dTL", "TAL", "MD", "DCT", "CNT", "PC", "URO", "ICA", "ICB", "PODO", "FIB", "EC", "VSMC", "MES", "MACRO", "LYMPH", "FAT"))


DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JWN"))


xenium.obj@meta.data

# ============================================================================
# Level 1
# ============================================================================

DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = , group.by = "subclass3.jbl") +  
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL 3")) + 
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )


DotPlot(
  xenium.obj,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass3.jbl"
) +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  ) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "JBL level 1"
  ) +
  NoLegend()

# ============================================================================
# Level 2
# ============================================================================

DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass2.jbl") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL 2"))


DotPlot(
  xenium.obj,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass2.jbl"
) +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  ) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "JBL Level 2"
  ) +
  NoLegend()

# ============================================================================
# Level 3
# ============================================================================

DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass1.jbl") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))


DotPlot(
  xenium.obj,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass1.jbl"
) +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16)
  ) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "JBL Level 3"
  ) +
  NoLegend()

# ============================================================================
# CVS to Xenium Annotated JBL
# ============================================================================

df_export <- data.frame(
  cell_id = Cells(xenium.obj),
  group   = xenium.obj@meta.data$seurat_clusters
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_cluster_number.csv"), row.names = FALSE)


df_export <- data.frame(
  cell_id = Cells(xenium.obj),
  group   = xenium.obj@meta.data$subclass1.jbl
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_cluster_subclass1.jbl.csv"), row.names = FALSE)

df_export <- data.frame(
  cell_id = Cells(xenium.obj),
  group   = xenium.obj@meta.data$subclass2.jbl
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_cluster_subclass3.jbl.csv"), row.names = FALSE)

df_export <- data.frame(
  cell_id = Cells(xenium.obj),
  group   = xenium.obj@meta.data$subclass1.jbl
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_cluster_subclass3.jbl.csv"), row.names = FALSE)

# ============================================================================
# Save new annotated File JBL
# ============================================================================

# guardar nuevo archivo .qs
qsave(
  xenium.obj,
  here("region1_xenium_distance_spatial_JBL_annotated.qs")
)

# ============================================================================
# Subsetting distal tubule
# ============================================================================

SO_distal <- subset(xenium.obj, subset = seurat_clusters %in% c(17, 19, 20, 22, 23, 32, 36, 40, 41, 46))

DimPlot(SO_distal)

# ============================================================================
# Subsetting DISTAL 2
# ============================================================================

# fig.width=18, fig.height=8

SO_distal1 <-SO_distal

SO_distal1 <- SCTransform(SO_distal1, assay = "Xenium", verbose = FALSE)

# PCA
SO_distal1 <- RunPCA(SO_distal1, npcs = 50, verbose = FALSE)

# 👇 Evaluar número de PCs
ElbowPlot(SO_distal1, ndims = 50)

# Vecinos y clustering (ajusta dims según elbow)
SO_distal1 <- FindNeighbors(SO_distal1, dims = 1:7, verbose = FALSE)
SO_distal1 <- FindClusters(SO_distal1, resolution = 3, verbose = TRUE)

# UMAP al final
SO_distal1 <- RunUMAP(SO_distal1, dims = 1:7, verbose = FALSE)

# Visualización
p1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10)


p2 <- DotPlot(SO_distal1,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters")

p1+p2
p2
p1
# Visualización
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass1.jbl")
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, split.by = "region")


FeaturePlot(SO_distal1, "Slc12a3")
FeaturePlot(SO_distal1, "Calb1")
FeaturePlot(SO_distal1, "Trpv5")
FeaturePlot(SO_distal1, "Aqp2")
FeaturePlot(SO_distal1, "Slc8a1")
FeaturePlot(SO_distal1, "Kcnj10")

# ============================================================================
# New annotation Distal May 13th Level 1
# ============================================================================

SO_distal1@meta.data

Idents(SO_distal1) <- "SCT_snn_res.3"
levels(x = SO_distal1)


# Create a new metadata column called "original" with the contents of "orig.ident"
SO_distal1$subclass.distal.l1 <-  SO_distal1$seurat_clusters

# Remove the "orig.ident" metadata column
#pbmc_small$orig.ident <- NULL
# Quickly preview the metadata again
head(x = SO_distal1[[]])


SO_distal1@meta.data <- SO_distal1@meta.data %>% 
  mutate(subclass.distal.l1 = dplyr::case_when(
    seurat_clusters == 0  ~ "PC-ISOM",
    seurat_clusters == 1  ~ "ICB-1",
    seurat_clusters == 2  ~ "PC-IMCD-5",
    seurat_clusters == 3  ~ "CNT2-1",
    seurat_clusters == 4  ~ "DCT1-8",
    seurat_clusters == 5  ~ "ICA-4",
    seurat_clusters == 6  ~ "DOUBLET-1",
    seurat_clusters == 7  ~ "CNT1",
    seurat_clusters == 8  ~ "ICB-2",
    seurat_clusters == 9  ~ "DCT1-9", #Maybe Doublet
    seurat_clusters == 10 ~ "DCT2-1",
    seurat_clusters == 11 ~ "CNTt",
    seurat_clusters == 12 ~ "DCT1-6",
    seurat_clusters == 13 ~ "PC-C",
    seurat_clusters == 14 ~ "DCT1-7",
    seurat_clusters == 15 ~ "PC-OSOM",
    seurat_clusters == 16 ~ "PC-IMCD-6",
    seurat_clusters == 17 ~ "DCT1-4",
    seurat_clusters == 18 ~ "DCT1-3",
    seurat_clusters == 19 ~ "PC-IMCD-2",
    seurat_clusters == 20 ~ "PC-IMCD-4",
    seurat_clusters == 21 ~ "DCT1-2",
    seurat_clusters == 22  ~ "ICA-1",
    seurat_clusters == 23  ~ "DCT1-10", #MAYBE DCT2
    seurat_clusters == 24  ~ "ICA-5",
    seurat_clusters == 25  ~ "ICA-2",
    seurat_clusters == 26  ~ "DOUBLET-2",
    seurat_clusters == 27  ~ "PC-IMCD-1",
    seurat_clusters == 28  ~ "DCT1-5",
    seurat_clusters == 29  ~ "URO-2",
    seurat_clusters == 30  ~ "ICA-6",
    seurat_clusters == 31  ~ "ICA-7",
    seurat_clusters == 32 ~ "DCT1-1",
    seurat_clusters == 33 ~ "ICA-3",
    seurat_clusters == 34 ~ "PC-IMCD-7",
    seurat_clusters == 35 ~ "ICB-4",
    seurat_clusters == 36 ~ "PC-IMCD-7",
    seurat_clusters == 37 ~ "DOUBLET-3",
    seurat_clusters == 38 ~ "CNT2-2",
    seurat_clusters == 39 ~ "URO-1",
    seurat_clusters == 40 ~ "DCT2-2",
    seurat_clusters == 41  ~ "DOUBLET-4",
    seurat_clusters == 42 ~ "DOUBLET-5",
    seurat_clusters == 43 ~ "DOUBLET-6",
    seurat_clusters == 44 ~ "PC-IMCD-3",
    seurat_clusters == 45 ~ "ICA-8",
    seurat_clusters == 46 ~ "PC-IMCD-8",
    seurat_clusters == 47 ~ "URO-3",
    seurat_clusters == 48 ~ "ICB-3",
    seurat_clusters == 49 ~ "DOUBLET-7",
    seurat_clusters == 50 ~ "ICB-5"
    ))


SO_distal1@meta.data$subclass.distal.l1 <- factor(
  SO_distal1@meta.data$subclass.distal.l1,
  levels = c(
    "DCT1-1", "DCT1-2", "DCT1-3", "DCT1-4", "DCT1-5", "DCT1-6", "DCT1-7", "DCT1-8", "DCT1-9", "DCT1-10",
    "DCT2-1", "DCT2-2", "DCT2-3",
    "CNT1", "CNTt", "CNT2-1", "CNT2-2",
    "PC-C", "PC-OSOM", "PC-ISOM",
    "PC-IMCD-1",  "PC-IMCD-2",  "PC-IMCD-3",  "PC-IMCD-4",  "PC-IMCD-5",  "PC-IMCD-6",  "PC-IMCD-7",  "PC-IMCD-8",    
    "URO-1", "URO-2", "URO-3", 
    "ICA-1", "ICA-2", "ICA-3", "ICA-4", "ICA-5", "ICA-6", "ICA-7", "ICA-8",
    "ICB-1", "ICB-2", "ICB-3", "ICB-4", "ICB-5",
    "DOUBLET-1", "DOUBLET-2", "DOUBLET-3", "DOUBLET-4",
    "DOUBLET-5", "DOUBLET-6", "DOUBLET-7"
  )
)


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JWN"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "SCT_snn_res.3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass.distal.l1") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 5, group.by = "subclass.distal.l1", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))


X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l1") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l1") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Dotplot Level 1
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l1") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Slc12a3",
             "Calb1",
             "Trpv5",
             "Aqp2",
            "Egf", "Umod", "Trpm7", "Abca13", 
             "Slc8a1", "Vdr", "Pth1r", "Sgms2", "Sfrp1", "Kl",
            "Scnn1g", "Id2", "Slc7a8", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Ptger1", "Cacnb2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l1") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# New annotation Distal May 13th
# ============================================================================

SO_distal1@meta.data

Idents(SO_distal1) <- "SCT_snn_res.3"
levels(x = SO_distal1)


# Create a new metadata column called "original" with the contents of "orig.ident"
#SO_distal1$subclass.distal.l1 <-  SO_distal1$seurat_clusters
SO_distal1$subclass.distal.l2 <-  SO_distal1$seurat_clusters

# Remove the "orig.ident" metadata column
#pbmc_small$orig.ident <- NULL
# Quickly preview the metadata again
head(x = SO_distal1[[]])


SO_distal1@meta.data <- SO_distal1@meta.data %>% 
  mutate(subclass.distal.l2 = dplyr::case_when(
    seurat_clusters == 0  ~ "PC-M",
    seurat_clusters == 1  ~ "ICB",
    seurat_clusters == 2  ~ "PC-M",
    seurat_clusters == 3  ~ "CNT2",
    seurat_clusters == 4  ~ "DCT1-B",
    seurat_clusters == 5  ~ "ICA-2",
    seurat_clusters == 6  ~ "DOUBLET",
    seurat_clusters == 7  ~ "CNT1",
    seurat_clusters == 8  ~ "ICB",
    seurat_clusters == 9  ~ "DCT1-B", #Maybe Doublet
    seurat_clusters == 10 ~ "DCT2",
    seurat_clusters == 11 ~ "CNTt",
    seurat_clusters == 12 ~ "DCT1-B",
    seurat_clusters == 13 ~ "PC-C",
    seurat_clusters == 14 ~ "DCT1-B",
    seurat_clusters == 15 ~ "PC-M",
    seurat_clusters == 16 ~ "PC-M",
    seurat_clusters == 17 ~ "DCT1-A",
    seurat_clusters == 18 ~ "DCT1-A",
    seurat_clusters == 19 ~ "PC-M",
    seurat_clusters == 20 ~ "PC-M",
    seurat_clusters == 21 ~ "DCT1-A",
    seurat_clusters == 22  ~ "ICA-1",
    seurat_clusters == 23  ~ "DCT1-B", #MAYBE DCT2
    seurat_clusters == 24  ~ "ICA-2",
    seurat_clusters == 25  ~ "ICA-1",
    seurat_clusters == 26  ~ "DOUBLET",
    seurat_clusters == 27  ~ "PC-M",
    seurat_clusters == 28  ~ "DCT1-B",
    seurat_clusters == 29  ~ "URO",
    seurat_clusters == 30  ~ "ICA-2",
    seurat_clusters == 31  ~ "ICA-2",
    seurat_clusters == 32 ~ "DCT1-A",
    seurat_clusters == 33 ~ "ICA-2",
    seurat_clusters == 34 ~ "PC-M",
    seurat_clusters == 35 ~ "ICB",
    seurat_clusters == 36 ~ "PC-M",
    seurat_clusters == 37 ~ "DOUBLET",
    seurat_clusters == 38 ~ "CNT2",
    seurat_clusters == 39 ~ "URO",
    seurat_clusters == 40 ~ "DCT2",
    seurat_clusters == 41  ~ "DOUBLET",
    seurat_clusters == 42 ~ "DOUBLET",
    seurat_clusters == 43 ~ "DOUBLET",
    seurat_clusters == 44 ~ "PC-M",
    seurat_clusters == 45 ~ "ICA-2",
    seurat_clusters == 46 ~ "PC-M",
    seurat_clusters == 47 ~ "URO",
    seurat_clusters == 48 ~ "ICB",
    seurat_clusters == 49 ~ "DOUBLET",
    seurat_clusters == 50 ~ "ICB"
    ))


SO_distal1@meta.data$subclass.distal.l2 <- factor(
  SO_distal1@meta.data$subclass.distal.l2,
  levels = c(
    "DCT1-A", "DCT1-B", "DCT2",

    "CNT1", "CNTt", "CNT2",

    "PC-C", "PC-M",
    "URO",
    "ICA-1", "ICA-2", "ICB",

    "DOUBLET"
  )
)


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JWN"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "SCT_snn_res.3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass.distal.l2") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 5, group.by = "subclass.distal.l2", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))


X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l2") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l2") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Dot plot level 2
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l2") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Slc12a3",
             "Calb1",
             "Trvp5",
             "Aqp2",
            "Egf", "Umod", "Trpm7", "Abca13", 
             "Slc8a1", "Vdr", "Pth1r", "Sgms2", "Sfrp1", "Kl",
            "Scnn1g", "Id2", "Slc7a8", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Ptger1", "Cacnb2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l2") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 3
# ============================================================================

SO_distal1@meta.data

Idents(SO_distal1) <- "SCT_snn_res.3"
levels(x = SO_distal1)


# Create a new metadata column called "original" with the contents of "orig.ident"
#SO_distal1$subclass.distal.l1 <-  SO_distal1$seurat_clusters
#SO_distal1$subclass.distal.l2 <-  SO_distal1$seurat_clusters
SO_distal1$subclass.distal.l3 <-  SO_distal1$seurat_clusters

# Remove the "orig.ident" metadata column
#pbmc_small$orig.ident <- NULL
# Quickly preview the metadata again
head(x = SO_distal1[[]])


SO_distal1@meta.data <- SO_distal1@meta.data %>% 
  mutate(subclass.distal.l3 = dplyr::case_when(
   seurat_clusters == 0  ~ "PC-M",
    seurat_clusters == 1  ~ "ICB",
    seurat_clusters == 2  ~ "PC-M",
    seurat_clusters == 3  ~ "CNT2",
    seurat_clusters == 4  ~ "DCT1",
    seurat_clusters == 5  ~ "ICA",
    seurat_clusters == 6  ~ "DOUBLET",
    seurat_clusters == 7  ~ "CNT1",
    seurat_clusters == 8  ~ "ICB",
    seurat_clusters == 9  ~ "DCT1", #Maybe Doublet
    seurat_clusters == 10 ~ "DCT2",
    seurat_clusters == 11 ~ "CNTt",
    seurat_clusters == 12 ~ "DCT1",
    seurat_clusters == 13 ~ "PC-C",
    seurat_clusters == 14 ~ "DCT1",
    seurat_clusters == 15 ~ "PC-M",
    seurat_clusters == 16 ~ "PC-M",
    seurat_clusters == 17 ~ "DCT1",
    seurat_clusters == 18 ~ "DCT1",
    seurat_clusters == 19 ~ "PC-M",
    seurat_clusters == 20 ~ "PC-M",
    seurat_clusters == 21 ~ "DCT1",
    seurat_clusters == 22  ~ "ICA",
    seurat_clusters == 23  ~ "DCT1", #MAYBE DCT2
    seurat_clusters == 24  ~ "ICA",
    seurat_clusters == 25  ~ "ICA",
    seurat_clusters == 26  ~ "DOUBLET",
    seurat_clusters == 27  ~ "PC-M",
    seurat_clusters == 28  ~ "DCT1",
    seurat_clusters == 29  ~ "URO",
    seurat_clusters == 30  ~ "ICA",
    seurat_clusters == 31  ~ "ICA",
    seurat_clusters == 32 ~ "DCT1",
    seurat_clusters == 33 ~ "ICA",
    seurat_clusters == 34 ~ "PC-M",
    seurat_clusters == 35 ~ "ICB",
    seurat_clusters == 36 ~ "PC-M",
    seurat_clusters == 37 ~ "DOUBLET",
    seurat_clusters == 38 ~ "CNT2",
    seurat_clusters == 39 ~ "URO",
    seurat_clusters == 40 ~ "DCT2",
    seurat_clusters == 41  ~ "DOUBLET",
    seurat_clusters == 42 ~ "DOUBLET",
    seurat_clusters == 43 ~ "DOUBLET",
    seurat_clusters == 44 ~ "PC-M",
    seurat_clusters == 45 ~ "ICA",
    seurat_clusters == 46 ~ "PC-M",
    seurat_clusters == 47 ~ "URO",
    seurat_clusters == 48 ~ "ICB",
    seurat_clusters == 49 ~ "DOUBLET",
    seurat_clusters == 50 ~ "ICB"
    ))


SO_distal1@meta.data$subclass.distal.l3 <- factor(
  SO_distal1@meta.data$subclass.distal.l3,
  levels = c(
    "DCT1", "DCT2",

    "CNT1", "CNTt", "CNT2",

    "PC-C", "PC-M",
    "URO",
    "ICA", "ICB",

    "DOUBLET"
  )
)


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JWN"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "SCT_snn_res.3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass.distal.l3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 5, group.by = "subclass.distal.l3", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))


X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l3") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 3
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Fgf13", "Prox1", "Egf", "Ank2", "Stk32b", "Umod", "Pdgfc", "Trpm7", "Abca13", "Dnah11", "Arnt2",
             "Ryr2", "Stk32a", "Adamts3", "Slc8a1", "Calb1", "Mertk", "Atp2b4", "Vdr", "Nxn", "Trpv5", "Pth1r", "Sgms2", "Sfrp1", "Greb1", "Kl",
            "A4galt", "Scnn1g", "Id2", "Slc7a8", "Cdo1", "Tmem178", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Kcnc2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Ncam2", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Lypd6", "Ptger1", "Cacnb2", "Aqp2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Itga2", "Boc", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l3") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 3
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Slc12a3",
             "Calb1",
             "Trvp5",
             "Aqp2",
            "Egf", "Umod", "Trpm7", "Abca13", 
             "Slc8a1", "Vdr", "Pth1r", "Sgms2", "Sfrp1", "Kl",
            "Scnn1g", "Id2", "Slc7a8", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Ptger1", "Cacnb2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l3") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 4
# ============================================================================

SO_distal1@meta.data

Idents(SO_distal1) <- "SCT_snn_res.3"
levels(x = SO_distal1)


# Create a new metadata column called "original" with the contents of "orig.ident"
#SO_distal1$subclass.distal.l1 <-  SO_distal1$seurat_clusters
#SO_distal1$subclass.distal.l2 <-  SO_distal1$seurat_clusters
#SO_distal1$subclass.distal.l3 <-  SO_distal1$seurat_clusters
SO_distal1$subclass.distal.l4 <-  SO_distal1$seurat_clusters
# Remove the "orig.ident" metadata column
#pbmc_small$orig.ident <- NULL
# Quickly preview the metadata again
head(x = SO_distal1[[]])


SO_distal1@meta.data <- SO_distal1@meta.data %>% 
  mutate(subclass.distal.l4 = dplyr::case_when(
    seurat_clusters == 0  ~ "PC",
    seurat_clusters == 1  ~ "ICB",
    seurat_clusters == 2  ~ "PC",
    seurat_clusters == 3  ~ "CNT",
    seurat_clusters == 4  ~ "DCT1",
    seurat_clusters == 5  ~ "ICA",
    seurat_clusters == 6  ~ "DOUBLET",
    seurat_clusters == 7  ~ "CNT",
    seurat_clusters == 8  ~ "ICB",
    seurat_clusters == 9  ~ "DCT1",
    seurat_clusters == 10 ~ "DCT2",
    seurat_clusters == 11 ~ "CNT",
    seurat_clusters == 12 ~ "DCT1",
    seurat_clusters == 13 ~ "PC",
    seurat_clusters == 14 ~ "DCT1",
    seurat_clusters == 15 ~ "PC",
    seurat_clusters == 16 ~ "PC",
    seurat_clusters == 17 ~ "DCT1",
    seurat_clusters == 18 ~ "DCT1",
    seurat_clusters == 19 ~ "PC",
    seurat_clusters == 20 ~ "PC",
    seurat_clusters == 21 ~ "DCT1",
    seurat_clusters == 22  ~ "ICA",
    seurat_clusters == 23  ~ "DCT1",
    seurat_clusters == 24  ~ "ICA",
    seurat_clusters == 25  ~ "ICA",
    seurat_clusters == 26  ~ "DOUBLET",
    seurat_clusters == 27  ~ "PC",
    seurat_clusters == 28  ~ "DCT1",
    seurat_clusters == 29  ~ "URO",
    seurat_clusters == 30  ~ "ICA",
    seurat_clusters == 31  ~ "ICA",
    seurat_clusters == 32 ~ "DCT1",
    seurat_clusters == 33 ~ "ICA",
    seurat_clusters == 34 ~ "PC",
    seurat_clusters == 35 ~ "ICB",
    seurat_clusters == 36 ~ "PC",
    seurat_clusters == 37 ~ "DOUBLET",
    seurat_clusters == 38 ~ "CNT",
    seurat_clusters == 39 ~ "URO",
    seurat_clusters == 40 ~ "DCT2",
    seurat_clusters == 41  ~ "DOUBLET",
    seurat_clusters == 42 ~ "DOUBLET",
    seurat_clusters == 43 ~ "DOUBLET",
    seurat_clusters == 44 ~ "PC",
    seurat_clusters == 45 ~ "ICA",
    seurat_clusters == 46 ~ "PC",
    seurat_clusters == 47 ~ "URO",
    seurat_clusters == 48 ~ "ICB",
    seurat_clusters == 49 ~ "DOUBLET",
    seurat_clusters == 50 ~ "ICB"
    ))


SO_distal1@meta.data$subclass.distal.l4 <- factor(
  SO_distal1@meta.data$subclass.distal.l4,
  levels = c(
    "DCT1", "DCT2", "CNT", "PC",
    "URO",
    "ICA", "ICB",
    "DOUBLET"
  )
)


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JWN"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "SCT_snn_res.3") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass.distal.l4") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 5, group.by = "subclass.distal.l4", split.by = "region") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium JBL"))


X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l4") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l4") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 4
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l4") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Fgf13", "Prox1", "Egf", "Ank2", "Stk32b", "Umod", "Pdgfc", "Trpm7", "Abca13", "Dnah11", "Arnt2",
             "Ryr2", "Stk32a", "Adamts3", "Slc8a1", "Calb1", "Mertk", "Atp2b4", "Vdr", "Nxn", "Trpv5", "Pth1r", "Sgms2", "Sfrp1", "Greb1", "Kl",
            "A4galt", "Scnn1g", "Id2", "Slc7a8", "Cdo1", "Tmem178", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Kcnc2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Ncam2", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Lypd6", "Ptger1", "Cacnb2", "Aqp2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Itga2", "Boc", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l4") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 4
# ============================================================================

X1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass.distal.l4") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1,
features = c("Slc12a3",
             "Calb1",
             "Trvp5",
             "Aqp2",
            "Egf", "Umod", "Trpm7", "Abca13", 
             "Slc8a1", "Vdr", "Pth1r", "Sgms2", "Sfrp1", "Kl",
            "Scnn1g", "Id2", "Slc7a8", "Scnn1b", 
            "Cav1",  "Tbck", "Atp2b2", "Sdk1", "Gpc5", "Scin",
            "Spock3", "Kcnh5", "Col26a1", "Cyp7b1", "Rbfox1", "Aqp3", "Ptger1", "Cacnb2",
            "Aldh1a3", "Aqp4", "Wnt9b", "Pcdh7", "Slc4a7", "Gramd1b", "Tbx3", "Fut9", "Bcl6", "Ehd4", "Ugt8a", "Slco4a1", "Pcx"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass.distal.l4") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1
X2

# ============================================================================
# Level 4
# ============================================================================

df_export <- data.frame(
  cell_id = Cells(SO_distal1),
  group   = SO_distal1@meta.data$subclass.distal.l1
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_DISTAL1_May14.csv"), row.names = FALSE)


df_export <- data.frame(
  cell_id = Cells(SO_distal1),
  group   = SO_distal1@meta.data$subclass.distal.l2
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_DISTAL2_May14.csv"), row.names = FALSE)


df_export <- data.frame(
  cell_id = Cells(SO_distal1),
  group   = SO_distal1@meta.data$subclass.distal.l3
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_DISTAL3_May14.csv"), row.names = FALSE)

df_export <- data.frame(
  cell_id = Cells(SO_distal1),
  group   = SO_distal1@meta.data$subclass.distal.l4
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region1_DISTAL4_May14.csv"), row.names = FALSE)

# ============================================================================
# Save new annotated File JBL
# ============================================================================

# guardar nuevo archivo .qs
qsave(
  SO_distal1,
  here("region1_xenium_distance_spatial_JBL_DISTAL_MAY14.2026.qs")
)

# ============================================================================
# Session Info
# ============================================================================

Sys.time()

sessionInfo()
