# Xenium sample 2 (Region 7): distal tubule subset and annotation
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
library(patchwork)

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

xenium.obj <- qread(here("region7_xenium_annotated_distance.qs"))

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


DimPlot(xenium.obj, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))

# ============================================================================
# Subsetting distal tubule
# ============================================================================

SO_distal <- subset(xenium.obj, subset = seurat_clusters %in% c(27, 30, 37, 31, 38, 26, 11, 6, 50, 42))

DimPlot(SO_distal)

DimPlot(SO_distal, reduction = "umap", label = TRUE, label.size = 10, split.by = "region")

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
SO_distal1 <- FindClusters(SO_distal1, resolution = 4, verbose = TRUE)

# UMAP al final
SO_distal1 <- RunUMAP(SO_distal1, dims = 1:7, verbose = FALSE)

# Visualización
p1<-DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10)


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
                      "Aqp2",  
                      "Slc14a2", # MPC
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


# Visualización
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, group.by = "subclass")
DimPlot(SO_distal1, reduction = "umap", label = TRUE, label.size = 10, split.by = "region")

# ============================================================================
# Subsetting DISTAL 2
# ============================================================================

SO_distal1_clean <- SO_distal1


FeaturePlot(SO_distal1_clean, "Slc12a3")
FeaturePlot(SO_distal1_clean, "Calb1")
FeaturePlot(SO_distal1_clean, "Trpv5")
FeaturePlot(SO_distal1_clean, "Aqp2")
FeaturePlot(SO_distal1_clean, "Slc8a1")
FeaturePlot(SO_distal1_clean, "Kcnj10")

DimPlot(SO_distal1_clean, reduction = "umap", label = TRUE, label.size = 10, split.by = "region")

# ============================================================================
# New annotation
# ============================================================================

# ============================================================
# 1. Seleccionar columna de clusters
# ============================================================

cluster_col <- "seurat_clusters"

# Si corresponde a SCT_snn_res.3:
# cluster_col <- "SCT_snn_res.3"

meta <- SO_distal1_clean[[]]

if (!cluster_col %in% colnames(meta)) {
  stop("No existe la columna: ", cluster_col)
}

clusters <- as.character(meta[[cluster_col]])

if (anyNA(clusters)) {
  stop("Hay celulas sin numero de cluster.")
}

# ============================================================
# 2. Mapa actualizado de los 64 clusters
# ============================================================

mapa_clusters <- c(
  "0"  = "ICA-1",
  "1"  = "CD-4",
  "2"  = "CD-5",
  "3"  = "Doublet-6",
  "4"  = "CD-18",
  "5"  = "ICA-2",
  "6"  = "DCT1-6",
  "7"  = "DCT2-2",
  "8"  = "CD-10",
  "9"  = "CD-15",
  "10" = "CD-12",
  "11" = "CD-7",
  "12" = "ICB-3",
  "13" = "CD-2",
  "14" = "CNTt",
  "15" = "CD-19",
  "16" = "ICB-4",
  "17" = "ICA-4",
  "18" = "DCT1-9",
  "19" = "CD-14",
  "20" = "CD-17",
  "21" = "CNT1",
  "22" = "DCT1-8",
  "23" = "ICA-6",
  "24" = "CD-16",
  "25" = "ICB-5",
  "26" = "DCT1-3",
  "27" = "DCT2-4",
  "28" = "Doublet-4",
  "29" = "CD-9",
  "30" = "DCT1-7",
  "31" = "DCT1-2",
  "32" = "Doublet-1",
  "33" = "CNT2-1",
  "34" = "CD-3",
  "35" = "DCT1-5",
  "36" = "CD-11",
  "37" = "ICA-7",
  "38" = "CD-8",
  "39" = "Doublet-7",
  "40" = "DCT1-1",
  "41" = "URO-1",
  "42" = "DCT2-3",
  "43" = "DCT1-10",
  "44" = "DCT1-11",
  "45" = "ICA-8",
  "46" = "CNT2-2",
  "47" = "CD-20",
  "48" = "CD-21",
  "49" = "Doublet-5",
  "50" = "CD-1",
  "51" = "CD-13",
  "52" = "ICA-3",
  "53" = "DCT1-4",
  "54" = "URO-2",
  "55" = "DCT2-1",
  "56" = "URO-3",
  "57" = "Doublet-3",
  "58" = "ICB-2",
  "59" = "CD-6",
  "60" = "ICB-1",
  "61" = "Doublet-2",
  "62" = "ICB-6",
  "63" = "ICA-5"
)

# ============================================================
# 3. Verificar las anotaciones
# ============================================================

if (
  length(mapa_clusters) != 64 ||
  anyDuplicated(names(mapa_clusters)) ||
  !setequal(names(mapa_clusters), as.character(0:63))
) {
  stop("El mapa debe contener los clusters 0 a 63.")
}

sin_anotar <- setdiff(
  unique(clusters),
  names(mapa_clusters)
)

if (length(sin_anotar) > 0) {
  stop(
    "Clusters sin anotacion: ",
    paste(sin_anotar, collapse = ", ")
  )
}

# ============================================================
# 4. subclass1.distal
# Todos los subgrupos individuales
# ============================================================

subclass1 <- unname(mapa_clusters[clusters])

# ============================================================
# 5. subclass2.distal
#
# DCT1: agrupados
# DCT2: separados
# CNT1, CNTt, CNT2-1, CNT2-2: separados
# CD-1 a CD-4: separados
# CD-5 a CD-21: agrupados
# URO, ICA, ICB: agrupados
# Doublets: agrupados
# ============================================================

subclass2 <- dplyr::case_when(
  grepl("^DCT1-", subclass1) ~ "DCT1",

  subclass1 %in% paste0("CD-", 1:4) ~ subclass1,

  grepl("^CD-", subclass1) ~ "CD",

  grepl("^URO-", subclass1) ~ "URO",

  grepl("^ICA-", subclass1) ~ "ICA",

  grepl("^ICB-", subclass1) ~ "ICB",

  grepl("^Doublet-", subclass1) ~ "Doublet",

  TRUE ~ subclass1
)

# ============================================================
# 6. subclass3.distal
#
# DCT1: agrupados
# DCT2: agrupados
# CNT: separados
# CD: todos agrupados
# URO, ICA, ICB: agrupados
# Doublets: agrupados
# ============================================================

subclass3 <- dplyr::case_when(
  grepl("^DCT2-", subclass2) ~ "DCT2",

  grepl("^CD-", subclass2) ~ "CD",

  TRUE ~ subclass2
)

# ============================================================
# 7. Orden de los factores
# ============================================================

niveles_subclass1 <- c(
  paste0("DCT1-", 1:11),

  paste0("DCT2-", 1:4),

  "CNT1",
  "CNTt",
  paste0("CNT2-", 1:2),

  paste0("CD-", 1:21),

  paste0("URO-", 1:3),

  paste0("ICA-", 1:8),

  paste0("ICB-", 1:6),

  paste0("Doublet-", 1:7)
)

niveles_subclass2 <- c(
  "DCT1",

  paste0("DCT2-", 1:4),

  "CNT1",
  "CNTt",
  paste0("CNT2-", 1:2),

  paste0("CD-", 1:4),
  "CD",

  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

niveles_subclass3 <- c(
  "DCT1",
  "DCT2",

  "CNT1",
  "CNTt",
  paste0("CNT2-", 1:2),

  "CD",
  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

# ============================================================
# 8. Crear columnas de metadata
# ============================================================

anotaciones <- data.frame(
  subclass1.distal = factor(
    subclass1,
    levels = niveles_subclass1
  ),

  subclass2.distal = factor(
    subclass2,
    levels = niveles_subclass2
  ),

  subclass3.distal = factor(
    subclass3,
    levels = niveles_subclass3
  ),

  row.names = rownames(meta)
)

if (anyNA(anotaciones)) {
  stop("Hay anotaciones sin nivel de factor.")
}

SO_distal1_clean <- AddMetaData(
  object = SO_distal1_clean,
  metadata = anotaciones
)

# ============================================================
# 9. Definir identidad activa
# ============================================================

Idents(SO_distal1_clean) <- "subclass1.distal"

# ============================================================
# 10. Revisar correspondencias
# ============================================================

revision <- unique(data.frame(
  cluster = clusters,
  anotaciones,
  row.names = NULL
))

revision <- revision[
  order(as.integer(revision$cluster)),
]

print(revision, row.names = FALSE)

# Numero de celulas por anotacion
print(table(
  SO_distal1_clean$subclass1.distal,
  useNA = "ifany"
))

print(table(
  SO_distal1_clean$subclass2.distal,
  useNA = "ifany"
))

print(table(
  SO_distal1_clean$subclass3.distal,
  useNA = "ifany"
))

# ============================================================
# 11. UMAP individual - subclass1.distal
# ============================================================

X1 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass1.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  pt.size = 0.1
) +
  ggtitle("Subclass 1 - Detailed Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X1)

# ============================================================
# 12. UMAP individual - subclass2.distal
# ============================================================

X2 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass2.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 4,
  pt.size = 0.1
) +
  ggtitle("Subclass 2 - Intermediate Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X2)

# ============================================================
# 13. UMAP individual - subclass3.distal
# ============================================================

X3 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass3.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 4,
  pt.size = 0.1
) +
  ggtitle("Subclass 3 - Grouped Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X3)

# ============================================================
# 14. UMAP comparativo
# ============================================================

print(
  X1 + X2 + X3 +
    plot_layout(ncol = 3)
)

# ============================================================
# 15. UMAP individuales split by regions
# ============================================================

if ("regions" %in% colnames(SO_distal1_clean[[]])) {

  # subclass1.distal
  X1_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass1.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 1 - Split by Regions"
    )

  print(X1_regions)

  # subclass2.distal
  X2_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass2.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 2 - Split by Regions"
    )

  print(X2_regions)

  # subclass3.distal
  X3_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass3.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 3 - Split by Regions"
    )

  print(X3_regions)

} else {

  message(
    "No existe la columna 'regions'. ",
    "Se omitieron los UMAP divididos por region."
  )
}

# ============================================================
# 16. Verificacion de CNT, CD y Doublets
# ============================================================

revision_CNT_CD_Doublet <- revision[
  grepl(
    "^(CNT|CD-|Doublet)",
    as.character(revision$subclass1.distal)
  ),
]

print(
  revision_CNT_CD_Doublet,
  row.names = FALSE
)

# ============================================================================
# New annotation
# ============================================================================

# ============================================================
# SO_distal1_clean - Annotation of 64 clusters
# Final updated classification
# ============================================================

# ============================================================
# 1. Seleccionar columna de clusters
# ============================================================

cluster_col <- "seurat_clusters"

# Si corresponde a SCT_snn_res.3:
# cluster_col <- "SCT_snn_res.3"

meta <- SO_distal1_clean[[]]

if (!cluster_col %in% colnames(meta)) {
  stop("No existe la columna: ", cluster_col)
}

clusters <- as.character(meta[[cluster_col]])

if (anyNA(clusters)) {
  stop("Hay celulas sin numero de cluster.")
}

# ============================================================
# 2. Mapa actualizado de los 64 clusters
#
# DCT2-3 original -> Doublet-8
# DCT2-4 original -> DCT2-3
# ============================================================

mapa_clusters <- c(
  "0"  = "ICA-1",
  "1"  = "CD-4",
  "2"  = "CD-5",
  "3"  = "Doublet-6",
  "4"  = "CD-18",
  "5"  = "ICA-2",
  "6"  = "DCT1-6",
  "7"  = "DCT2-2",
  "8"  = "CD-10",
  "9"  = "CD-15",
  "10" = "CD-12",
  "11" = "CD-7",
  "12" = "ICB-3",
  "13" = "CD-2",
  "14" = "CNTt",
  "15" = "CD-19",
  "16" = "ICB-4",
  "17" = "ICA-4",
  "18" = "DCT1-9",
  "19" = "CD-14",
  "20" = "CD-17",
  "21" = "CNT1",
  "22" = "DCT1-8",
  "23" = "ICA-6",
  "24" = "CD-16",
  "25" = "ICB-5",
  "26" = "DCT1-3",
  "27" = "DCT2-3",
  "28" = "Doublet-4",
  "29" = "CD-9",
  "30" = "DCT1-7",
  "31" = "DCT1-2",
  "32" = "Doublet-1",
  "33" = "CNT2-1",
  "34" = "CD-3",
  "35" = "DCT1-5",
  "36" = "CD-11",
  "37" = "ICA-7",
  "38" = "CD-8",
  "39" = "Doublet-7",
  "40" = "DCT1-1",
  "41" = "URO-1",
  "42" = "Doublet-8",
  "43" = "DCT1-10",
  "44" = "DCT1-11",
  "45" = "ICA-8",
  "46" = "CNT2-2",
  "47" = "CD-20",
  "48" = "CD-21",
  "49" = "Doublet-5",
  "50" = "CD-1",
  "51" = "CD-13",
  "52" = "ICA-3",
  "53" = "DCT1-4",
  "54" = "URO-2",
  "55" = "DCT2-1",
  "56" = "URO-3",
  "57" = "Doublet-3",
  "58" = "ICB-2",
  "59" = "CD-6",
  "60" = "ICB-1",
  "61" = "Doublet-2",
  "62" = "ICB-6",
  "63" = "ICA-5"
)

# ============================================================
# 3. Verificar el mapa y los clusters
# ============================================================

if (
  length(mapa_clusters) != 64 ||
  anyDuplicated(names(mapa_clusters)) ||
  !setequal(names(mapa_clusters), as.character(0:63))
) {
  stop("El mapa debe contener exactamente los clusters 0 a 63.")
}

sin_anotar <- setdiff(
  unique(clusters),
  names(mapa_clusters)
)

if (length(sin_anotar) > 0) {
  stop(
    "Clusters sin anotacion: ",
    paste(sin_anotar, collapse = ", ")
  )
}

if (anyDuplicated(unname(mapa_clusters))) {
  stop("Hay nombres duplicados en mapa_clusters.")
}

# ============================================================
# 4. subclass1.distal
#
# Mantener todos los subgrupos individuales
# ============================================================

subclass1 <- unname(mapa_clusters[clusters])

# ============================================================
# 5. subclass2.distal
#
# DCT1: agrupados
# DCT2-1, DCT2-2 y DCT2-3: separados
# CNT1, CNTt, CNT2-1, CNT2-2: separados
# CD-1 a CD-4: separados
# CD-5 a CD-21: agrupados como CD
# URO, ICA, ICB: agrupados
# Doublet-1 a Doublet-8: agrupados
# ============================================================

subclass2 <- dplyr::case_when(
  grepl("^DCT1-", subclass1) ~ "DCT1",

  subclass1 %in% paste0("CD-", 1:4) ~ subclass1,

  grepl("^CD-", subclass1) ~ "CD",

  grepl("^URO-", subclass1) ~ "URO",

  grepl("^ICA-", subclass1) ~ "ICA",

  grepl("^ICB-", subclass1) ~ "ICB",

  grepl("^Doublet-", subclass1) ~ "Doublet",

  TRUE ~ subclass1
)

# ============================================================
# 6. subclass3.distal
#
# DCT1: agrupados
# DCT2: agrupados
# CNT1: separado
# CNTt: separado
# CNT2-1 y CNT2-2: agrupados como CNT2
# CD: todos agrupados
# URO, ICA, ICB: agrupados
# Doublets: todos agrupados
# ============================================================

subclass3 <- dplyr::case_when(
  grepl("^DCT2-", subclass2) ~ "DCT2",
  grepl("^CNT2-", subclass2) ~ "CNT2",
  grepl("^CD-", subclass2) ~ "CD",
  TRUE ~ subclass2
)

# ============================================================
# 7. Orden de factores
# ============================================================

niveles_subclass1 <- c(
  paste0("DCT1-", 1:11),

  paste0("DCT2-", 1:3),

  "CNT1",
  "CNTt",
  paste0("CNT2-", 1:2),

  paste0("CD-", 1:21),

  paste0("URO-", 1:3),

  paste0("ICA-", 1:8),

  paste0("ICB-", 1:6),

  paste0("Doublet-", 1:8)
)

niveles_subclass2 <- c(
  "DCT1",

  paste0("DCT2-", 1:3),

  "CNT1",
  "CNTt",
  paste0("CNT2-", 1:2),

  paste0("CD-", 1:4),
  "CD",

  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

niveles_subclass3 <- c(
  "DCT1",
  "DCT2",

  "CNT1",
  "CNTt",
  "CNT2",

  "CD",
  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

# ============================================================
# 8. Crear columnas de metadata
# ============================================================

anotaciones <- data.frame(
  subclass1.distal = factor(
    subclass1,
    levels = niveles_subclass1
  ),

  subclass2.distal = factor(
    subclass2,
    levels = niveles_subclass2
  ),

  subclass3.distal = factor(
    subclass3,
    levels = niveles_subclass3
  ),

  row.names = rownames(meta)
)

if (anyNA(anotaciones)) {
  stop("Hay anotaciones sin nivel de factor.")
}

SO_distal1_clean <- AddMetaData(
  object = SO_distal1_clean,
  metadata = anotaciones
)

# ============================================================
# 9. Definir identidad activa
# ============================================================

Idents(SO_distal1_clean) <- "subclass1.distal"

# ============================================================
# 10. Revisar correspondencias
# ============================================================

revision <- unique(data.frame(
  cluster = clusters,
  anotaciones,
  row.names = NULL
))

revision <- revision[
  order(as.integer(revision$cluster)),
]

print(revision, row.names = FALSE)

# Numero de celulas por anotacion
print(table(
  SO_distal1_clean$subclass1.distal,
  useNA = "ifany"
))

print(table(
  SO_distal1_clean$subclass2.distal,
  useNA = "ifany"
))

print(table(
  SO_distal1_clean$subclass3.distal,
  useNA = "ifany"
))

# ============================================================
# 11. UMAP individual - subclass1.distal
# ============================================================

X1 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass1.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 3,
  pt.size = 0.1
) +
  ggtitle("Subclass 1 - Detailed Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X1)

# ============================================================
# 12. UMAP individual - subclass2.distal
# ============================================================

X2 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass2.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 4,
  pt.size = 0.1
) +
  ggtitle("Subclass 2 - Intermediate Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X2)

# ============================================================
# 13. UMAP individual - subclass3.distal
# ============================================================

X3 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  group.by = "subclass3.distal",
  label = TRUE,
  repel = TRUE,
  label.size = 4,
  pt.size = 0.1
) +
  ggtitle("Subclass 3 - Grouped Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(X3)

# ============================================================
# 14. UMAP comparativo
# ============================================================

print(
  X1 + X2 + X3 +
    plot_layout(ncol = 3)
)

# ============================================================
# 15. UMAP individuales split by regions
# ============================================================

if ("regions" %in% colnames(SO_distal1_clean[[]])) {

  # subclass1.distal
  X1_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass1.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 1 - Split by Regions"
    )

  print(X1_regions)

  # subclass2.distal
  X2_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass2.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 2 - Split by Regions"
    )

  print(X2_regions)

  # subclass3.distal
  X3_regions <- DimPlot(
    SO_distal1_clean,
    reduction = "umap",
    group.by = "subclass3.distal",
    split.by = "regions",
    label = TRUE,
    repel = TRUE,
    label.size = 3,
    pt.size = 0.1,
    ncol = 3
  ) +
    plot_annotation(
      title = "Subclass 3 - Split by Regions"
    )

  print(X3_regions)

} else {

  message(
    "No existe la columna 'regions'. ",
    "Se omitieron los UMAP divididos por region."
  )

}

# ============================================================
# 16. Verificacion de DCT2, CNT, CD y Doublets
# ============================================================

revision_final <- revision[
  grepl(
    "^(DCT2-|CNT|CD-|Doublet)",
    as.character(revision$subclass1.distal)
  ),
]

print(revision_final, row.names = FALSE)

# ============================================================
# 17. Verificar los ocho doublets originales
# ============================================================

clusters_doublet <- names(mapa_clusters)[
  grepl("^Doublet-", mapa_clusters)
]

revision_doublets <- data.frame(
  cluster_original = as.integer(clusters_doublet),
  annotation = unname(mapa_clusters[clusters_doublet])
)

revision_doublets <- revision_doublets[
  order(
    as.integer(sub("^Doublet-", "", revision_doublets$annotation))
  ),
]

print(revision_doublets, row.names = FALSE)

# ============================================================================
# New annotation
# ============================================================================

# ============================================================
# 1. subclass1.distal - Todos los subgrupos
# ============================================================

X1 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  label = TRUE,
  label.size = 3,
  group.by = "subclass1.distal"
) +
  ggtitle("UMAP - subclass1.distal") +
  theme(plot.title = element_text(hjust = 0.5))

X2 <- DotPlot(
  SO_distal1_clean,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass1.distal"
) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "Spatial markers - subclass1.distal"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    axis.text.y = element_text(size = 8)
  )

print(X1 + X2 + plot_layout(widths = c(1, 1.5)))


# ============================================================
# 2. subclass2.distal - Agrupación intermedia
# ============================================================

X3 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  label = TRUE,
  label.size = 4,
  group.by = "subclass2.distal"
) +
  ggtitle("UMAP - subclass2.distal") +
  theme(plot.title = element_text(hjust = 0.5))

X4 <- DotPlot(
  SO_distal1_clean,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass2.distal"
) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "Spatial markers - subclass2.distal"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9)
  )

print(X3 + X4 + plot_layout(widths = c(1, 1.5)))


# ============================================================
# 3. subclass3.distal - Tipos celulares agrupados
# ============================================================

X5 <- DimPlot(
  SO_distal1_clean,
  reduction = "umap",
  label = TRUE,
  label.size = 4,
  group.by = "subclass3.distal"
) +
  ggtitle("UMAP - subclass3.distal") +
  theme(plot.title = element_text(hjust = 0.5))

X6 <- DotPlot(
  SO_distal1_clean,
  features = markers.to.plot1,
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  group.by = "subclass3.distal"
) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Clusters",
    title = "Spatial markers - subclass3.distal"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10)
  )

print(X5 + X6 + plot_layout(widths = c(1, 1.5)))

# ============================================================================
# Level 1
# ============================================================================

X1<-DimPlot(SO_distal1_clean, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass1.distal") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X2<-DotPlot(SO_distal1_clean,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass1.distal") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X1+X2


X3<-DimPlot(SO_distal1_clean, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass2.distal") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X4<-DotPlot(SO_distal1_clean,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass2.distal") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()

X3+X4


X5<-DimPlot(SO_distal1_clean, reduction = "umap", label = TRUE, label.size = 4, group.by = "subclass3.distal") +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X6<-DotPlot(SO_distal1_clean,
features = markers.to.plot1,
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "subclass3.distal") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") +
  NoLegend()


X5+X6

# ============================================================================
# Level 1
# ============================================================================

df_export <- data.frame(
  cell_id = Cells(SO_distal1_clean),
  group   = SO_distal1_clean@meta.data$subclass1.distal
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region7_cluster_DISTAL1.csv"), row.names = FALSE)


df_export <- data.frame(
  cell_id = Cells(SO_distal1_clean),
  group   = SO_distal1_clean@meta.data$subclass2.distal
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region7_cluster_DISTAL2.csv"), row.names = FALSE)


df_export <- data.frame(
  cell_id = Cells(SO_distal1_clean),
  group   = SO_distal1_clean@meta.data$subclass3.distal
) %>%
  tibble::rownames_to_column("row") %>%
  select(-row)

# Save as CSV

write.csv(df_export, here("region7_cluster_DISTAL3.csv"), row.names = FALSE)

# ============================================================================
# Save new annotated File JBL
# ============================================================================

# guardar nuevo archivo .qs
qsave(
  SO_distal1_clean,
  here("region7_xenium_distance_spatial_JBL_DISTAL_october.13.2026.qs")
)

# ============================================================================
# Session Info
# ============================================================================

Sys.time()

sessionInfo()
