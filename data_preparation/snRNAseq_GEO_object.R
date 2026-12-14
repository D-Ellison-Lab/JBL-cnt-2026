# snRNA-seq: final Seurat object for GEO (SO_Calb_INTACT.rds)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Records how SO_Calb_INTACT.rds was cleaned for GEO.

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
# Prepare and save the GEO object
# ============================================================================

# ============================================================
# 1. Prepare Calbindin-INTACT Seurat object for publication
# ============================================================

# Removed metadata columns not required for the manuscript.
# Retained QC metrics, sample information, clustering results,
# and final cell-type annotations (Knepper, CNT,distal and CNT_IC).
# Original expression data and dimensionality reductions
# remain unchanged.

# Preserve original Seurat object
SO_Calb_INTACT <- SO_1

colnames(SO_Calb_INTACT@meta.data)

# Define metadata columns to remove
metadata_remove <- c(
  "class.drug",
  "class.drug.short",
  "class.prep",
  "class.sex",
  "class.date",
  "class.merge1",
  "class.merge2",
  "class_merge3",
  "UMAP_2"
)

# Remove unnecessary metadata columns
SO_Calb_INTACT@meta.data <- SO_Calb_INTACT@meta.data[
  ,
  !colnames(SO_Calb_INTACT@meta.data) %in% metadata_remove,
  drop = FALSE
]


# ============================================================
# 2. Verify final metadata
# ============================================================

# Check retained metadata columns
colnames(SO_Calb_INTACT@meta.data)

# Verify final cell-type annotations
required_annotations <- c(
  "class_Knepper_markers",
  "class_CNT_Ellison",
  "class_distal", 
  "Ca_cassette_JBL1",
  "water_cassette1",
  "Na_cassette1",
  "class_CNT_IC"
)

stopifnot(
  all(required_annotations %in% colnames(SO_Calb_INTACT@meta.data))
)

# Check cell-type distributions
table(SO_Calb_INTACT$class_Knepper_markers, useNA = "ifany")
table(SO_Calb_INTACT$class_CNT_Ellison, useNA = "ifany")
table(SO_Calb_INTACT$class_CNT_IC, useNA = "ifany")

# Verify no missing final annotations
stopifnot(
  all(
    !is.na(SO_Calb_INTACT@meta.data[, required_annotations])
  )
)

# Verify object integrity
validObject(SO_Calb_INTACT)

# Verify dimensionality reductions
Reductions(SO_Calb_INTACT)


# ============================================================
# 3. Save cleaned Seurat object
# ============================================================

saveRDS(
  SO_Calb_INTACT,
  file = here::here("SO_Calb_INTACT.rds"),
  compress = "xz"
)

# Confirm file was saved
file.exists(here::here("SO_Calb_INTACT.rds"))

# Display file size
file.info(here::here("SO_Calb_INTACT.rds"))$size / 1024^3
