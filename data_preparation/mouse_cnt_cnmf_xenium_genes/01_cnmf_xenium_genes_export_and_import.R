# Xenium-panel-gene cNMF of snRNA-seq CNT nuclei (K = 6): export counts, then add usages
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Used by Supplemental Fig. 11. The sections before "Post-Python" export the counts; run steps 02-04 (Python);
# then the "Post-Python" sections add the K = 6 usages and save data/CALB1_INTACT_VEH_CNT_only_cNMF.rds.

library(Matrix)
library(Seurat)
library(tidyverse)
library(here)
library(data.table)

# ============================================================================
# cNMF, Xenium genes only: Setup and Load Data
# ============================================================================

EXPERIMENT_NAME <- "CNT_Proj"
processed_data_dir <- here("data")

# Load the full DCT object containing the aligned object
seu_obj <- readRDS(file.path(processed_data_dir, "05_CALB1_INTACT_cNMF_Programs.rds"))

# ============================================================================
# cNMF, Xenium genes only: Clean Data
# ============================================================================

## only controls
seu_obj <- subset(seu_obj, subset = Treatment == "VEH")


## only CNT
seu_obj <- subset(seu_obj, subset = new_annotations %in% c("CNT1", "CNT2", "CNTt"))

## only Xenium genes
xenium_genes <- read.csv(
  here("results", "xenium_genes.csv")
)$gene

shared_genes <- intersect(
  rownames(seu_obj[["RNA"]]),
  xenium_genes
)

seu_obj <- subset(
  seu_obj,
  features = shared_genes
)

nrow(seu_obj)

# ============================================================================
# cNMF, Xenium genes only: Export Matrix Data for Python
# ============================================================================

# Extract the raw counts matrix
raw_counts <- LayerData(
  object = seu_obj,
  assay = "RNA",
  layer = "counts"
)

# Transpose the matrix (Cells as rows, Genes as columns)
counts_t <- t(raw_counts)

# Export the numerical matrix, barcodes, and genes
# Create the cnmf folder
cnmf_dir <- file.path("cnmf", "xenium_genes")

dir.create(cnmf_dir, recursive = TRUE, showWarnings = FALSE)

Matrix::writeMM(counts_t, file = file.path(cnmf_dir, "raw_counts.mtx"))
write.table(rownames(counts_t), 
            file = file.path(cnmf_dir, "barcodes.tsv"), 
            sep = "\t", quote = FALSE, 
            row.names = FALSE, col.names = FALSE)
write.table(colnames(counts_t), 
            file = file.path(cnmf_dir, "genes.tsv"), 
            sep = "\t", quote = FALSE, 
            row.names = FALSE, col.names = FALSE)

print("Export complete! Files are saved in Workspace")

# ============================================================================
# cNMF, Xenium genes only: Add as a New Reduction Model
# ============================================================================

usage <- read.csv(
          here("cnmf",
               "xenium_genes",
               "exports",
               "K6",
               "K6_program_usage.csv"),
          row.names = 1,
          check.names = FALSE)

colnames(usage) <- paste0("cNMF_P", colnames(usage))

usage <- usage[
  colnames(seu_obj),
  ,
  drop = FALSE]

seu_obj <- AddMetaData(seu_obj, metadata = usage)

# ============================================================================
# cNMF, Xenium genes only: Summary of Usage
# ============================================================================

program_cols <- grep(
  "^cNMF_P",
  colnames(seu_obj@meta.data),
  value = TRUE
)

avg_usage <- seu_obj@meta.data %>%
  group_by(new_annotations) %>%
  summarise(
    across(
      all_of(program_cols),
      mean
    )
  )

avg_usage

VlnPlot(
  seu_obj,
  features = program_cols,
  group.by = "new_annotations",
  pt.size = 0,
  ncol = 3
)

# ============================================================================
# cNMF, Xenium genes only: Save
# ============================================================================

saveRDS(
  seu_obj,
  here("data", "CALB1_INTACT_VEH_CNT_only_cNMF.rds")
)
