# snRNA-seq: prepare the GEO object (SO_Calb_INTACT.rds) for the other scripts
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: CALB1-INTACT snRNA-seq Seurat object SO_Calb_INTACT.rds (GEO accession GSE358436).
# Run this first. Output: data/05_CALB1_INTACT_cNMF_Programs.rds, read by Fig. 3E and the scripts in data_preparation.

library(Seurat)

# ============================================================================
# Add the sample and cell-type columns
# ============================================================================

so <- readRDS("SO_Calb_INTACT.rds")

# All nuclei are from vehicle-treated mice; sample 489 is replicate 1 and sample 672 is replicate 2
so$Treatment <- "VEH"
so$Rep <- unname(c("489" = "VEH1", "672" = "VEH2")[as.character(so$Sample)])

# Cell types, with CNT_T written as CNTt
cell_type <- as.character(so$class_distal)
cell_type[cell_type == "CNT_T"] <- "CNTt"
so$final_annotations <- cell_type
so$new_annotations <- cell_type

stopifnot(!anyNA(so$Rep), !anyNA(so$final_annotations))

# Cell names start with the replicate (VEH1_, VEH2_) instead of the sample number
so <- RenameCells(so, new.names = paste0(so$Rep, sub("^[0-9]+", "", colnames(so))))

table(so$final_annotations, so$Rep)

# ============================================================================
# Save
# ============================================================================

dir.create("data", showWarnings = FALSE)
saveRDS(so, "data/05_CALB1_INTACT_cNMF_Programs.rds")
