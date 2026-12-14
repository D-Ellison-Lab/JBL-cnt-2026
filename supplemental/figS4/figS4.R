# Supplemental Figure 4. Selected markers and differential expression profiles distinguish CNT populations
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
# Fig. S4A-D: feature plots of Slc8a1, Kl, Klk1 and Egfem1
# ============================================================================

p1<-FeaturePlot(SO_1, "Slc8a1", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p2<-FeaturePlot(SO_1, "Kl", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p3<-FeaturePlot(SO_1, "Egfem1", reduction = "umap",  cols = c("lightgrey", "darkblue"))
p4<-FeaturePlot(SO_1, "Kl", reduction = "umap",  cols = c("lightgrey", "darkblue"))

p1
p2
p3
p4


ggsave(here("Featureplot_Slc8a1.tiff"), device = "tiff", plot = p1, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Kl.tiff"), device = "tiff", plot = p2, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Egfem1.tiff"), device = "tiff", plot = p3, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')
ggsave(here("Featureplot_Kl.tiff"), device = "tiff", plot = p4, width = 6, height = 5, units = c("in"), dpi = 700, compression = 'lzw')

# ============================================================================
# Complete DEG list (supplemental table): class_distal annotation and DEGs per population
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


# ============================================================
# 4. Identify cell populations for DEG analysis
# ============================================================

# Include only populations containing cells
clusters <- names(
  which(table(Idents(SO_1)) > 0)
)

print(clusters)


# ============================================================
# 5. Create environment to store DEG results
# ============================================================

DEG.env <- new.env()


# ============================================================
# 6. Identify markers for each cell population
# ============================================================

for (i in clusters) {

  message("Processing cell type: ", i)

  # Identify marker genes against all other cell types
  DEGs <- FindMarkers(
    SO_1,
    ident.1 = i,
    logfc.threshold = 0.1,
    min.pct = 0.3
  )

  # Add gene names and retain significant genes
  DEGs <- DEGs %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::filter(p_val_adj < 0.05) %>%
    dplyr::arrange(dplyr::desc(avg_log2FC))

  # Store DEG results
  assign(
    paste0("DEGs_", gsub("[^A-Za-z0-9_]", "_", i)),
    DEGs,
    envir = DEG.env
  )

  # Select the top 10 markers
  DEGs_top10 <- head(DEGs, 10)

  # Display marker table
  df <- DEGs_top10 %>%
    kableExtra::kbl(
      caption = paste("Top 10 DEGs from", i)
    ) %>%
    kableExtra::kable_styling(
      bootstrap_options = c("striped", "hover"),
      font_size = 12
    )

  print(df)
}


# ============================================================
# 7. Save DEG results as RData
# ============================================================


# List all objects stored in the DEG environment
list_objects <- ls(envir = DEG.env)

# Save all DEG objects into a single RData file
save(
  list = list_objects,
  file = here::here("Distal_DEGs_October2026.RData"),
  envir = DEG.env
)


# ============================================================
# 8. Prepare DEG tables for Excel export
# ============================================================

# Generate expected object names using the same naming
# convention applied when storing DEGs in the environment
ordered_names <- paste0(
  "DEGs_",
  gsub("[^A-Za-z0-9_]", "_", clusters)
)

# Identify available DEG objects
available_names <- ordered_names[
  ordered_names %in% list_objects
]

# Check for missing DEG objects
missing_names <- setdiff(
  ordered_names,
  list_objects
)

if (length(missing_names) > 0) {
  warning(
    "Missing DEG objects: ",
    paste(missing_names, collapse = ", ")
  )
}

# Retrieve DEG tables in the predefined cluster order
alldf <- mget(
  available_names,
  envir = DEG.env
)

# Keep only data frames
alldf <- alldf[
  vapply(alldf, is.data.frame, logical(1))
]

# Stop if no valid DEG tables were found
if (length(alldf) == 0) {
  stop("No DEG data frames found in DEG.env.")
}


# ============================================================
# 9. Assign Excel sheet names
# ============================================================

# Use original cell-type names for Excel sheets
# This preserves the predefined cluster order
names(alldf) <- clusters[
  match(names(alldf), ordered_names)
]

# Verify sheet names
print(names(alldf))

# Check number of significant DEGs per cell type
print(
  sapply(alldf, nrow)
)


# ============================================================
# 10. Export DEG tables to Excel
# ============================================================

# Create one Excel worksheet per cell type
openxlsx::write.xlsx(
  x = alldf,
  file = here::here("Distal_DEGs_October2026.xlsx"),
  overwrite = TRUE
)

message(
  "Excel file saved successfully: ",
  here::here("Distal_DEGs_October2026.xlsx")
)

# ============================================================================
# Prerequisite: class_CNT_Ellison annotation (same code as Fig. 3A)
# ============================================================================

# ------------------------------------------------------------------
# 1. Create metadata column and annotate cell types
# ------------------------------------------------------------------

# Copy original Seurat cluster identities
SO_1$class_CNT_Ellison <- SO_1$seurat_clusters

# Assign cell-type annotations based on original Seurat clusters
SO_1@meta.data <- SO_1@meta.data %>%
  mutate(
    class_CNT_Ellison = dplyr::case_when(
      as.character(class_CNT_Ellison) %in% c("0", "2", "4", "10") ~ "DCT1",
      as.character(class_CNT_Ellison) == "1"  ~ "DCT2",
      as.character(class_CNT_Ellison) == "3"  ~ "CNT1",
      as.character(class_CNT_Ellison) == "5"  ~ "CNT_T",
      as.character(class_CNT_Ellison) == "6"  ~ "CNT2",
      as.character(class_CNT_Ellison) == "7"  ~ "PC-CD",
      as.character(class_CNT_Ellison) %in% as.character(8:19) ~ "Others",
      .default = NA_character_
    )
  )

# Define cell-type order for visualization
celltype_order <- c(
  "DCT1", "DCT2", "CNT1", "CNT_T",
  "CNT2", "PC-CD", "Others"
)

SO_1$class_CNT_Ellison <- factor(
  SO_1$class_CNT_Ellison,
  levels = celltype_order
)

# Verify cell-type annotations
table(SO_1$class_CNT_Ellison, useNA = "ifany")


# ------------------------------------------------------------------
# 2. Define cell-type color palette
# ------------------------------------------------------------------

celltype_colors.3 <- c(
  "DCT1"   = "#179A8E",
  "DCT2"   = "#C33C2E",
  "CNT1"   = "#56B4E9",
  "CNT_T"  = "#2F73B7",
  "CNT2"   = "#4DBBD5",
  "PC-CD"  = "#232E62",
  "Others" = "#E0E0E0"
)


# ------------------------------------------------------------------
# 3. Generate UMAP
# ------------------------------------------------------------------

f3 <- DimPlot(
  SO_1,
  group.by = "class_CNT_Ellison",
  label = FALSE,
  reduction = "umap"
) +
  scale_color_manual(values = celltype_colors.3) +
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

f3


# ------------------------------------------------------------------
# 4. Export figure
# ------------------------------------------------------------------

ggsave(
  here("Figure3A_class_CNT_Ellison_umap.tiff"),
  device = "tiff",
  plot = f3,
  width = 6.5,
  height = 5,
  units = "in",
  dpi = 700,
  compression = "lzw"
)

# ============================================================================
# Fig. S4E: dot plot of selected DEGs
# ============================================================================

f2<-DotPlot(SO_1,
        features = c("Egfem1", "Klk1", "Gm26618", "S100g", "A4galt", "Angpt1", "Slc2a9", "Trpv5", "Col27a1", "Scnn1g", #CNT1
                     "Prr5l", "Cav1", "Plppr1", "Tbck", "Crybg1", "Kif26b", "Hsd11b2", "Atp2b2", "Kcnc2", "St6gal1", #CNT1/2 Trpv5 rep
                     "Spock3", "Mgat4c", "Kcnh5", "Il1rapl1", "Ncam2", "Col26a1", "Mcoln3", "Cyp7b1", "Rbfox1", "BC018473" #CNT2
                    ), 
        group.by = "class_CNT_Ellison", 
        cols = c("lightgrey", "darkblue"),
        dot.scale = 8,
        dot.min = 0,
        scale.max = 100,
        scale.min = 0,
        col.min = -0.4,
        col.max = 0.4) +
  #coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

f2


ggsave(here("Dotplot_topDEGs_CNT.svg"), plot = f2, device = "svg")
