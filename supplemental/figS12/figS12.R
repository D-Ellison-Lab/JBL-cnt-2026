# Supplemental Figure 12. Regional distribution of distal tubule populations in Xenium sample 1
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: reanalyzed public mouse kidney Xenium data (two male kidneys; sample 1 = Region 1, sample 2 = Region 7),
# as the annotated .qs objects and cell-annotation CSVs made by the scripts in data_preparation/.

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
library(openxlsx)
library(gplots)
library(ggvenn)
library(BPCells)
library(presto)
library(glmGamPoi)
library(purrr)
library(readr)
library(sf)
library(sp)
library(ggnewscale)

# ============================================================================
# Setup: packages
# ============================================================================

options(future.globals.maxSize = 64 * 1024^3) # 55 GB
getOption("future.globals.maxSize") #59055800320


set.seed(12345)
here()

# ============================================================================
# Setup
# ============================================================================

# Core project utilities

# Seurat / spatial plotting

# Data manipulation

# Spatial geometry

# Plotting

# Global chunk settings for reproducibility and sharing
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  error = FALSE,
  message = FALSE,
  fig.align = "center"
)

# ============================================================================
# Load sample 1 (Region 1) and its annotations
# ============================================================================

XSO <- qread(here("region1_xenium_distance_spatial_JBL_annotated_regions.qs"))
  
df <- read.csv(here("region1_DISTAL4_May14.csv"))

# Rename annotation column to match the metadata variable used throughout the script.
df$class_jbl <- df$group
df$group <- NULL

# Move first column to row names so cell IDs match the Seurat object.
rownames(df) <- df[[1]]
df[[1]] <- NULL

# Add TAL subtype annotation to Seurat metadata.
XSO <- AddMetaData(XSO, metadata = df)

# Cells without TAL subtype annotation are labeled as "other".
XSO@meta.data$class_jbl[is.na(XSO@meta.data$class_jbl)] <- "other"

# Optional diagnostic plots.
DimPlot(XSO)
DimPlot(XSO, group.by = "class_jbl")


XSO@meta.data
# ============================================================
# Check region levels in metadata
# ============================================================

# Check class of region column
class(XSO@meta.data$region)

# See unique values
unique(XSO@meta.data$region)

# Count cells per region
table(XSO@meta.data$region, useNA = "ifany")

# ============================================================================
# Colors
# ============================================================================

# ============================================================
# Kidney region colors
# ============================================================

region_cols <- c(
  "cortex"        = "#4CAF50",
  "OSOM"          = "#00BFC4",
  "ISOM"          = "#3F51B5",
  "inner_medulla" = "#9C27B0",
  "fat"           = "#F06292"
)

# ============================================================================
# Signed corticomedullary distance and Xenium segmentation polygons
# ============================================================================

# ============================================================
# Signed corticomedullary distance
# ============================================================
# Distance convention:
#
# Negative:
# - cortex
# - OSOM
# - ISOM
#
# Zero:
# - manually selected ISOM-inner medulla junction
#
# Positive:
# - inner_medulla
#
# Excluded:
# - fat
# ============================================================

x_center <- 3320.59
y_center <- 2731.66

md <- XSO@meta.data %>%
  rownames_to_column("cell_id")

stopifnot(
  all(c("x_centroid", "y_centroid", "region") %in% colnames(md))
)

md_sf <- md %>%
  filter(!is.na(x_centroid), !is.na(y_centroid))

XSO_sf <- st_as_sf(
  md_sf,
  coords = c("x_centroid", "y_centroid"),
  crs = sf::NA_crs_
)

center_sf <- st_sfc(
  st_point(c(x_center, y_center)),
  crs = st_crs(XSO_sf)
)

XSO_sf$dist_from_center <- as.numeric(
  st_distance(XSO_sf, center_sf)
)

XSO_sf <- XSO_sf %>%
  mutate(
    dist_cortex_to_im = case_when(
      region %in% c("cortex", "OSOM", "ISOM") ~ -dist_from_center,
      region %in% c("inner_medulla") ~ dist_from_center,
      region == "fat" ~ NA_real_,
      TRUE ~ NA_real_
    )
  )

# Store unsigned distance
XSO@meta.data$dist_from_center <- NA_real_

XSO@meta.data[
  XSO_sf$cell_id,
  "dist_from_center"
] <- XSO_sf$dist_from_center


# Store signed distance
XSO@meta.data$dist_cortex_to_im <- NA_real_

XSO@meta.data[
  XSO_sf$cell_id,
  "dist_cortex_to_im"
] <- XSO_sf$dist_cortex_to_im


# Optional old name for compatibility
XSO@meta.data$dist_from_center2 <- XSO@meta.data$dist_cortex_to_im


# ============================================================
# Signed distance bins
# ============================================================

bin_width_um <- 500

max_abs_dist <- ceiling(
  max(abs(XSO@meta.data$dist_cortex_to_im), na.rm = TRUE) / bin_width_um
) * bin_width_um

dist_breaks <- seq(
  -max_abs_dist,
  max_abs_dist,
  by = bin_width_um
)

XSO@meta.data$dist_bin_500um <- cut(
  XSO@meta.data$dist_cortex_to_im,
  breaks = dist_breaks,
  include.lowest = TRUE,
  right = FALSE
)

summary(XSO@meta.data$dist_cortex_to_im)

table(XSO@meta.data$dist_bin_500um, useNA = "ifany")


# ============================================================
# Extract Xenium segmentation polygons
# ============================================================

img <- XSO@images[["fov"]]
seg <- img@boundaries[["segmentation"]]
polygons_list <- seg@polygons


# ============================================================
# Helper: convert polygon element to sfg geometry
# ============================================================

element_to_sfg <- function(elem) {
  
  # Case 1: already a Polygon / Polygons from sp
  if (inherits(elem, "Polygons")) {
    sp_obj <- SpatialPolygons(list(elem))
    return(st_as_sfc(sp_obj)[[1]])
  }
  
  if (inherits(elem, "Polygon")) {
    sp_obj <- SpatialPolygons(
      list(
        Polygons(list(elem), ID = "1")
      )
    )
    return(st_as_sfc(sp_obj)[[1]])
  }
  
  # Case 2: matrix / data.frame of coordinates
  if (is.matrix(elem) || is.data.frame(elem)) {
    df <- as.data.frame(elem)
    df <- df[, 1:2]
    colnames(df) <- c("x", "y")
    
    if (!(df$x[1] == df$x[nrow(df)] && df$y[1] == df$y[nrow(df)])) {
      df <- rbind(df, df[1, ])
    }
    
    return(st_polygon(list(as.matrix(df))))
  }
  
  # Case 3: list of rings / polygon parts
  if (is.list(elem) && all(sapply(elem, function(x) is.matrix(x) || is.data.frame(x)))) {
    rings <- lapply(elem, function(x) {
      m <- as.matrix(as.data.frame(x)[, 1:2])
      
      if (!(m[1, 1] == m[nrow(m), 1] && m[1, 2] == m[nrow(m), 2])) {
        m <- rbind(m, m[1, , drop = FALSE])
      }
      
      m
    })
    
    if (length(rings) == 1) {
      return(st_polygon(list(rings[[1]])))
    } else {
      return(st_multipolygon(list(rings)))
    }
  }
  
  stop("Unknown polygon element type: ", class(elem)[1])
}


# ============================================================
# Build sf object from all Xenium segmentation polygons
# ============================================================

geoms <- lapply(polygons_list, element_to_sfg)

polys_sf <- st_sf(
  cell_id = names(polygons_list),
  geometry = st_sfc(geoms, crs = sf::NA_crs_)
)


# ============================================================
# Coordinate transformation helpers
# ============================================================

swap_xy <- function(sf_obj) {
  geom <- st_geometry(sf_obj)
  
  swapped <- lapply(geom, function(g) {
    coords <- st_coordinates(g)
    
    st_polygon(
      list(
        cbind(coords[, "Y"], coords[, "X"])
      )
    )
  })
  
  st_set_geometry(
    sf_obj,
    st_sfc(swapped, crs = st_crs(sf_obj))
  )
}

rot <- function(a) {
  matrix(
    c(cos(a), sin(a), -sin(a), cos(a)),
    2,
    2
  )
}


# ============================================================
# Join metadata to polygon sf object
# ============================================================

meta <- XSO@meta.data %>%
  rownames_to_column("cell_id")

polys_sf <- polys_sf %>%
  left_join(
    meta %>%
      select(
        cell_id,
        spatial,
        class_jbl,
        region,
        dist_from_center,
        dist_cortex_to_im,
        dist_from_center2,
        dist_bin_500um
      ),
    by = "cell_id"
  )


# ============================================================
# Optional gene expression values
# ============================================================

expr <- FetchData(
  XSO,
  vars = c("Cldn10", "Cldn16", "Kcnj10", "Casr")
) %>%
  rownames_to_column("cell_id")

poly_sf_matched <- polys_sf %>%
  left_join(expr, by = "cell_id")


# ============================================================
# Transform coordinates for plotting
# ============================================================

poly_sf_swapped <- swap_xy(poly_sf_matched)

poly_sf_rot <- poly_sf_swapped

st_geometry(poly_sf_rot) <- st_geometry(poly_sf_swapped) * rot(pi / 2)


# ============================================================
# Bottom signed distance scale objects
# ============================================================

# Keep the original x position.
# This is the 0 point of the scale.
x_center_t <- x_center

# Get only the bottom y from the polygon bounding box.
bbox <- st_bbox(poly_sf_rot)
y_bottom <- bbox["ymin"]

# Use the same x, but move the point to the bottom.
x_bottom_t <- x_center_t
y_bottom_t <- y_bottom

# Distance scale settings.
r_max <- 3000
n <- 500

# Continuous signed distance line:
# negative values to the left of zero,
# positive values to the right of zero.
line_df <- tibble(
  dist = seq(-r_max, r_max, length.out = n),
  x = x_bottom_t + dist,
  y = y_bottom_t
)

line_sf <- st_as_sf(
  line_df,
  coords = c("x", "y"),
  crs = sf::NA_crs_
)

# Zero point
bottom_sf <- st_as_sf(
  tibble(
    x = x_bottom_t,
    y = y_bottom_t
  ),
  coords = c("x", "y"),
  crs = sf::NA_crs_
)

# Tick marks / bin labels
distance_ticks <- tibble(
  dist = seq(-r_max, r_max, by = 500),
  x = x_bottom_t + dist,
  y = y_bottom_t,
  label = dist
)

# ============================================================================
# Fig. S12B: tissue map by anatomical region with the corticomedullary distance scale
# ============================================================================

# ============================================================
# Figure 1A. Kidney anatomical regions
# ============================================================

s1 <- ggplot() +
  
  # Tissue polygons
  geom_sf(
    data = poly_sf_rot,
    aes(fill = region),
    color = NA
  ) +
  
  # Region colors
  scale_fill_manual(
    values = region_cols,
    breaks = c(
      "cortex",
      "OSOM",
      "ISOM",
      "inner_medulla",
      "fat"
    ),
    labels = c(
      "cortex" = "Cortex",
      "OSOM" = "OSOM",
      "ISOM" = "ISOM",
      "inner_medulla" = "Inner Medulla",
      "fat" = "Fat"
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Region"
  ) +
  
  # Bottom signed distance scale
  geom_sf(
    data = line_sf,
    aes(color = dist),
    linewidth = 1.6
  ) +
  
  # Negative / zero / positive color scale
  scale_color_gradient2(
    low = "#2FA4A3",
    mid = "white",
    high = "#F2A51A",
    midpoint = 0,
    breaks = seq(-r_max, r_max, by = 1000),
    limits = c(-r_max, r_max),
    name = expression("Distance (" * mu * "m)")
  ) +
  
  # Red zero point
  geom_sf(
    data = bottom_sf,
    color = "red",
    size = 5
  ) +
  
  # Distance bin labels
  geom_text(
    data = distance_ticks,
    aes(
      x = x,
      y = y_bottom_t - 120,
      label = label
    ),
    size = 3,
    angle = 45,
    hjust = 1
  ) +
  
  coord_sf(clip = "off") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.margin = margin(10, 10, 45, 10)
  )

s1


ggsave(
  filename = here::here("Figure_1A_Regions_highres_600.png"),
  plot = s1,
  dpi = 600,
  width = 8,
  height = 6,
  units = "in",
  bg = "white"
)

# ============================================================================
# Prerequisite: distal annotation class.jbl2 (same code as Fig. 5A)
# ============================================================================

# ============================================================
# Add new distal annotation as class.jbl2
# ============================================================

df <- read.csv(here::here("region1_DISTAL3_May14.csv"),check.names = FALSE)

# Check columns
colnames(df)
head(df)

# Rename annotation column to a new metadata variable.
# This keeps the original class_jbl intact.
df$class.jbl2 <- df$group
df$group <- NULL

# Move first column to row names so cell IDs match the Seurat object.
rownames(df) <- df[[1]]
df[[1]] <- NULL

# Keep only the new annotation column before adding to metadata.
df <- df[, "class.jbl2", drop = FALSE]

# Add new distal subtype annotation to Seurat metadata.
XSO <- AddMetaData(
  object = XSO,
  metadata = df
)

# Cells without distal subtype annotation are labeled as "other".
XSO@meta.data$class.jbl2[is.na(XSO@meta.data$class.jbl2)] <- "other"

# ============================================================
# Recode DOUBLET as other
# ============================================================

# Optional: keep the original imported annotation before recoding
XSO@meta.data$class.jbl2_original <- XSO@meta.data$class.jbl2

# Convert to character before recoding
XSO@meta.data$class.jbl2 <- as.character(XSO@meta.data$class.jbl2)

# Recode DOUBLET as other
XSO@meta.data$class.jbl2[
  XSO@meta.data$class.jbl2 == "DOUBLET"
] <- "other"

# ============================================================
# Set factor order for plotting
# ============================================================

XSO@meta.data$class.jbl2 <- factor(
  XSO@meta.data$class.jbl2,
  levels = c(
    "DCT1",
    "DCT2",
    "CNT1",
    "CNTt",
    "CNT2",
    "PC-C",
    "PC-M",
    "ICA",
    "ICB",
    "URO",
    "other"
  )
)

# ============================================================
# Check new annotation
# ============================================================

table(XSO@meta.data$class.jbl2, useNA = "ifany")

levels(XSO@meta.data$class.jbl2)


table(XSO@meta.data$class.jbl2_original, useNA = "ifany")
table(XSO@meta.data$class.jbl2, useNA = "ifany")

# ============================================================================
# Fig. S12A: UMAP of annotated distal populations
# ============================================================================

X1<-DimPlot(XSO, reduction = "umap", label = FALSE, label.size = 4, group.by = "class.jbl2", cols = celltype_cols2,) +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))


X1

ggsave(
  filename = here("SuppFigure_umap_spatial.png"),
  plot = X1,
  dpi = 600
)

# ============================================================================
# Fig. S12C: dot plot of key markers
# ============================================================================

X2<-DotPlot(XSO,
features = c("Slc12a3",
             "Egf", "Umod", "Trpm7",  #DCT1
             "Calb1",  "Scnn1g",   #DCT2, CNT1
              "Slc8a1", "Vdr", "Pth1r", "Kl", "Trpv6", #DCT2, CNT1
              "Trpv5", #DCT2, CNT1 "CNTt
             "Aqp2",
             "Cav1",  "Tbck", "Atp2b2", #CNTt
            "Col26a1", #CNT2 PC-C
            "Aqp3", "Aqp4",  "Slco4a1",
             "Slc4a1", "Slc26a4", "Upk1b"),
dot.scale = 8,
dot.min = 0,
scale.max = 100,
scale.min = 0,
col.min = -2.5,
col.max = 2.5,
group.by = "class.jbl2",
 cols = c("#E6E6E6", "darkblue")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip() +
  labs(x = "Gene Features", y = "Clusters", title = "seurat clusters by spatial markers") 

X2


ggsave(
  filename = here("SuppFigure_umap_dotplot_spatial.png"),
  plot = X1,
  dpi = 600
)

# ============================================================================
# Fig. S12D: UMAP by anatomical region
# ============================================================================

X1<-DimPlot(XSO, reduction = "umap", label = FALSE, label.size = 4, group.by = "class.jbl2", cols = celltype_cols2, split.by = "region", pt.size = 1.5) +  
  theme(plot.title = element_text(hjust = 0.5)) +
  ggtitle(paste0("Seurat_Cluster Annotation for Xenium"))

X1

ggsave(
  filename = here("SuppFigure_umap_spatial.png"),
  plot = X1,
  dpi = 600
)
