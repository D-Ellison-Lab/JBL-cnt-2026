# Figure 5A-C. Mouse Xenium spatial maps and heterotypic neighborhoods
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
library(tidyr)
library(dbscan)
library(svglite)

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
# Prerequisite: distal annotation class.jbl2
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
# Prerequisite: join metadata to the polygons
# ============================================================================

# ============================================================
# Join metadata to polygon sf object
# ============================================================

meta <- XSO@meta.data %>%
  rownames_to_column("cell_id")

polys_sf <- polys_sf %>%
  select(cell_id, geometry) %>%
  left_join(
    meta %>%
      select(
        cell_id,
        spatial,
        class_jbl,
        class.jbl2,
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

# ============================================================================
# Fig. 5A: spatial map of sample 1
# ============================================================================

celltype_cols2 <- c(
  "DCT1"  = "#5FAE8B",  # muted teal-green
  "DCT2"  = "#C85C43",  # brick red

  "CNT1"  = "#56B4E9",  # bright sky blue
  "CNTt"  = "#E4007C",  #"#7A3E9D",   #"#6A0DAD",  # vivid purple
  "CNT2"  = "#2962FF",  # bright cyan-blue

  "PC-C"  = "#3A6380",  # dark navy
  "PC-M"  = "#3A6380",  # deep purple

  "ICA"   = "#B565A7",   #"#F4A261",  # muted salmon/orange
  "ICB"   = "#B8AA68",  # muted khaki-gold

  "URO"   = "#8E7DBE",  # soft lavender
  "other" = "#D9D9D9"
)


# ============================================================
# Figure 1B. Distal cell type spatial map using class.jbl2
# ============================================================

f1 <- ggplot() +
  geom_sf(
    data = poly_sf_rot,
    aes(fill = class.jbl2),
    color = NA
  ) +
  scale_fill_manual(
    values = celltype_cols2,
    breaks = c(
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
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +
  geom_sf(
    data = line_sf,
    aes(color = dist),
    linewidth = 1.6
  ) +
  scale_color_gradient2(
    low = "#2FA4A3",
    mid = "white",
    high = "#F2A51A",
    midpoint = 0,
    breaks = seq(-r_max, r_max, by = 1000),
    limits = c(-r_max, r_max),
    name = expression("Distance (" * mu * "m)")
  ) +
  geom_sf(
    data = bottom_sf,
    color = "red",
    size = 5
  ) +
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
  guides(
    fill = guide_legend(order = 1),
    color = guide_colorbar(order = 2)
  ) +
  coord_sf(clip = "off") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.margin = margin(10, 10, 45, 10)
  )

f1


ggsave(
  filename = here::here("Figure_1B_CellTypes_3CNT.png"),
  plot = f1,
  dpi = 600,
  width = 8,
  height = 6
)


#ggsave(filename = here::here("Figure_1B_CellTypes_3CNT_1200.png"), plot = f1, dpi = 1200, width = 8, height = 6, units = "in", bg = "white")

# ============================================================================
# Fig. 5A: outline of the cortical region enlarged in 5B
# ============================================================================

# ============================================================
# Load rectangle exported from Xenium Explorer
# ============================================================

selection_df <- read_csv(
  here("Vecinos_coordenates_paper_8.31.26.csv"),
  skip = 2,
  show_col_types = FALSE
) %>%
  as.data.frame()

selection_df


# ============================================================
# Convert Xenium selection coordinates to polygon
# ============================================================

selection_mat <- as.matrix(selection_df[, c("X", "Y")])

# Ensure polygon is closed
if (!all(selection_mat[1, ] == selection_mat[nrow(selection_mat), ])) {
  selection_mat <- rbind(selection_mat, selection_mat[1, ])
}

selection_sf <- st_sf(
  Selection = unique(selection_df$Selection),
  geometry = st_sfc(
    st_polygon(list(selection_mat)),
    crs = sf::NA_crs_
  )
)

selection_sf


# ============================================================
# Transform selection polygon to match poly_sf_rot
# ============================================================

selection_sf_swapped <- swap_xy(selection_sf)

selection_sf_rot <- selection_sf_swapped
st_geometry(selection_sf_rot) <- st_geometry(selection_sf_swapped) * rot(pi / 2)


# ============================================================
# Identify cells inside the Xenium selection
# ============================================================

xso_centroids <- XSO@meta.data %>%
  rownames_to_column("cell_id") %>%
  filter(!is.na(x_centroid), !is.na(y_centroid))

xso_centroids_sf <- st_as_sf(
  xso_centroids,
  coords = c("x_centroid", "y_centroid"),
  crs = sf::NA_crs_
)

inside_selection <- st_within(
  xso_centroids_sf,
  selection_sf,
  sparse = FALSE
)[, 1]

selected_cell_ids <- xso_centroids_sf$cell_id[inside_selection]

length(selected_cell_ids)


# ============================================================
# Distal cell type map + highlighted rectangle
# ============================================================
f_distal_box <- ggplot() +
  
  geom_sf(
    data = poly_sf_rot,
    aes(fill = class.jbl2),
    color = NA
  ) +
  
  scale_fill_manual(
    values = celltype_cols2,
    breaks = c(
      "DCT1", "DCT2", "CNT1", "CNTt", "CNT2",
      "PC-C", "PC-M", "ICA", "ICB", "URO", "other"
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +
  
  geom_sf(
    data = line_sf,
    aes(color = dist),
    linewidth = 1.6
  ) +
  
  scale_color_gradient2(
    low = "#2FA4A3",
    mid = "white",
    high = "#F2A51A",
    midpoint = 0,
    breaks = seq(-r_max, r_max, by = 1000),
    limits = c(-r_max, r_max),
    name = expression("Distance (" * mu * "m)")
  ) +
  
  geom_sf(
    data = bottom_sf,
    color = "red",
    size = 5
  ) +
  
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
  
  # Rectangle outline only
  geom_sf(
    data = selection_sf_rot,
    fill = NA,
    color = "black",
    linewidth = 1.0
  ) +
  
  guides(
    fill = guide_legend(order = 1),
    color = guide_colorbar(order = 2)
  ) +
  
  coord_sf(clip = "off") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.margin = margin(10, 10, 45, 10)
  )

f_distal_box


ggsave(
  filename = here::here("Figure_1B_CellTypes_3CNT_box.png"),
  plot = f_distal_box,
  dpi = 600,
  width = 8,
  height = 6
)

# ============================================================================
# Fig. 5B (right): regional zoom with intercalated cells
# ============================================================================

# ============================================================
# Figure 1C. Single distal regional zoom from selected rectangle
# ============================================================
# Required objects already created:
# - poly_sf_rot
# - selection_sf_rot
# - celltype_cols2
# ============================================================

# Identify polygons intersecting the selected rectangle
in_zoom <- st_intersects(
  poly_sf_rot,
  selection_sf_rot,
  sparse = FALSE
)[, 1]

poly_sf_rot_zoom <- poly_sf_rot[in_zoom, ]

nrow(poly_sf_rot_zoom)


# ============================================================
# Bounding box for zoom panel
# ============================================================

zoom_bbox <- st_bbox(selection_sf_rot)

pad_x <- 20
pad_y <- 20


# ============================================================
# Figure 1C. Distal regional zoom
# ============================================================

# ============================================================
# Figure 1C. Distal regional zoom
# ============================================================

zoom_bbox <- st_bbox(selection_sf_rot)

fig1C_zoom <- ggplot() +

  geom_sf(
    data = poly_sf_rot_zoom,
    aes(fill = class.jbl2),
    color = NA
  ) +

  scale_fill_manual(
    values = celltype_cols2,
    breaks = c(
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
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Blue outline of selected region
  geom_sf(
    data = selection_sf_rot,
    fill = NA,
    color = "#00AFAF",
    linewidth = 2.0
  ) +

  coord_sf(
    xlim = c(
      zoom_bbox["xmin"],
      zoom_bbox["xmax"]
    ),
    ylim = c(
      zoom_bbox["ymin"],
      zoom_bbox["ymax"]
    ),
    expand = FALSE
  ) +

  theme_void() +

  theme(
    legend.position = "right"
  )

fig1C_zoom


ggsave(
  filename = here::here("Figure_1C_distal_zoom.png"),
  plot = fig1C_zoom,
  dpi = 600,
  width = 6,
  height = 4,
  units = "in",
  bg = "white"
)

# ============================================================================
# Fig. 5B (left): regional zoom without intercalated cells
# ============================================================================

# ============================================================
# Recode ICA and ICB as "other" for plotting
# ============================================================

poly_sf_rot_zoom_noIC <- poly_sf_rot_zoom %>%
  mutate(
    class.jbl2_plot = as.character(class.jbl2),
    class.jbl2_plot = ifelse(
      class.jbl2_plot %in% c("ICA", "ICB"),
      "other",
      class.jbl2_plot
    )
  )


# ============================================================
# Figure 1C. Distal regional zoom without ICA / ICB
# ============================================================

fig1C_zoom_noIC <- ggplot() +

  geom_sf(
    data = poly_sf_rot_zoom_noIC,
    aes(fill = class.jbl2_plot),
    color = NA
  ) +

  scale_fill_manual(
    values = celltype_cols2,
    breaks = c(
      "DCT1",
      "DCT2",
      "CNT1",
      "CNTt",
      "CNT2",
      "PC-C",
      "PC-M",
      "URO",
      "other"
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Blue outline
  geom_sf(
    data = selection_sf_rot,
    fill = NA,
    color = "#00AFAF",
    linewidth = 2.0
  ) +

  coord_sf(
    xlim = c(
      zoom_bbox["xmin"],
      zoom_bbox["xmax"]
    ),
    ylim = c(
      zoom_bbox["ymin"],
      zoom_bbox["ymax"]
    ),
    expand = FALSE
  ) +

  theme_void() +

  theme(
    legend.position = "right"
  )

fig1C_zoom_noIC

ggsave(
  filename = here::here("Figure_1C_distal_zoom_noICA_ICB.png"),
  plot = fig1C_zoom_noIC,
  dpi = 600,
  width = 6,
  height = 4,
  units = "in",
  bg = "white"
)

# ============================================================================
# Setup: packages
# ============================================================================

options(future.globals.maxSize = 64 * 1024^3) # 55 GB
getOption("future.globals.maxSize") #59055800320


set.seed(12345)
here()

# ============================================================================
# Load both samples and harmonize cell-type labels
# ============================================================================

# ==========================================
# 1. CARGAR LAS DOS MUESTRAS
# ==========================================

SO_R7 <- qread(
  "region7_xenium_distance_spatial_JBL_DISTAL_october.13.2026.qs"
)

SO_R1 <- qread(
  "region1_xenium_distance_spatial_JBL_DISTAL_MAY14.2026.qs"
)

# ==========================================
# 2. REVISAR INFORMACIÓN GENERAL
# ==========================================

cat("\n========== REGION 7 ==========\n")

print(dim(SO_R7))
print(Assays(SO_R7))
print(DefaultAssay(SO_R7))
print(colnames(SO_R7@meta.data))
print(head(SO_R7@meta.data, 3))

cat("\n========== REGION 1 ==========\n")

print(dim(SO_R1))
print(Assays(SO_R1))
print(DefaultAssay(SO_R1))
print(colnames(SO_R1@meta.data))
print(head(SO_R1@meta.data, 3))

# ==========================================
# 3. COMPARAR GENES
# ==========================================

cat("\nGenes compartidos:\n")
print(length(intersect(rownames(SO_R7), rownames(SO_R1))))

cat("\nGenes exclusivos Region 7:\n")
print(length(setdiff(rownames(SO_R7), rownames(SO_R1))))

cat("\nGenes exclusivos Region 1:\n")
print(length(setdiff(rownames(SO_R1), rownames(SO_R7))))


DimPlot(SO_R1)
DimPlot(SO_R7)
DimPlot(SO_R1, group.by = "subclass.distal.l3", split.by = "region")
DimPlot(SO_R7, group.by = "subclass3.distal", split.by = "region")


# ============================================================
# UNIFICAR ANOTACIONES CELULARES
# REGION 7 + REGION 1
# Nueva columna: subclass.CNT
# ============================================================

# -----------------------------
# REGION 7
# -----------------------------

SO_R7$subclass.CNT <- as.character(
  SO_R7$subclass3.distal
)

SO_R7$subclass.CNT[
  SO_R7$subclass.CNT == "CD"
] <- "PC-CD"


# -----------------------------
# REGION 1
# -----------------------------

SO_R1$subclass.CNT <- as.character(
  SO_R1$subclass.distal.l3
)

SO_R1$subclass.CNT[
  SO_R1$subclass.CNT %in% c("PC-C", "PC-M")
] <- "PC-CD"


# -----------------------------
# ORDEN COMÚN DE CELL TYPES
# -----------------------------

celltype_order <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD",
  "URO",
  "ICA",
  "ICB",
  "Doublet"
)

# Uniformar mayúsculas de Doublet
SO_R7$subclass.CNT[
  toupper(SO_R7$subclass.CNT) == "DOUBLET"
] <- "Doublet"

SO_R1$subclass.CNT[
  toupper(SO_R1$subclass.CNT) == "DOUBLET"
] <- "Doublet"

# Comprobar que no haya etiquetas inesperadas
stopifnot(
  all(na.omit(SO_R7$subclass.CNT) %in% celltype_order),
  all(na.omit(SO_R1$subclass.CNT) %in% celltype_order)
)

# Convertir a factores con el mismo orden
SO_R7$subclass.CNT <- factor(
  SO_R7$subclass.CNT,
  levels = celltype_order
)

SO_R1$subclass.CNT <- factor(
  SO_R1$subclass.CNT,
  levels = celltype_order
)

# -----------------------------
# IDENTIFICADOR DE MUESTRA
# -----------------------------

SO_R7$sample_id <- "Region7"
SO_R1$sample_id <- "Region1"

# -----------------------------
# VERIFICAR RESULTADO
# -----------------------------

cat("\n===== REGION 7 =====\n")
print(table(SO_R7$subclass.CNT, useNA = "ifany"))

cat("\n===== REGION 1 =====\n")
print(table(SO_R1$subclass.CNT, useNA = "ifany"))


DimPlot(SO_R1, group.by = "subclass.CNT", split.by = "region")
DimPlot(SO_R7, group.by = "subclass.CNT", split.by = "region")

# ============================================================================
# Fig. 5C (part 1): heterotypic neighbors within 20 um, cortical DCT2, CNT1, CNTT, CNT2, PC-CD
# ============================================================================

# ============================================================
# 1. PARAMETERS
# ============================================================

cell_types <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

radius_um <- 20

# ============================================================
# 2. EXTRACT SPATIAL DATA
# ============================================================

get_spatial_cells <- function(obj, sample_name) {

  df <- obj[[]]

  df$cell_id <- rownames(df)
  df$celltype <- as.character(df$subclass.CNT)

  df <- df %>%
    filter(
      region == "cortex",
      celltype %in% cell_types,
      is.finite(x_centroid),
      is.finite(y_centroid)
    ) %>%
    mutate(sample_id = sample_name)

  if (nrow(df) < 2) {
    stop(paste("Too few cells in", sample_name))
  }

  df
}

spatial_R1 <- get_spatial_cells(SO_R1, "Region1")
spatial_R7 <- get_spatial_cells(SO_R7, "Region7")

print(table(spatial_R1$celltype))
print(table(spatial_R7$celltype))

# ============================================================
# 3. COMPUTE HETEROTYPIC NEIGHBOR MATRIX
# ============================================================

calculate_neighbors <- function(df, radius_um) {

  coords <- as.matrix(
    df[, c("x_centroid", "y_centroid")]
  )

  # Find cells within the spatial radius
  nn <- dbscan::frNN(
    coords,
    eps = radius_um,
    sort = FALSE
  )

  counts <- matrix(
    0,
    nrow = length(cell_types),
    ncol = length(cell_types),
    dimnames = list(cell_types, cell_types)
  )

  source_types <- df$celltype

  for (i in seq_len(nrow(df))) {

    neighbors <- nn$id[[i]]

    # Exclude self
    neighbors <- neighbors[neighbors != i]

    if (length(neighbors) == 0) next

    source <- source_types[i]
    neighbor_types <- source_types[neighbors]

    # Count only heterotypic relationships
    neighbor_types <- neighbor_types[
      neighbor_types != source
    ]

    if (length(neighbor_types) == 0) next

    tab <- table(
      factor(neighbor_types, levels = cell_types)
    )

    counts[source, ] <- counts[source, ] +
      as.numeric(tab)
  }

  # Row-normalize: fraction of heterotypic neighbors
  fractions <- counts

  totals <- rowSums(counts)

  for (i in seq_along(cell_types)) {

    if (totals[i] > 0) {
      fractions[i, ] <- counts[i, ] / totals[i]
    } else {
      fractions[i, ] <- NA_real_
    }
  }

  diag(fractions) <- NA_real_

  list(
    counts = counts,
    fractions = fractions,
    totals = totals
  )
}

# ============================================================
# 4. CALCULATE EACH BIOLOGICAL REPLICATE
# ============================================================

neighbors_R1 <- calculate_neighbors(
  spatial_R1,
  radius_um
)

neighbors_R7 <- calculate_neighbors(
  spatial_R7,
  radius_um
)

# ============================================================
# 5. EQUAL-WEIGHT COMBINED MATRIX
# ============================================================

matrix_R1 <- neighbors_R1$fractions
matrix_R7 <- neighbors_R7$fractions

# Only average entries estimable in both replicates
matrix_combined <- (matrix_R1 + matrix_R7) / 2

diag(matrix_combined) <- NA_real_

cat("\n===== REGION 1 =====\n")
print(round(matrix_R1 * 100, 1))

cat("\n===== REGION 7 =====\n")
print(round(matrix_R7 * 100, 1))

cat("\n===== COMBINED =====\n")
print(round(matrix_combined * 100, 1))

cat("\n===== ELIGIBLE HETEROTYPIC CONNECTIONS =====\n")
print(data.frame(
  CellType = cell_types,
  Region1 = neighbors_R1$totals,
  Region7 = neighbors_R7$totals
))


# ============================================================
# VERIFY CORTEX-ONLY SPATIAL ANALYSIS
# ============================================================

spatial_R1 <- get_spatial_cells(SO_R1, "Region1")
spatial_R7 <- get_spatial_cells(SO_R7, "Region7")

# Confirm all selected cells are cortical
stopifnot(
  all(spatial_R1$region == "cortex"),
  all(spatial_R7$region == "cortex")
)

# Number of cells by sample
cat("\n===== REGION 1 =====\n")
print(table(spatial_R1$region, spatial_R1$celltype))

cat("\n===== REGION 7 =====\n")
print(table(spatial_R7$region, spatial_R7$celltype))

# ============================================================================
# Fig. 5C (part 2): neighbor heatmaps; the combined heatmap is Fig. 5C (per-sample heatmaps are Fig. S14A)
# ============================================================================

# ============================================================
# SPATIAL NEIGHBOR HEATMAPS
# Region1, Region7 and Combined Biological Replicates
#
# X axis: DCT2 -> CNT1 -> CNTt -> CNT2 -> PC-CD
# Y axis: DCT2 (bottom) -> PC-CD (top)
#
# Export: SVG vectorial
# ============================================================


# ============================================================
# 1. CELL TYPE ORDER
# ============================================================

cell_types <- c(
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD"
)

# ============================================================
# 2. HEATMAP FUNCTION
# ============================================================

plot_neighbor_matrix <- function(mat, title) {

  # Verify that all cell types exist in the matrix
  stopifnot(
    all(cell_types %in% rownames(mat)),
    all(cell_types %in% colnames(mat))
  )

  # Reorder matrix rows and columns
  mat <- mat[
    cell_types,
    cell_types,
    drop = FALSE
  ]

  # Convert matrix to long format
  df <- as.data.frame(as.table(mat))

  colnames(df) <- c(
    "Source",
    "Neighbor",
    "Fraction"
  )

  # X axis: LEFT TO RIGHT
  df$Neighbor <- factor(
    df$Neighbor,
    levels = cell_types
  )

  # Y axis: BOTTOM TO TOP
  # DCT2 will appear at the bottom
  df$Source <- factor(
    df$Source,
    levels = cell_types
  )

  # Percentage labels
  df$Label <- ifelse(
    is.na(df$Fraction),
    "",
    paste0(round(df$Fraction * 100), "%")
  )

  # Build heatmap
  p <- ggplot(
    df,
    aes(
      x = Neighbor,
      y = Source,
      fill = Fraction
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 1
    ) +

    geom_text(
      aes(label = Label),
      size = 4,
      color = "black",
      na.rm = TRUE
    ) +

    scale_fill_gradient(
      low = "#FFFDF5",
      high = "#D88A00",
      limits = c(0, 1),
      na.value = "white",
      name = "Fraction of\nheterotypic\nneighbors"
    ) +

    scale_x_discrete(
      limits = cell_types,
      drop = FALSE
    ) +

    scale_y_discrete(
      limits = cell_types,
      drop = FALSE
    ) +

    coord_fixed() +

    labs(
      title = title,
      x = "Neighbor cell type",
      y = "Source cell type"
    ) +

    theme_minimal(base_size = 12) +

    theme(
      panel.grid = element_blank(),

      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 11,
        color = "black"
      ),

      axis.text.y = element_text(
        size = 11,
        color = "black"
      ),

      axis.title = element_text(
        size = 12,
        color = "black"
      ),

      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 13
      ),

      legend.title = element_text(
        size = 10
      ),

      legend.text = element_text(
        size = 10
      )
    )

  return(p)
}

# ============================================================
# 3. GENERATE ALL THREE HEATMAPS
# ============================================================

p_neighbors_R1 <- plot_neighbor_matrix(
  matrix_R1,
  "Region 1 - Spatial adjacency"
)

p_neighbors_R7 <- plot_neighbor_matrix(
  matrix_R7,
  "Region 7 - Spatial adjacency"
)

p_neighbors_combined <- plot_neighbor_matrix(
  matrix_combined,
  "Combined biological replicates - Spatial adjacency"
)

# ============================================================
# 4. DISPLAY
# ============================================================

print(p_neighbors_R1)

print(p_neighbors_R7)

print(p_neighbors_combined)

# ============================================================
# 5. VERIFY CNT2 ROW
# ============================================================

cat("\n===== CNT2 row - Region1 =====\n")

print(
  round(matrix_R1["CNT2", cell_types] * 100, 1)
)

cat("\n===== CNT2 row - Region7 =====\n")

print(
  round(matrix_R7["CNT2", cell_types] * 100, 1)
)

cat("\n===== CNT2 row - Combined =====\n")

print(
  round(matrix_combined["CNT2", cell_types] * 100, 1)
)

# ============================================================
# 6. EXPORT ALL THREE HEATMAPS AS SVG
# ============================================================

# Install svglite if needed

plots <- list(
  Region1 = p_neighbors_R1,
  Region7 = p_neighbors_R7,
  Combined = p_neighbors_combined
)

for (nm in names(plots)) {

  ggsave(
    filename = paste0(nm, "_Spatial_Adjacency.svg"),
    plot = plots[[nm]],
    device = svglite::svglite,
    width = 4,
    height = 3,
    units = "in",
    bg = "white"
  )

}

# ============================================================
# 7. CONFIRM OUTPUT LOCATION
# ============================================================

cat("\n========================================\n")
cat("ALL SVG FILES EXPORTED SUCCESSFULLY\n")
cat("========================================\n")

cat("Output directory:\n")
cat(getwd(), "\n")

cat("\nFiles:\n")
cat("Region1_Spatial_Adjacency.svg\n")
cat("Region7_Spatial_Adjacency.svg\n")
cat("Combined_Spatial_Adjacency.svg\n")
