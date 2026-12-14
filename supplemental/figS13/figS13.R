# Supplemental Figure 13. Regional distribution of distal tubule populations in Xenium sample 2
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
# Load sample 2 (Region 7) and its annotations
# ============================================================================

XSO <- qread(here("region7_xenium_annotated_distance.qs"))
  
df <- read.csv(here("region7_cluster_DISTAL3.csv"))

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


# Convertir a texto para evitar problemas si la columna es un factor.
XSO$class_jbl <- as.character(XSO$class_jbl)

# Cambiar la etiqueta CD a PC-CD.
XSO$class_jbl[XSO$class_jbl %in% "CD"] <- "PC-CD"

# Verificar las etiquetas y el número de células.
table(XSO$class_jbl, useNA = "ifany")

# Visualizar la anotación actualizada.
DimPlot(XSO, group.by = "class_jbl", label = TRUE)

# ============================================================================
# Fig. S13A: spatial map of sample 2 (its ggsave line is commented out in the source)
# ============================================================================

celltype_cols <- c(
  "DCT1"  = "#5FAE8B",  # muted teal-green
  "DCT2"  = "#C85C43",  # brick red

  "CNT1"  = "#56B4E9",  # bright sky blue
  "CNTt"  = "#E4007C",  #"#7A3E9D",   #"#6A0DAD",  # vivid purple
  "CNT2"  = "#2962FF",  # bright cyan-blue

  "PC-CD"  = "#3A6380",  # dark navy
  #"PC-M"  = "#3A6380",  # deep purple

  "ICA"   = "#B565A7",   #"#F4A261",  # muted salmon/orange
  "ICB"   = "#B8AA68",  # muted khaki-gold

  "URO"   = "#8E7DBE",  # soft lavender
  "other" = "#D9D9D9",
  "Doublet" = "#D9D9D9"
)


f1 <- ImageDimPlot(
  object = XSO,
  group.by = "class_jbl",
  cols = celltype_cols,
  dark.background = FALSE,
  border.color = NA,
  boundaries = "segmentation"
) + 
  coord_flip() +
  scale_x_reverse() +
  ggtitle("") +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)
  )

#f1

head(XSO@meta.data)

# ============================================================================
# Helper functions: polygons
# ============================================================================

img <- XSO@images[["fov"]]
seg <- img@boundaries[["segmentation"]]
polygons_list <- seg@polygons

# Convert one polygon element to sfg
element_to_sfg <- function(elem) {

  # Case 1: already a Polygon / Polygons from sp
  if (inherits(elem, "Polygons")) {
    sp_obj <- SpatialPolygons(list(elem))
    return(st_as_sfc(sp_obj)[[1]])
  }

  if (inherits(elem, "Polygon")) {
    sp_obj <- SpatialPolygons(list(Polygons(list(elem), ID = "1")))
    return(st_as_sfc(sp_obj)[[1]])
  }

  # Case 2: matrix / data.frame of coords
  if (is.matrix(elem) || is.data.frame(elem)) {
    df <- as.data.frame(elem)
    df <- df[, 1:2]
    colnames(df) <- c("x", "y")

    if (!(df$x[1] == df$x[nrow(df)] && df$y[1] == df$y[nrow(df)])) {
      df <- rbind(df, df[1, ])
    }

    return(st_polygon(list(as.matrix(df))))
  }

  # Case 3: list of rings / parts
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

# Build geometries first, then one sf object
geoms <- lapply(polygons_list, element_to_sfg)

polys_sf <- st_sf(
  cell_id = names(polygons_list),
  geometry = st_sfc(geoms, crs = sf::NA_crs_)
)

# ============================================================================
# Helper functions: swap coordinates
# ============================================================================

swap_xy <- function(sf_obj) {
  geom <- st_geometry(sf_obj)
  swapped <- lapply(geom, function(g) {
    coords <- st_coordinates(g)
    # rebuild geometry with swapped columns (Y becomes X, X becomes Y)
    st_polygon(list(cbind(coords[, "Y"], coords[, "X"])))
  })
  st_set_geometry(sf_obj, st_sfc(swapped, crs = st_crs(sf_obj)))
}

rot <- function(a) matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2, 2)

# ============================================================================
# Helper functions: rotation
# ============================================================================

# Your rotation matrix
rot <- function(a) {
  matrix(c(cos(a), sin(a),
           -sin(a), cos(a)), 2, 2)
}

rotate_sf <- function(sf_obj, angle_deg) {

  # convert degrees to radians
  angle <- angle_deg * pi / 180

  # center of the entire image
  bb <- st_bbox(sf_obj)
  center <- c(
    (bb["xmin"] + bb["xmax"]) / 2,
    (bb["ymin"] + bb["ymax"]) / 2
  )

  # rotate all geometries together
  geom <- st_geometry(sf_obj)
  geom <- (geom - center) * rot(angle) + center

  st_geometry(sf_obj) <- geom
  sf_obj
}

# ============================================================================
# Helper functions: expression and plotting
# ============================================================================

meta <- XSO@meta.data
meta$cell_id <- rownames(meta)

polys_sf <- left_join(
  polys_sf,
  meta %>% select(cell_id, subclass, class_jbl, region),
  by = "cell_id"
)

expr <- FetchData(
  XSO,
  vars = c("Nphs2", "Flt1", "Piezo2", "Vegfa", "Kdr")
)

# head(expr)

expr <- expr %>%
  rownames_to_column("cell_id")

poly_sf_matched <- polys_sf %>%
  left_join(expr, by = "cell_id")

#-----------------------------------------------------------
# Plot polygons colored by spatial cluster
#-----------------------------------------------------------\

poly_sf_swapped <- swap_xy(poly_sf_matched)

poly_sf_rot <- poly_sf_swapped
st_geometry(poly_sf_rot) <- st_geometry(poly_sf_swapped)

poly_sf_rot <- rotate_sf(poly_sf_swapped, 137)

f1 <- ggplot() +
  geom_sf(
    data = poly_sf_rot,
    aes(fill = class_jbl),
    color = NA   # 👈 removes borders
  ) +
  scale_fill_manual(
    values = celltype_cols,
    na.value = "grey",
    name = "TAL celltype"   # ← legend title
  ) +
  theme_void()

f1

#ggsave(
#  filename = here::here("figure1A.png"),
#  plot = f1,
#  width = 10,
#  height = 5,
#  dpi = 600,
#  bg = "white"
#)

# ============================================================================
# Fig. S13D: tissue map by anatomical region
# ============================================================================

# ============================================================
# CHECK ALL REGION NAMES IN XXSO
# ============================================================

# Unique region names
unique(XSO@meta.data$region)

# Number of cells per region
table(XSO@meta.data$region, useNA = "ifany")

# Check for missing annotations
sum(is.na(XSO@meta.data$region))


# ============================================================
# SUPPLEMENTAL FIGURE 11B
# XENIUM ANATOMICAL REGIONS
# Object: XSO
# Rotation: 137 degrees
# ============================================================


# ============================================================
# 1. RENAME REGIONS IN XSO METADATA
# ============================================================

# Preserve original annotations if not already saved
if (!"region_original" %in% colnames(XSO@meta.data)) {
  XSO@meta.data$region_original <- as.character(
    XSO@meta.data$region
  )
}

# Use original labels to avoid recoding twice
XSO@meta.data$region <- dplyr::recode(
  XSO@meta.data$region_original,
  "cortex" = "cortex",
  "outer_medulla" = "OSOM",
  "inner_medulla" = "ISOM",
  "papilla" = "inner_medulla",
  .default = XSO@meta.data$region_original
)

# Verify
table(XSO@meta.data$region, useNA = "ifany")

# ============================================================
# 2. REGION COLORS
# ============================================================

region_cols <- c(
  "cortex"        = "#4CAF50",
  "OSOM"          = "#00BFC4",
  "ISOM"          = "#3F51B5",
  "inner_medulla" = "#9C27B0"
)

region_labels <- c(
  "cortex"        = "Cortex",
  "OSOM"          = "OSOM",
  "ISOM"          = "ISOM",
  "inner_medulla" = "Inner Medulla"
)

# ============================================================
# 3. EXTRACT XENIUM SEGMENTATION POLYGONS
# ============================================================

img_regions <- XSO@images[["fov"]]

seg_regions <- img_regions@boundaries[["segmentation"]]

polygons_list_regions <- seg_regions@polygons

# ============================================================
# 4. HELPER: CONVERT POLYGONS TO SF
# ============================================================

element_to_sfg_regions <- function(elem) {

  if (inherits(elem, "Polygons")) {

    sp_obj <- sp::SpatialPolygons(list(elem))
    return(sf::st_as_sfc(sp_obj)[[1]])
  }

  if (inherits(elem, "Polygon")) {

    sp_obj <- sp::SpatialPolygons(
      list(sp::Polygons(list(elem), ID = "1"))
    )

    return(sf::st_as_sfc(sp_obj)[[1]])
  }

  if (is.matrix(elem) || is.data.frame(elem)) {

    df <- as.data.frame(elem)
    df <- df[, 1:2]
    colnames(df) <- c("x", "y")

    if (!(df$x[1] == df$x[nrow(df)] &&
          df$y[1] == df$y[nrow(df)])) {

      df <- rbind(df, df[1, ])
    }

    return(sf::st_polygon(list(as.matrix(df))))
  }

  if (
    is.list(elem) &&
    all(vapply(
      elem,
      function(x) is.matrix(x) || is.data.frame(x),
      logical(1)
    ))
  ) {

    rings <- lapply(elem, function(x) {

      m <- as.matrix(as.data.frame(x)[, 1:2])

      if (!(m[1, 1] == m[nrow(m), 1] &&
            m[1, 2] == m[nrow(m), 2])) {

        m <- rbind(m, m[1, , drop = FALSE])
      }

      m
    })

    if (length(rings) == 1) {

      return(sf::st_polygon(rings))

    } else {

      return(sf::st_multipolygon(
        lapply(rings, function(r) list(r))
      ))
    }
  }

  stop("Unknown polygon type: ", class(elem)[1])
}

# ============================================================
# 5. BUILD SF OBJECT
# ============================================================

geoms_regions <- lapply(
  polygons_list_regions,
  element_to_sfg_regions
)

polys_sf_regions <- sf::st_sf(
  cell_id = names(polygons_list_regions),
  geometry = sf::st_sfc(
    geoms_regions,
    crs = sf::NA_crs_
  )
)

# ============================================================
# 6. JOIN METADATA FROM XSO
# ============================================================

meta_regions <- XSO@meta.data %>%
  tibble::rownames_to_column("cell_id")

# New polygon object, so there are no duplicate region columns
polys_sf_regions <- polys_sf_regions %>%
  dplyr::left_join(
    meta_regions %>%
      dplyr::select(cell_id, region),
    by = "cell_id"
  )

# Verify
table(polys_sf_regions$region, useNA = "ifany")

sum(is.na(polys_sf_regions$region))

# ============================================================
# 7. COORDINATE TRANSFORMATION
# SWAP XY + ROTATE 137 DEGREES
# ============================================================

swap_xy_regions <- function(sf_obj) {

  geom <- sf::st_geometry(sf_obj)

  swapped <- lapply(geom, function(g) {

    coords <- sf::st_coordinates(g)

    sf::st_polygon(
      list(
        cbind(
          coords[, "Y"],
          coords[, "X"]
        )
      )
    )
  })

  sf::st_set_geometry(
    sf_obj,
    sf::st_sfc(
      swapped,
      crs = sf::st_crs(sf_obj)
    )
  )
}

rot_regions <- function(a) {

  matrix(
    c(
      cos(a), sin(a),
      -sin(a), cos(a)
    ),
    2,
    2
  )
}

# Rotate sf geometry around the image center
rotate_sf_regions <- function(sf_obj, angle_deg) {

  angle <- angle_deg * pi / 180

  bb <- sf::st_bbox(sf_obj)

  center <- c(
    (bb["xmin"] + bb["xmax"]) / 2,
    (bb["ymin"] + bb["ymax"]) / 2
  )

  geom <- sf::st_geometry(sf_obj)

  geom <- (geom - center) * rot_regions(angle) + center

  sf::st_geometry(sf_obj) <- geom

  return(sf_obj)
}

# Step 1: Swap coordinates
poly_sf_regions_swapped <- swap_xy_regions(
  polys_sf_regions
)

# Step 2: Rotate 137 degrees
poly_sf_regions_rot <- rotate_sf_regions(
  poly_sf_regions_swapped,
  137
)

# ============================================================
# 8. DISTANCE SCALE
# ============================================================

# Original reference coordinate
x_center_regions <- 2145.75

# Bottom of rotated tissue
bbox_regions <- sf::st_bbox(poly_sf_regions_rot)

y_bottom_regions <- as.numeric(
  bbox_regions["ymin"]
)

x_bottom_regions <- x_center_regions

# Distance settings
r_max_regions <- 3000
n_regions <- 500

# Gradient line
line_df_regions <- tibble::tibble(
  dist = seq(
    -r_max_regions,
    r_max_regions,
    length.out = n_regions
  ),
  x = x_bottom_regions +
    seq(
      -r_max_regions,
      r_max_regions,
      length.out = n_regions
    ),
  y = y_bottom_regions
)

line_sf_regions <- sf::st_as_sf(
  line_df_regions,
  coords = c("x", "y"),
  crs = sf::NA_crs_
)

# Zero point
bottom_sf_regions <- sf::st_as_sf(
  tibble::tibble(
    x = x_bottom_regions,
    y = y_bottom_regions
  ),
  coords = c("x", "y"),
  crs = sf::NA_crs_
)

# Distance tick labels
distance_ticks_regions <- tibble::tibble(
  dist = seq(
    -r_max_regions,
    r_max_regions,
    by = 500
  ),
  x = x_bottom_regions +
    seq(
      -r_max_regions,
      r_max_regions,
      by = 500
    ),
  y = y_bottom_regions,
  label = seq(
    -r_max_regions,
    r_max_regions,
    by = 500
  )
)

# ============================================================
# 9. PLOT ANATOMICAL REGIONS
# ============================================================

s1 <- ggplot() +

  # Tissue polygons
  geom_sf(
    data = poly_sf_regions_rot,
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
      "inner_medulla"
    ),
    labels = region_labels,
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Region"
  ) +

  # Signed distance gradient line
  geom_sf(
    data = line_sf_regions,
    aes(color = dist),
    linewidth = 1.6
  ) +

  scale_color_gradient2(
    low = "#2FA4A3",
    mid = "white",
    high = "#F2A51A",
    midpoint = 0,
    breaks = seq(
      -r_max_regions,
      r_max_regions,
      by = 1000
    ),
    limits = c(
      -r_max_regions,
      r_max_regions
    ),
    name = expression(
      "Distance (" * mu * "m)"
    )
  ) +

  # Zero point
  geom_sf(
    data = bottom_sf_regions,
    color = "red",
    size = 5
  ) +

  # Distance labels
  geom_text(
    data = distance_ticks_regions,
    aes(
      x = x,
      y = y_bottom_regions - 120,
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

# ============================================================
# 10. SAVE FIGURE
# ============================================================

ggsave(
  filename = "Supplemental_Figure_11B_Regions_137deg.png",
  plot = s1,
  width = 10,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Supplemental_Figure_11B_Regions_137deg.pdf",
  plot = s1,
  width = 10,
  height = 6,
  bg = "white"
)

# ============================================================================
# Fig. S13B (right): regional zoom with intercalated cells
# ============================================================================

# ============================================================
# FIGURE 6C - REGIONAL ZOOM WITH IC CELLS
# Sample: XSO
# Selection: Zoom_option1.csv
# Display orientation: upright / original
# Includes blue rectangle
# ============================================================


# ============================================================
# 0. CHECK CSV STRUCTURE
# ============================================================

zoom_path <- here::here("Zoom_option1.csv")
readLines(zoom_path, n = 10)

# ============================================================
# 1. READ XENIUM SELECTION CSV
# ============================================================

zoom_df <- read.csv(
  here::here("Zoom_option1.csv"),
  skip = 2,
  check.names = FALSE
)

# Verify
head(zoom_df)
colnames(zoom_df)

# ============================================================
# 2. EXTRACT ORIGINAL XENIUM COORDINATES
# ============================================================

xy <- as.matrix(
  zoom_df[, c("X", "Y")]
)

storage.mode(xy) <- "double"

xy <- xy[complete.cases(xy), , drop = FALSE]

# Close polygon if necessary
if (!isTRUE(all.equal(xy[1, ], xy[nrow(xy), ]))) {
  xy <- rbind(xy, xy[1, ])
}

# ============================================================
# 3. BUILD ORIGINAL SELECTION POLYGON
# ============================================================

selection_sf_original <- st_sf(
  id = 1,
  geometry = st_sfc(
    st_polygon(list(xy)),
    crs = st_crs(polys_sf_regions)
  )
)

# ============================================================
# 4. APPLY SAME TRANSFORMATION AS XSO
# (only to identify which rotated cells belong to the zoom)
# ============================================================

# Swap X and Y
selection_sf_swapped <- swap_xy_regions(
  selection_sf_original
)

# Use the center of the full sample
full_swapped <- swap_xy_regions(polys_sf_regions)

bb_full <- st_bbox(full_swapped)

center_full <- c(
  (bb_full["xmin"] + bb_full["xmax"]) / 2,
  (bb_full["ymin"] + bb_full["ymax"]) / 2
)

# Rotate selection to match rotated sample
angle <- 137 * pi / 180

selection_sf_rot <- selection_sf_swapped

st_geometry(selection_sf_rot) <-
  (st_geometry(selection_sf_swapped) - center_full) *
  rot_regions(angle) + center_full


# ============================================================
# CREATE ROTATED CELL TYPE POLYGONS
# Required for Figure 6C
# ============================================================

# Start from the rotated XSO polygons
poly_sf_celltypes_rot <- poly_sf_regions_rot

# Remove existing class_jbl columns, if present
poly_sf_celltypes_rot <- poly_sf_celltypes_rot %>%
  dplyr::select(
    -dplyr::any_of(
      c(
        "class_jbl",
        "class_jbl.x",
        "class_jbl.y"
      )
    )
  )

# Add cell type annotations from XSO
poly_sf_celltypes_rot$class_jbl <- as.character(
  XSO@meta.data[
    poly_sf_celltypes_rot$cell_id,
    "class_jbl"
  ]
)

# Replace missing annotations
poly_sf_celltypes_rot$class_jbl[
  is.na(poly_sf_celltypes_rot$class_jbl)
] <- "other"

# Verify
cat("\nCell types in rotated polygons:\n")

print(
  table(
    poly_sf_celltypes_rot$class_jbl,
    useNA = "ifany"
  )
)


# ============================================================
# 5. IDENTIFY CELLS IN SELECTED REGION
# using the rotated sample
# ============================================================

in_zoom <- lengths(
  st_intersects(
    poly_sf_celltypes_rot,
    selection_sf_rot
  )
) > 0

poly_sf_celltypes_zoom <- poly_sf_celltypes_rot[in_zoom, ]

cat(
  "Cells in zoom:",
  nrow(poly_sf_celltypes_zoom),
  "\n"
)

table(
  poly_sf_celltypes_zoom$class_jbl,
  useNA = "ifany"
)

# ============================================================
# 6. BUILD UPRIGHT / ORIGINAL GEOMETRY FOR SAME CELLS
# ============================================================

zoom_cell_ids <- poly_sf_celltypes_zoom$cell_id

poly_sf_zoom_upright_IC <- polys_sf_regions[
  polys_sf_regions$cell_id %in% zoom_cell_ids,
]

# Match class_jbl back by cell_id
poly_sf_zoom_upright_IC$class_jbl <-
  poly_sf_celltypes_zoom$class_jbl[
    match(
      poly_sf_zoom_upright_IC$cell_id,
      poly_sf_celltypes_zoom$cell_id
    )
  ]

# Replace missing labels if any
poly_sf_zoom_upright_IC$class_jbl[
  is.na(poly_sf_zoom_upright_IC$class_jbl)
] <- "other"

# Verify
table(
  poly_sf_zoom_upright_IC$class_jbl,
  useNA = "ifany"
)

# ============================================================
# 7. BOUNDING BOX IN ORIGINAL / UPRIGHT COORDINATES
# ============================================================

zoom_bbox_original <- st_bbox(selection_sf_original)

pad_x <- 15
pad_y <- 15

# ============================================================
# 8. FIGURE 6C - WITH IC CELLS
# ============================================================

fig6C_zoom <- ggplot() +

  # Cells in original/upright geometry
  geom_sf(
    data = poly_sf_zoom_upright_IC,
    aes(fill = class_jbl),
    color = NA
  ) +

  # Cell type colors
  scale_fill_manual(
    values = celltype_cols,
    breaks = c(
      "DCT1",
      "DCT2",
      "CNT1",
      "CNTt",
      "CNT2",
      "PC-CD",
      "ICA",
      "ICB",
      "URO",
      "other",
      "Doublet"
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Blue rectangle in original/upright orientation
  geom_sf(
    data = selection_sf_original,
    fill = NA,
    color = "#00AFAF",
    linewidth = 1.8
  ) +

  # Zoom limits
  coord_sf(
    xlim = c(
      zoom_bbox_original["xmin"] - pad_x,
      zoom_bbox_original["xmax"] + pad_x
    ),
    ylim = c(
      zoom_bbox_original["ymin"] - pad_y,
      zoom_bbox_original["ymax"] + pad_y
    ),
    expand = FALSE
  ) +

  theme_void() +

  theme(
    legend.position = "right",
    plot.margin = margin(5, 5, 5, 5)
  )

fig6C_zoom

# ============================================================
# 9. SAVE FIGURE
# ============================================================

ggsave(
  filename = here::here("Figure_6C_Zoom_option1_upright_IC.png"),
  plot = fig6C_zoom,
  width = 5,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = here::here("Figure_6C_Zoom_option1_upright_IC.pdf"),
  plot = fig6C_zoom,
  width = 5,
  height = 7,
  bg = "white"
)

# ============================================================
# 10. OPTIONAL: SHOW ZOOM LOCATION IN FULL ROTATED SAMPLE
# ============================================================

fig6C_location <- ggplot() +

  geom_sf(
    data = poly_sf_celltypes_rot,
    aes(fill = class_jbl),
    color = NA
  ) +

  scale_fill_manual(
    values = celltype_cols,
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  geom_sf(
    data = selection_sf_rot,
    fill = NA,
    color = "#00AFAF",
    linewidth = 1.5
  ) +

  theme_void() +

  theme(
    legend.position = "right"
  )

fig6C_location

# ============================================================================
# Fig. S13B (left): regional zoom without intercalated cells
# ============================================================================

# ============================================================
# FIGURE 6C II
# REGIONAL ZOOM WITHOUT IC CELLS
# Upright zoom - WITH blue rectangle
# Object: XSO
# ============================================================


# ============================================================
# 1. RECODE IC CELLS AS OTHER
# ============================================================

poly_sf_celltypes_zoom_noIC <- poly_sf_celltypes_zoom %>%
  mutate(
    class_jbl_plot = as.character(class_jbl),
    class_jbl_plot = ifelse(
      class_jbl_plot %in% c("ICA", "ICB"),
      "other",
      class_jbl_plot
    )
  )

# ============================================================
# 2. USE ORIGINAL (UPRIGHT) GEOMETRY FOR THE SAME CELLS
# ============================================================

zoom_cell_ids <- poly_sf_celltypes_zoom_noIC$cell_id

poly_sf_zoom_upright <- polys_sf_regions[
  polys_sf_regions$cell_id %in% zoom_cell_ids,
]

# Match plotting labels by cell_id
poly_sf_zoom_upright$class_jbl_plot <-
  poly_sf_celltypes_zoom_noIC$class_jbl_plot[
    match(
      poly_sf_zoom_upright$cell_id,
      poly_sf_celltypes_zoom_noIC$cell_id
    )
  ]

# ============================================================
# 3. ORIGINAL SELECTION RECTANGLE
# ============================================================

# This is the original rectangle read from Zoom_option1.csv
# and already converted to sf earlier:
# selection_sf_original

zoom_bbox_original <- st_bbox(selection_sf_original)

pad_x <- 15
pad_y <- 15

# ============================================================
# 4. FIGURE 6C II - NO IC CELLS
# ============================================================

fig6C_zoom_noIC <- ggplot() +

  # Cells
  geom_sf(
    data = poly_sf_zoom_upright,
    aes(fill = class_jbl_plot),
    color = NA
  ) +

  # Colors
  scale_fill_manual(
    values = celltype_cols,
    breaks = c(
      "DCT1",
      "DCT2",
      "CNT1",
      "CNTt",
      "CNT2",
      "PC-CD",
      "URO",
      "other",
      "Doublet"
    ),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Blue rectangle
  geom_sf(
    data = selection_sf_original,
    fill = NA,
    color = "#00AFAF",
    linewidth = 1.8
  ) +

  # Zoom limits
  coord_sf(
    xlim = c(
      zoom_bbox_original["xmin"] - pad_x,
      zoom_bbox_original["xmax"] + pad_x
    ),
    ylim = c(
      zoom_bbox_original["ymin"] - pad_y,
      zoom_bbox_original["ymax"] + pad_y
    ),
    expand = FALSE
  ) +

  theme_void() +

  theme(
    legend.position = "right",
    plot.margin = margin(5, 5, 5, 5)
  )

fig6C_zoom_noIC

# ============================================================
# 5. SAVE
# ============================================================

ggsave(
  filename = here::here("Figure_6C_II_Zoom_noIC_clean.png"),
  plot = fig6C_zoom_noIC,
  width = 5,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = here::here("Figure_6C_II_Zoom_noIC_clean.pdf"),
  plot = fig6C_zoom_noIC,
  width = 5,
  height = 7,
  bg = "white"
)

# ============================================================================
# Prerequisite: cell-type labels and UMAP (this UMAP is not in the final figure)
# ============================================================================

# ============================================================
# SUPPLEMENTAL FIGURE 11A
# XENIUM UMAP - DISTAL CELL TYPE ANNOTATION
#
# Object: XSO
# Annotation: class_jbl
# Full opacity and visible legend
# ============================================================


# ============================================================
# 1. CELL TYPE COLORS
# ============================================================

celltype_cols2 <- c(
  "DCT1"    = "#5FAE8B",
  "DCT2"    = "#C85C43",
  "CNT1"    = "#56B4E9",
  "CNTt"    = "#E4007C",
  "CNT2"    = "#2962FF",
  "PC-CD"   = "#3A6380",
  "ICA"     = "#B565A7",
  "ICB"     = "#B8AA68",
  "URO"     = "#8E7DBE",
  "other"   = "#D9D9D9",
  "Doublet" = "#D9D9D9"
)

# ============================================================
# 2. DEFINE CELL TYPE ORDER
# ============================================================

celltype_order <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD",
  "ICA",
  "ICB",
  "URO",
  "other",
  "Doublet"
)

# ============================================================
# 3. VERIFY METADATA AND UMAP
# ============================================================

stopifnot(
  "class_jbl" %in% colnames(XSO@meta.data),
  "region" %in% colnames(XSO@meta.data),
  "umap" %in% Reductions(XSO)
)

# ============================================================
# 4. PREPARE CELL TYPE ANNOTATIONS
# ============================================================

XSO$class_jbl <- as.character(XSO$class_jbl)

# Rename CD to PC-CD
XSO$class_jbl[
  XSO$class_jbl == "CD"
] <- "PC-CD"

# Replace missing annotations
XSO$class_jbl[
  is.na(XSO$class_jbl)
] <- "other"

# Verify whether any unexpected labels exist
extra_celltypes <- setdiff(
  unique(XSO$class_jbl),
  celltype_order
)

if (length(extra_celltypes) > 0) {
  warning(
    "Unexpected cell types: ",
    paste(extra_celltypes, collapse = ", ")
  )
}

# Convert annotations to factor
XSO$class_jbl <- factor(
  XSO$class_jbl,
  levels = c(celltype_order, extra_celltypes)
)

# ============================================================
# 5. PREPARE ANATOMICAL REGIONS
# ============================================================

region_order <- c(
  "cortex",
  "OSOM",
  "ISOM",
  "inner_medulla"
)

XSO$region <- factor(
  as.character(XSO$region),
  levels = c(
    region_order,
    setdiff(
      unique(as.character(XSO$region)),
      region_order
    )
  )
)

# Verify annotations
cat("\nCell types:\n")
print(table(XSO$class_jbl, useNA = "ifany"))

cat("\nAnatomical regions:\n")
print(table(XSO$region, useNA = "ifany"))

# ============================================================
# 6. EXTRACT UMAP COORDINATES
# ============================================================

umap_df <- as.data.frame(
  Embeddings(XSO, "umap")
)

# Standardize coordinate names
colnames(umap_df)[1:2] <- c(
  "UMAP_1",
  "UMAP_2"
)

# Add cell IDs
umap_df$cell_id <- rownames(umap_df)

# Match cell annotations
umap_df$class_jbl <- as.character(
  XSO@meta.data[
    umap_df$cell_id,
    "class_jbl"
  ]
)

# Missing annotations
umap_df$class_jbl[
  is.na(umap_df$class_jbl)
] <- "other"

# Set legend order
umap_df$class_jbl <- factor(
  umap_df$class_jbl,
  levels = c(celltype_order, extra_celltypes)
)

# ============================================================
# 7. DRAW BACKGROUND CELLS FIRST
# ============================================================

# Background groups: other and Doublet
# All other cell types are drawn above these groups

umap_df$background <- umap_df$class_jbl %in% c(
  "other",
  "Doublet"
)

umap_df <- umap_df %>%
  arrange(desc(background))

# ============================================================
# 8. CREATE UMAP WITH FULL OPACITY
# ============================================================

X1 <- ggplot(
  umap_df,
  aes(
    x = UMAP_1,
    y = UMAP_2,
    color = class_jbl
  )
) +

  # Points - fully opaque
  geom_point(
    size = 0.5,
    alpha = 1,
    stroke = 0,
    shape = 16
  ) +

  # Original cell type colors
  scale_color_manual(
    values = celltype_cols2,
    breaks = celltype_order,
    drop = TRUE,
    na.value = "#D9D9D9"
  ) +

  # Larger points in legend
  guides(
    color = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1,
        shape = 16
      )
    )
  ) +

  coord_equal() +

  theme_classic() +

  labs(
    title = "Xenium Cell Type Annotation",
    color = "Cell type",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    legend.key.size = grid::unit(0.65, "cm"),
    legend.position = "right"
  )

# ============================================================
# 9. DISPLAY FIGURE
# ============================================================

X1

# ============================================================
# 10. SAVE PNG - 600 DPI
# ============================================================

ggsave(
  filename = here::here(
    "SuppFigure_11A_Xenium_UMAP_final.png"
  ),
  plot = X1,
  width = 10,
  height = 8,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ============================================================
# 11. SAVE PDF - VECTOR FORMAT
# ============================================================

ggsave(
  filename = here::here(
    "SuppFigure_11A_Xenium_UMAP_final.pdf"
  ),
  plot = X1,
  width = 10,
  height = 8,
  units = "in",
  bg = "white"
)

# ============================================================
# 12. FINAL VERIFICATION
# ============================================================

cat("\nTotal cells plotted:", nrow(umap_df), "\n")

print(
  table(
    umap_df$class_jbl,
    useNA = "ifany"
  )
)

# ============================================================================
# Fig. S13C: dot plot of key markers
# ============================================================================

# ============================================================
# SUPPLEMENTAL FIGURE 1C
# DOTPLOT - DISTAL CELL TYPE MARKERS
# ============================================================

# Define marker genes
markers_spatial <- c(
  # DCT1
  "Slc12a3",
  "Egf",
  "Umod",
  "Trpm7",

  # DCT2 / CNT1
  "Calb1",
  "Scnn1g",
  "Slc8a1",
  "Vdr",
  "Pth1r",
  "Kl",
  "Trpv5",

  # CNT / collecting duct
  "Aqp2",

  # CNTt
  "Cav1",
  "Tbck",
  "Atp2b2",

  # CNT2 / PC-CD
  "Col26a1",
  "Aqp3",
  "Aqp4",
  "Slco4a1",

  # Intercalated cells / URO
  "Slc4a1",
  "Slc26a4",
  "Upk1b"
)

# ============================================================
# CHECK GENE AVAILABILITY
# ============================================================

# Use Xenium assay for spatial gene expression
DefaultAssay(XSO) <- "Xenium"

genes_present <- markers_spatial[
  markers_spatial %in% rownames(XSO[["Xenium"]])
]

genes_missing <- setdiff(
  markers_spatial,
  genes_present
)

cat("Genes found:", length(genes_present), "\n")
cat("Genes missing:\n")
print(genes_missing)

if (length(genes_present) == 0) {
  stop("None of the selected marker genes were found.")
}

# ============================================================
# DOTPLOT
# ============================================================

X2 <- DotPlot(
  object = XSO,
  features = genes_present,
  group.by = "class_jbl",
  dot.scale = 8,
  dot.min = 0,
  scale = TRUE,
  col.min = -2.5,
  col.max = 2.5,
  cols = c("#E6E6E6", "darkblue")
) +
  coord_flip() +
  labs(
    x = "Gene Features",
    y = "Cell Type",
    title = "Xenium Spatial Cell Type Markers"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9
    ),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    )
  )

X2

# Save PNG
ggsave(
  filename = here::here("SuppFigure_1C_Xenium_DotPlot.png"),
  plot = X2,
  width = 7,
  height = 6,
  dpi = 600,
  bg = "white"
)

# Save PDF
ggsave(
  filename = here::here("SuppFigure_1C_Xenium_DotPlot.pdf"),
  plot = X2,
  width = 7,
  height = 6,
  bg = "white"
)

# ============================================================================
# Fig. S13E: UMAP by anatomical region
# ============================================================================

# ============================================================
# SUPPLEMENTAL FIGURE 11D
# XENIUM UMAP SPLIT BY ANATOMICAL REGION
#
# Object: XSO
# Annotation: class_jbl
# Full opacity + visible legend
# ============================================================


# ============================================================
# 1. CELL TYPE COLORS
# ============================================================

celltype_cols2 <- c(
  "DCT1"    = "#5FAE8B",
  "DCT2"    = "#C85C43",
  "CNT1"    = "#56B4E9",
  "CNTt"    = "#E4007C",
  "CNT2"    = "#2962FF",
  "PC-CD"   = "#3A6380",
  "ICA"     = "#B565A7",
  "ICB"     = "#B8AA68",
  "URO"     = "#8E7DBE",
  "other"   = "#D9D9D9",
  "Doublet" = "#D9D9D9"
)

celltype_order <- names(celltype_cols2)

# ============================================================
# 2. VERIFY METADATA AND UMAP
# ============================================================

stopifnot(
  "class_jbl" %in% colnames(XSO@meta.data),
  "region" %in% colnames(XSO@meta.data),
  "umap" %in% Reductions(XSO)
)

# ============================================================
# 3. PREPARE CELL TYPE ANNOTATIONS
# ============================================================

XSO$class_jbl <- as.character(XSO$class_jbl)

# Rename CD to PC-CD
XSO$class_jbl[
  XSO$class_jbl == "CD"
] <- "PC-CD"

# Replace missing annotations
XSO$class_jbl[
  is.na(XSO$class_jbl)
] <- "other"

# Convert to factor
extra_celltypes <- setdiff(
  unique(XSO$class_jbl),
  celltype_order
)

XSO$class_jbl <- factor(
  XSO$class_jbl,
  levels = c(celltype_order, extra_celltypes)
)

# ============================================================
# 4. PREPARE ANATOMICAL REGIONS
# ============================================================

region_order <- c(
  "cortex",
  "OSOM",
  "ISOM",
  "inner_medulla"
)

# Only recode if the original names are still present.
# Prevents accidentally recoding inner_medulla twice.

region_current <- as.character(XSO$region)

if (any(region_current %in% c("outer_medulla", "papilla"))) {

  region_current[region_current == "inner_medulla"] <- "ISOM"
  region_current[region_current == "outer_medulla"] <- "OSOM"
  region_current[region_current == "papilla"] <- "inner_medulla"
}

XSO$region <- factor(
  region_current,
  levels = region_order
)

# Verify
table(XSO$region, useNA = "ifany")

# ============================================================
# 5. EXTRACT UMAP COORDINATES
# ============================================================

umap_region_df <- as.data.frame(
  Embeddings(XSO, "umap")
)

# Standardize UMAP coordinate names
colnames(umap_region_df)[1:2] <- c(
  "UMAP_1",
  "UMAP_2"
)

# Add cell IDs
umap_region_df$cell_id <- rownames(umap_region_df)

# Match annotations by cell ID
umap_region_df$class_jbl <- as.character(
  XSO@meta.data[
    umap_region_df$cell_id,
    "class_jbl"
  ]
)

umap_region_df$region <- as.character(
  XSO@meta.data[
    umap_region_df$cell_id,
    "region"
  ]
)

# Replace missing cell type labels
umap_region_df$class_jbl[
  is.na(umap_region_df$class_jbl)
] <- "other"

# ============================================================
# 6. SET FACTOR ORDER
# ============================================================

umap_region_df$class_jbl <- factor(
  umap_region_df$class_jbl,
  levels = c(celltype_order, extra_celltypes)
)

umap_region_df$region <- factor(
  umap_region_df$region,
  levels = region_order,
  labels = c(
    "Cortex",
    "OSOM",
    "ISOM",
    "Inner Medulla"
  )
)

# ============================================================
# 7. DRAW BACKGROUND CELLS FIRST
# ============================================================

umap_region_df$background <- 
  umap_region_df$class_jbl %in% c(
    "other",
    "Doublet"
  )

umap_region_df <- umap_region_df %>%
  arrange(desc(background))

# ============================================================
# 8. CREATE UMAP BY REGION
# ============================================================

X3 <- ggplot(
  umap_region_df,
  aes(
    x = UMAP_1,
    y = UMAP_2,
    color = class_jbl
  )
) +

  # Fully opaque points
  geom_point(
    size = 0.5,
    alpha = 1,
    shape = 16,
    stroke = 0
  ) +

  # Cell type colors
  scale_color_manual(
    values = celltype_cols2,
    breaks = celltype_order,
    drop = TRUE,
    na.value = "#D9D9D9"
  ) +

  # Larger legend points
  guides(
    color = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1,
        shape = 16
      )
    )
  ) +

  # Split UMAP into four anatomical regions
  facet_wrap(
    ~ region,
    nrow = 1
  ) +

  # Keep identical UMAP coordinates
  coord_equal() +

  theme_classic() +

  labs(
    title = "Xenium Cell Types by Anatomical Region",
    color = "Cell type",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),

    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),

    strip.text = element_text(
      size = 12,
      face = "bold"
    ),

    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),

    legend.key.size = grid::unit(0.65, "cm"),
    legend.position = "right"
  )

# ============================================================
# 9. DISPLAY FIGURE
# ============================================================

X3

# ============================================================
# 10. SAVE PNG - 600 DPI
# ============================================================

ggsave(
  filename = here::here(
    "SuppFigure_11D_Xenium_UMAP_byRegion_final.png"
  ),
  plot = X3,
  width = 18,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ============================================================
# 11. SAVE PDF
# ============================================================

ggsave(
  filename = here::here(
    "SuppFigure_11D_Xenium_UMAP_byRegion_final.pdf"
  ),
  plot = X3,
  width = 18,
  height = 6,
  units = "in",
  bg = "white"
)

# ============================================================
# 12. FINAL VERIFICATION
# ============================================================

cat("\nCells per region:\n")
print(
  table(
    umap_region_df$region,
    useNA = "ifany"
  )
)

cat("\nCell types by region:\n")
print(
  table(
    umap_region_df$region,
    umap_region_df$class_jbl
  )
)

cat("\nTotal cells plotted:\n")
print(nrow(umap_region_df))
