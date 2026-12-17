# Supplemental Figure 13. Regional distribution of distal tubule populations in Xenium sample 2
#
# This analysis uses the same public data and annotation file as Figure 5.
# See [`fig5/README.md`](../../fig5/README.md) for data-access instructions.
# The source data are from [GEO GSE334656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656)
# ([Bahena-Lopez et al., JASN 2026](https://doi.org/10.1681/ASN.0000001290)).
# Spatial mapping follows the approach used for Figure 5, adapted from the
# [TAL spatial-analysis workflow](https://github.com/usckrc/TAL_spatial_analysis).
#
# Required shared inputs: GSM10012817_xso_083026_sample_b.rds and
# region7_distal_annotation_JASN2026.csv, both in fig5/data/.
# Additional input: data/region7_cortical_selection_JASN2026.csv.
# Only sample 2 (Region 7) is required for S13.

# ============================================================================
# Setup
# ============================================================================

# Run from supplemental/figS13/.
# Shared GEO and annotation inputs remain in fig5/data/, as for Figure 5 and S12.
# The sample-2 zoom selection is stored locally in data/.

knitr::opts_chunk$set(
  echo = TRUE, message = FALSE, warning = TRUE,
  error = FALSE, fig.align = "center",
  fig.width = 8, fig.height = 6
)

packages <- c("Seurat", "ggplot2", "sf", "sp", "patchwork", "digest")
missing <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing)) {
  stop("Install required packages: ", paste(missing, collapse = ", "))
}

library(Seurat)
library(ggplot2)
library(sf)

set.seed(12345)

data_dir <- Sys.getenv("FIG5_DATA_DIR", unset = "../../fig5/data")
out_dir <- "figures"

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

save_panel <- function(p, name, width, height) {
  ggsave(
    file.path(out_dir, paste0(name, ".png")), p,
    width = width, height = height,
    units = "in", dpi = 600, bg = "white"
  )
}

# ============================================================================
# Load the public sample
# ============================================================================

selection_path <- "data/region7_cortical_selection_JASN2026.csv"

if (!file.exists(selection_path)) {
  stop("Missing sample-2 selection CSV: ", selection_path)
}

geo_file <- "GSM10012817_xso_083026_sample_b.rds"
geo_path <- file.path(data_dir, geo_file)

expected_bytes <- 4670428447
expected_sha256 <- paste0(
  "5ef87bf0931ee5398b0b5d659adcf8e3027",
  "ce5b7c31f322a2fcfe554986e7f19"
)

annotation_path <- file.path(
  data_dir, "region7_distal_annotation_JASN2026.csv"
)

if (!file.exists(annotation_path)) {
  stop("Missing Figure 5 annotation: ", annotation_path)
}

if (!file.exists(geo_path)) {
  options(timeout = max(86400, getOption("timeout")))

  url <- paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM10012nnn/",
    "GSM10012817/suppl/", geo_file
  )

  tmp <- paste0(geo_path, ".part")

  if (download.file(url, tmp, mode = "wb") != 0) {
    stop("GEO download failed.")
  }
  if (file.info(tmp)$size != expected_bytes) {
    stop("Incomplete GEO download.")
  }
  if (digest::digest(file = tmp, algo = "sha256") != expected_sha256) {
    stop("Downloaded RDS checksum mismatch.")
  }
  if (!file.rename(tmp, geo_path)) {
    stop("Could not finalize the GEO download.")
  }
}

stopifnot(file.info(geo_path)$size == expected_bytes)

observed_sha256 <- digest::digest(file = geo_path, algo = "sha256")
if (observed_sha256 != expected_sha256) {
  stop("RDS checksum mismatch.")
}

XSO <- readRDS(geo_path)

stopifnot(
  inherits(XSO, "Seurat"),
  ncol(XSO) == 149583L,
  "SCT" %in% Assays(XSO),
  "umap" %in% Reductions(XSO)
)

ids <- colnames(XSO)

stopifnot(
  !anyDuplicated(ids),
  identical(ids, rownames(XSO[[]])),
  setequal(ids, rownames(Embeddings(XSO, "umap")))
)

DefaultAssay(XSO) <- "SCT"
stopifnot("data" %in% Layers(XSO[["SCT"]]))

# ============================================================================
# Annotations and anatomical regions
# ============================================================================

ann <- read.csv(
  annotation_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = c(cell_id = "character")
)

required <- c("cell_id", "group", "x_centroid", "y_centroid")

stopifnot(
  all(required %in% names(ann)),
  !anyNA(ann$cell_id),
  all(nzchar(ann$cell_id)),
  !anyDuplicated(ann$cell_id),
  nrow(ann) == 22784L,
  all(ann$cell_id %in% ids)
)

md <- XSO[[]]
stopifnot(
  all(c("region", "x_centroid", "y_centroid") %in% names(md))
)

for (v in c("x_centroid", "y_centroid")) {
  stopifnot(
    all(is.finite(ann[[v]])),
    all(is.finite(md[ann$cell_id, v])),
    max(abs(ann[[v]] - md[ann$cell_id, v])) < 1e-6
  )
}

celltype_cols <- c(
  DCT1 = "#5FAE8B",
  DCT2 = "#C85C43",
  CNT1 = "#56B4E9",
  CNTt = "#E4007C",
  CNT2 = "#2962FF",
  "PC-CD" = "#3A6380",
  ICA = "#B565A7",
  ICB = "#B8AA68",
  URO = "#8E7DBE",
  other = "#D9D9D9"
)

# Preserve Doublet separately for panel C, as in the original S13 dot plot.
expression_type <- ann$group[match(ids, ann$cell_id)]
expression_type[is.na(expression_type) | expression_type == ""] <- "other"
expression_type[expression_type == "CD"] <- "PC-CD"
expression_type[expression_type == "DOUBLET"] <- "Doublet"

expression_levels <- c(names(celltype_cols), "Doublet")
stopifnot(all(expression_type %in% expression_levels))

XSO$expression_type <- factor(
  expression_type, levels = expression_levels
)

# For maps, show doublets in the gray background, as in Figure 5.
cell_type <- expression_type
cell_type[cell_type == "Doublet"] <- "other"

XSO$distal_type <- factor(
  cell_type, levels = names(celltype_cols)
)

# Map the original GEO anatomical labels to the manuscript labels.
region_key <- c(
  cortex = "cortex",
  outer_medulla = "OSOM",
  inner_medulla = "ISOM",
  papilla = "inner_medulla"
)

stopifnot(
  !anyNA(md$region),
  all(as.character(md$region) %in% names(region_key))
)

region <- unname(region_key[as.character(md$region)])

region_cols <- c(
  cortex = "#4CAF50",
  OSOM = "#00BFC4",
  ISOM = "#3F51B5",
  inner_medulla = "#9C27B0"
)

region_labels <- c(
  cortex = "Cortex",
  OSOM = "OSOM",
  ISOM = "ISOM",
  inner_medulla = "Inner Medulla"
)

XSO$anatomical_region <- factor(
  region, levels = names(region_cols)
)

print(table(XSO$distal_type))
print(table(XSO$anatomical_region))

# ============================================================================
# Segmentation and tissue orientation
# ============================================================================

fov <- XSO@images[["fov"]]

if (is.null(fov) || !"segmentation" %in% names(fov@boundaries)) {
  stop("The public RDS must contain fov/segmentation.")
}

polygons <- fov@boundaries[["segmentation"]]@polygons
polygon_ids <- names(polygons)

if (is.null(polygon_ids) || any(!nzchar(polygon_ids))) {
  polygon_ids <- vapply(polygons, function(p) p@ID, character(1))
}

stopifnot(
  !anyNA(polygon_ids),
  !anyDuplicated(polygon_ids)
)

ix <- match(ids, polygon_ids)
if (anyNA(ix)) stop("Some cells lack segmentation polygons.")

stopifnot(
  all(vapply(polygons, inherits, logical(1), "Polygons"))
)

geom_all <- st_sfc(
  lapply(polygons, function(p) {
    st_as_sfc(sp::SpatialPolygons(list(p)))[[1]]
  }),
  crs = sf::NA_crs_
)

swap_matrix <- matrix(c(0, 1, 1, 0), 2)
bb <- st_bbox(geom_all * swap_matrix)

center <- c(
  mean(bb[c("xmin", "xmax")]),
  mean(bb[c("ymin", "ymax")])
)

angle <- 137 * pi / 180
rotation <- matrix(
  c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2
)

transform_tissue <- function(g) {
  (g * swap_matrix - center) * rotation + center
}

polys_original <- st_sf(
  cell_id = ids,
  distal_type = XSO$distal_type,
  region = XSO$anatomical_region,
  geometry = geom_all[ix]
)

polys_sf <- polys_original
st_geometry(polys_sf) <- transform_tissue(
  st_geometry(polys_original)
)

XSO@images <- list()
rm(fov, polygons, geom_all)
invisible(gc())

                        
# ============================================================
# Panel A: full-tissue distal map
# ============================================================

p_A <- ggplot(polys_sf) +
  geom_sf(aes(fill = distal_type), color = NA) +
  scale_fill_manual(
    values = celltype_cols,
    limits = names(celltype_cols),
    drop = FALSE,
    name = "Distal cell type"
  ) +
  theme_void() +
  theme(plot.margin = margin(10, 20, 10, 10))

save_panel(p_A, "Figure_S13A_distal_map", 8, 7)
p_A

# ============================================================================
# Panel B: selected region with and without intercalated cells
# ============================================================================

roi <- read.csv(selection_path, check.names = FALSE)

stopifnot(
  all(c("vertex", "x", "y") %in% names(roi)),
  nrow(roi) >= 4,
  !anyDuplicated(roi$vertex),
  all(is.finite(roi$x)),
  all(is.finite(roi$y))
)

roi <- roi[order(roi$vertex), ]
xy <- as.matrix(roi[, c("x", "y")])

if (!isTRUE(all.equal(xy[1, ], xy[nrow(xy), ]))) {
  xy <- rbind(xy, xy[1, ])
}

selection <- st_sf(
  id = 1,
  geometry = st_sfc(
    st_polygon(list(xy)),
    crs = st_crs(polys_original)
  )
)

stopifnot(st_is_valid(selection))

# Select in original coordinates. Rotating polygons before GEOS
# intersections can introduce floating-point ring-closure errors.
in_zoom <- lengths(st_intersects(polys_original, selection)) > 0
stopifnot(any(in_zoom))

zoom <- polys_original[in_zoom, ]
zoom$without_IC <- as.character(zoom$distal_type)
zoom$without_IC[zoom$without_IC %in% c("ICA", "ICB")] <- "other"

zoom_rotation <- matrix(c(0, -1, 1, 0), 2)
st_geometry(zoom) <- st_geometry(zoom) * zoom_rotation

selection_display <- selection
st_geometry(selection_display) <- st_geometry(selection) * zoom_rotation
zoom_box <- st_bbox(selection_display)

zoom_plot <- function(column, title) {
  ggplot(zoom) +
    geom_sf(aes(fill = .data[[column]]), color = NA) +
    scale_fill_manual(
      values = celltype_cols,
      limits = names(celltype_cols),
      drop = FALSE
    ) +
    geom_sf(
      data = selection_display,
      fill = NA, color = "#00AFAF", linewidth = 1.2
    ) +
    coord_sf(
      xlim = unname(zoom_box[c("xmin", "xmax")]) + c(-15, 15),
      ylim = unname(zoom_box[c("ymin", "ymax")]) + c(-15, 15),
      expand = FALSE
    ) +
    labs(title = title) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 12)
    )
}

p_B_left <- zoom_plot(
  "without_IC", "DCT and CNT cell types without IC cells"
)
p_B_right <- zoom_plot(
  "distal_type", "DCT and CNT cell types with IC cells"
)

p_B <- patchwork::wrap_plots(p_B_left, p_B_right, ncol = 2)

save_panel(p_B, "Figure_S13B_selected_region", 12, 4)

write.csv(
  st_drop_geometry(zoom)[, c("cell_id", "distal_type", "region")],
  file.path(out_dir, "Figure_S13B_selected_cells.csv"),
  row.names = FALSE
)

p_B

# ============================================================================
# Panel C: marker expression
# ============================================================================

  markers <- c(
  "Slc12a3", "Egf", "Umod", "Trpm7", "Calb1", "Scnn1g",
  "Slc8a1", "Vdr", "Pth1r", "Kl", "Trpv5", "Aqp2", "Cav1",
  "Tbck", "Atp2b2", "Col26a1", "Aqp3", "Aqp4", "Slco4a1",
  "Slc4a1", "Slc26a4", "Upk1b"
)

stopifnot(all(markers %in% rownames(XSO[["SCT"]])))

Idents(XSO) <- "expression_type"
distal_levels <- expression_levels

p_C <- DotPlot(
  XSO,
  assay = "SCT",
  features = markers,
  idents = distal_levels,
  group.by = "expression_type",
  dot.scale = 8,
  dot.min = 0,
  scale.max = 100,
  scale.min = 0,
  col.min = -2.5,
  col.max = 2.5,
  cols = c("#E6E6E6", "darkblue")
) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    x = "Gene",
    y = "Distal cell type",
    title = "Distal tubule markers"
  )

save_panel(p_C, "Figure_S13C_marker_dotplot", 8, 9)

write.csv(
  p_C$data,
  file.path(out_dir, "Figure_S13C_dotplot_values.csv"),
  row.names = FALSE
)

p_C

# ============================================================================
# Panel D: anatomical map
# ============================================================================

x_reference <- 2145.75
y_bottom <- unname(st_bbox(polys_sf)["ymin"])

scale_df <- data.frame(
  distance = seq(-3000, 3000, length.out = 500)
)
scale_df$x <- x_reference + scale_df$distance
scale_df$y <- y_bottom

line_sf <- st_as_sf(
  scale_df, coords = c("x", "y"), crs = st_crs(polys_sf)
)

ticks <- data.frame(distance = seq(-3000, 3000, by = 500))
ticks$x <- x_reference + ticks$distance

p_D <- ggplot() +
  geom_sf(data = polys_sf, aes(fill = region), color = NA) +
  scale_fill_manual(
    values = region_cols,
    breaks = names(region_cols),
    labels = unname(region_labels),
    name = "Region",
    drop = FALSE
  ) +
  geom_sf(data = line_sf, aes(color = distance), linewidth = 1.6) +
  scale_color_gradient2(
    low = "#2FA4A3",
    mid = "white",
    high = "#F2A51A",
    midpoint = 0,
    limits = c(-3000, 3000),
    breaks = seq(-3000, 3000, by = 1000),
    name = expression("Distance (" * mu * "m)")
  ) +
  annotate(
    "point", x = x_reference, y = y_bottom,
    color = "red", size = 5
  ) +
  geom_text(
    data = ticks,
    aes(x = x, label = distance),
    y = y_bottom - 120,
    size = 3, angle = 45, hjust = 1
  ) +
  coord_sf(clip = "off") +
  theme_void() +
  theme(
    legend.position = "right",
    plot.margin = margin(10, 10, 45, 10)
  )

save_panel(p_D, "Figure_S13D_anatomical_map", 8, 6)
p_D

# ============================================================================
# Panel E: regional UMAP
# ============================================================================

# Use the stored full-sample UMAP, split into the four anatomical regions.
# Keep shared axis limits, colors and one legend, as in S12.
# No regional UMAP is recomputed.

umap <- Embeddings(XSO, "umap")
x_limits <- range(umap[, 1])
y_limits <- range(umap[, 2])

region_panels <- lapply(names(region_cols)[1:4], function(r) {
  cells <- ids[region == r]

  p <- DimPlot(
    XSO,
    reduction = "umap",
    cells = cells,
    group.by = "distal_type",
    cols = celltype_cols,
    pt.size = 1.5,
    raster = TRUE,
    raster.dpi = c(1024, 1024)
  ) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    scale_color_manual(
      values = celltype_cols,
      limits = names(celltype_cols),
      drop = FALSE
    ) +
    labs(
      title = region_labels[[r]],
      color = "Distal cell type"
    ) +
    theme(plot.title = element_text(hjust = 0.5))

  # Keep one complete legend to avoid duplicated guides.
  if (r != "cortex") p <- p + theme(legend.position = "none")
  p
})

p_E <- patchwork::wrap_plots(
  region_panels, ncol = 2, guides = "collect"
)

save_panel(p_E, "Figure_S13E_regional_umap", 12, 10)
p_E

# ============================================================================
# Validation and software versions
# ============================================================================

write.csv(
  data.frame(
    file = geo_file,
    bytes = file.info(geo_path)$size,
    sha256 = observed_sha256,
    cells = ncol(XSO),
    annotation_sha256 = digest::digest(
      file = annotation_path, algo = "sha256"
    )
  ),
  file.path(out_dir, "input_validation.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(
    table(
      cell_type = XSO$distal_type,
      region = XSO$anatomical_region
    )
  ),
  file.path(out_dir, "Figure_S13_cell_counts.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    selection_sha256 = digest::digest(
      file = selection_path, algo = "sha256"
    ),
    selected_cells = sum(in_zoom)
  ),
  file.path(out_dir, "selection_validation.csv"),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)

stopifnot(
  all(
    file.exists(
      file.path(
        out_dir,
        paste0(
          c(
            "Figure_S13A_distal_map",
            "Figure_S13B_selected_region",
            "Figure_S13C_marker_dotplot",
            "Figure_S13D_anatomical_map",
            "Figure_S13E_regional_umap"
          ),
          ".png"
        )
      )
    )
  )
)

sessionInfo()
