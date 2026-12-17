# Figure 5A-C. Mouse Xenium spatial maps and heterotypic neighborhoods
# Data: Previously published mouse kidney Xenium spatial transcriptomics
# datasets from two male mice (Bahena-Lopez et al., JASN, 2026).
# https://doi.org/10.1681/ASN.0000001290
# GEO accession: GSE334656
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656
#
# Sample A: GSM9792808_xso_sample_a.rds
# Sample B: GSM10012817_xso_083026_sample_b.rds
#
# Spatial mapping adapted from the TAL analysis by Jonathan W. Nelson and
# colleagues for the distal tubule https://github.com/usckrc/TAL_spatial_analysis
#
# Additional distal tubule cell-type annotations are provided in data/.
# The optional prepare_distal_annotations.R script at the repository root
# regenerates these annotation files from the original source objects.
# Run this analysis from the repository root so data/ resolves correctly.
#
# Sample 2 (GSM10012817; Region 7) was processed using the same cortical cell-selection and 
# spatial-neighbor analysis workflow as Sample 1 (GSM9792808; Region 1).
#
library(Seurat)
library(dplyr)
library(ggplot2)
library(sf)
library(sp)
library(dbscan)
library(svglite)


# ============================================================================
# Setup
# ============================================================================

set.seed(12345)
data_dir <- "data"
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)
dir.create(data_dir, showWarnings = FALSE)

# Set to TRUE to download missing GEO files (9.76 GB in total).
download_geo <- TRUE
geo_files <- c(
  GSM9792808  = "GSM9792808_xso_sample_a.rds",
  GSM10012817 = "GSM10012817_xso_083026_sample_b.rds"
)
csv_files <- c(
  Region1 = "region1_distal_annotation_JASN2026.csv",
  Region7 = "region7_distal_annotation_JASN2026.csv",
  ROI = "region1_cortical_selection_JASN2026.csv"
)

# Validate the exact public files used for this reproduction.
geo_bytes <- c(GSM9792808 = 5089791490, GSM10012817 = 4670428447)
geo_sha256 <- c(
  GSM9792808 = "b7e1974ce1be9733216af3fbb308a71c58d75cc09cdead9e3c253f3a0ba62966",
  GSM10012817 = "5ef87bf0931ee5398b0b5d659adcf8e3027ce5b7c31f322a2fcfe554986e7f19"
)
if (!requireNamespace("digest", quietly = TRUE)) stop("Install the digest package.")


# ============================================================================
# Load GEO samples
# ============================================================================

if (download_geo) {
  options(timeout = max(86400, getOption("timeout")))
  for (gsm in names(geo_files)) {
    f <- geo_files[[gsm]]
    dest <- file.path(data_dir, f)
    if (file.exists(dest)) next
    url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/",
                  sub("[0-9]{3}$", "nnn", gsm), "/", gsm, "/suppl/", f)
    tmp <- paste0(dest, ".part")
    stopifnot(download.file(url, tmp, mode = "wb") == 0)
    if (file.info(tmp)$size != geo_bytes[[gsm]]) stop("Incomplete download: ", f)
    stopifnot(file.rename(tmp, dest))
  }
}

read_sample <- function(filename) {
  path <- file.path(data_dir, filename)
  gsm <- names(geo_files)[match(filename, geo_files)]
  if (!file.exists(path)) stop("Missing ", path, ". Set download_geo to TRUE.")
  if (file.info(path)$size != geo_bytes[[gsm]]) stop("Unexpected RDS file size: ", filename)
  observed_sha256 <- digest::digest(file = path, algo = "sha256")
  if (observed_sha256 != geo_sha256[[gsm]]) stop("RDS SHA-256 mismatch: ", filename)
  obj <- readRDS(path)
  if (!inherits(obj, "Seurat")) stop("Expected a Seurat object in ", path)
  md <- obj[[]]
  ids <- colnames(obj)
  if (anyDuplicated(ids) || !identical(ids, rownames(md))) stop("Invalid RDS cell identifiers.")
  fov <- obj@images[["fov"]]
  has_segmentation <- !is.null(fov) && "segmentation" %in% names(fov@boundaries)
  audit <- data.frame(
    accession = gsm, file = filename, bytes = file.info(path)$size,
    sha256 = observed_sha256, object_class = class(obj)[1],
    features = nrow(obj), cells = ncol(obj), metadata_columns = ncol(md),
    image_names = paste(names(obj@images), collapse = ";"),
    segmentation = has_segmentation,
    segmentation_polygons = if (has_segmentation) length(fov@boundaries[["segmentation"]]@polygons) else 0L
  )
  print(audit)
  print(names(md))
  # These figures use metadata and segmentation only. Release expression assays
  # and transcript molecules before loading the next multi-gigabyte RDS.
  if (!is.null(fov) && "molecules" %in% slotNames(fov)) fov@molecules <- list()
  result <- list(cell_ids = ids, metadata = md, fov = fov, audit = audit)
  rm(obj, md, fov)
  invisible(gc())
  result
}

sample_A <- read_sample(geo_files[["GSM9792808"]])
sample_B <- read_sample(geo_files[["GSM10012817"]])
write.csv(rbind(sample_A$audit, sample_B$audit),
          file.path(out_dir, "GEO_RDS_inspection.csv"), row.names = FALSE)


# ============================================================================
# Identify Samples
# ============================================================================

check_columns <- function(d, required, label) {
  missing <- setdiff(required, names(d))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "))
}

read_annotation <- function(key) {
  f <- file.path(data_dir, csv_files[[key]])
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = c(cell_id = "character"))
  check_columns(d, c("cell_id", "distal_subclass", "region", "x_centroid", "y_centroid"), key)
  if (!nrow(d) || anyNA(d$cell_id) || any(!nzchar(d$cell_id)) || anyDuplicated(d$cell_id))
    stop("Missing or duplicated cell IDs in ", f)
  d
}

ann_R1 <- read_annotation("Region1")
ann_R7 <- read_annotation("Region7")
check_columns(ann_R1, "group", "Region 1 map annotation")

# Detect the assignment from complete ID matches, independent of row order.
samples <- list(A = sample_A, B = sample_B)
match_sample <- function(ann) {
  vapply(samples, function(obj) all(ann$cell_id %in% obj$cell_ids), logical(1))
}
matches <- rbind(Region1 = match_sample(ann_R1), Region7 = match_sample(ann_R7))
print(matches)
if (!all(rowSums(matches) == 1L) || !all(colSums(matches) == 1L))
  stop("No unique sample assignment. Check cell ID prefixes, filtering and sample labels.")

SO_R1 <- samples[[which(matches["Region1", ])]]
SO_R7 <- samples[[which(matches["Region7", ])]]
rm(samples, sample_A, sample_B)


# ============================================================================
# Map annotation
# ============================================================================         
    
# Assign map labels by cell ID. Unannotated cells remain in the background.
df <- ann_R1[, c("cell_id", "group")]
idx <- match(SO_R1$cell_ids, df$cell_id)
distal_type <- as.character(df$group[idx])
distal_type[is.na(distal_type) | distal_type %in% c("", "DOUBLET", "Doublet")] <- "other"
distal_type[distal_type %in% c("PC-C", "PC-M")] <- "PC-CD"

celltype_cols2 <- c(
  "DCT1"  = "#5FAE8B",
  "DCT2"  = "#C85C43",
  "CNT1"  = "#56B4E9",
  "CNTt"  = "#E4007C",
  "CNT2"  = "#2962FF",
  "PC-CD" = "#3A6380",
  "ICA"   = "#B565A7",
  "ICB"   = "#B8AA68",
  "URO"   = "#8E7DBE",
  "other" = "#D9D9D9"
)
unknown <- setdiff(unique(distal_type), names(celltype_cols2))
if (length(unknown)) stop("Unexpected map labels: ", paste(unknown, collapse = ", "))
if (all(distal_type == "other")) stop("No distal map labels found in Region 1.")
map_meta <- data.frame(
  cell_id = SO_R1$cell_ids,
  distal_type = factor(distal_type, levels = names(celltype_cols2))
)
# Optional mask if the original map contained a subset of the GEO cells.
if ("in_map" %in% names(ann_R1)) {
  keep <- as.logical(ann_R1$in_map)
  if (anyNA(keep) || !any(keep)) stop("Check the Region 1 in_map flag.")
  map_meta <- map_meta[map_meta$cell_id %in% ann_R1$cell_id[keep], ]
}
print(table(map_meta$distal_type, useNA = "ifany"))


# ============================================================================
# Segmentation
# ============================================================================

img <- SO_R1$fov
if (is.null(img) || is.null(img@boundaries[["segmentation"]]))
  stop("The Region 1 RDS must contain fov/segmentation. Inspect its images and boundaries.")
seg <- img@boundaries[["segmentation"]]
polygons_list <- seg@polygons
ids <- names(polygons_list)
if (is.null(ids) || any(!nzchar(ids))) {
  ids <- vapply(polygons_list, function(p) p@ID, character(1))
}
if (!length(ids) || anyNA(ids) || anyDuplicated(ids)) stop("Check segmentation cell IDs.")
ix <- match(map_meta$cell_id, ids)
if (anyNA(ix)) stop(sum(is.na(ix)), " mapped cells lack polygons. Verify the original map and cell IDs.")
polygons_list <- polygons_list[ix]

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

# Batch conversion preserves cell order and avoids excessive R stack use.
if (all(vapply(polygons_list, inherits, logical(1), "Polygons"))) {
  batches <- split(seq_along(polygons_list), ceiling(seq_along(polygons_list) / 1000))
  geoms <- do.call(c, lapply(batches, function(i) {
    st_as_sfc(SpatialPolygons(polygons_list[i]))
  }))
  # Confirm the batch conversion agrees with the original element conversion.
  check_idx <- unique(round(seq(1, length(polygons_list), length.out = 25)))
  stopifnot(all(vapply(check_idx, function(i) {
    identical(geoms[[i]], element_to_sfg(polygons_list[[i]]))
  }, logical(1))))
} else {
  geoms <- st_sfc(lapply(polygons_list, element_to_sfg), crs = sf::NA_crs_)
}
polys_sf <- st_sf(
  cell_id = map_meta$cell_id,
  distal_type = map_meta$distal_type,
  geometry = st_sfc(geoms, crs = sf::NA_crs_)
)

# Swap X and Y for every ring, then apply the original rotation.
swap_xy <- function(sf_obj) {
  st_geometry(sf_obj) <- st_geometry(sf_obj) * matrix(c(0, 1, 1, 0), 2, 2)
  sf_obj
}

rot <- function(a) {
  matrix(
    c(cos(a), sin(a), -sin(a), cos(a)),
    2,
    2
  )
}

poly_sf_swapped <- swap_xy(polys_sf)
poly_sf_rot <- poly_sf_swapped
st_geometry(poly_sf_rot) <- st_geometry(poly_sf_swapped) * rot(pi / 2)
rm(polygons_list, geoms, polys_sf, poly_sf_swapped)
invisible(gc())


# ============================================================================
# Cortical Selection
# ============================================================================

roi_file <- file.path(data_dir, csv_files[["ROI"]])
header <- readLines(roi_file, n = 3, warn = FALSE)
header <- gsub('[[:space:]"]', '', header)
header_row <- which(vapply(strsplit(header, ",", fixed = TRUE),
                           function(x) all(c("Selection", "X", "Y") %in% x), logical(1)))
if (length(header_row) != 1L) stop("Expected Selection, X and Y in the first three lines.")
selection_df <- read.csv(roi_file, skip = header_row - 1L)
stopifnot(length(unique(selection_df$Selection)) == 1L, !anyNA(selection_df$Selection),
          all(is.finite(selection_df$X)), all(is.finite(selection_df$Y)),
          nrow(unique(selection_df[c("X", "Y")])) >= 3L)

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

selection_sf_swapped <- swap_xy(selection_sf)

selection_sf_rot <- selection_sf_swapped
st_geometry(selection_sf_rot) <- st_geometry(selection_sf_swapped) * rot(pi / 2)
stopifnot(isTRUE(st_is_valid(selection_sf_rot)), as.numeric(st_area(selection_sf_rot)) > 0)



# ============================================================================
# Figure 5A
# ============================================================================
                           
f_distal_box <- ggplot() +
  geom_sf(
    data = poly_sf_rot,
    aes(fill = distal_type),
    color = NA
  ) +
  scale_fill_manual(
    values = celltype_cols2,
    breaks = names(celltype_cols2),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +
  geom_sf(
    data = selection_sf_rot,
    fill = NA,
    color = "#00AFAF",
    linewidth = 1.0
  ) +
  coord_sf(clip = "off") +
  theme_void() +
  theme(legend.position = "right")

print(f_distal_box)
ggsave(
  filename = file.path(out_dir, "Figure_5A_distal_map.png"),
  plot = f_distal_box,
  dpi = 600, width = 8, height = 6, units = "in", bg = "white"
)



# ============================================================================
# Figure 5B, right panel
# ============================================================================
                           
# Identify polygons intersecting the selected rectangle
in_zoom <- st_intersects(
  poly_sf_rot,
  selection_sf_rot,
  sparse = FALSE
)[, 1]

poly_sf_rot_zoom <- poly_sf_rot[in_zoom, ]
if (!nrow(poly_sf_rot_zoom)) stop("The selection does not overlap the Region 1 segmentation.")
zoom_bbox <- st_bbox(selection_sf_rot)

fig5B_right <- ggplot() +

  geom_sf(
    data = poly_sf_rot_zoom,
    aes(fill = distal_type),
    color = NA
  ) +

  scale_fill_manual(
    values = celltype_cols2,
    breaks = names(celltype_cols2),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Teal outline of selected region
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
    legend.position = "none"
  )

print(fig5B_right)

ggsave(
  filename = file.path(out_dir, "Figure_5B_right_with_IC.png"),
  plot = fig5B_right,
  dpi = 600,
  width = 6,
  height = 3,
  units = "in",
  bg = "white"
)


# ============================================================================
# Figure 5B, left panel
# ============================================================================
poly_sf_rot_zoom_noIC <- poly_sf_rot_zoom %>%
  mutate(
    distal_type_plot = as.character(distal_type),
    distal_type_plot = ifelse(
      distal_type_plot %in% c("ICA", "ICB"),
      "other",
      distal_type_plot
    )
  )

fig5B_left <- ggplot() +

  geom_sf(
    data = poly_sf_rot_zoom_noIC,
    aes(fill = distal_type_plot),
    color = NA
  ) +

  scale_fill_manual(
    values = celltype_cols2,
    breaks = names(celltype_cols2),
    na.value = "#D0D0D0",
    na.translate = FALSE,
    name = "Distal cell type"
  ) +

  # Teal outline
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
    legend.position = "none"
  )

print(fig5B_left)

ggsave(
  filename = file.path(out_dir, "Figure_5B_left_without_IC.png"),
  plot = fig5B_left,
  dpi = 600,
  width = 6,
  height = 3,
  units = "in",
  bg = "white"
)

# ============================================================================
# Cell annotations
# ============================================================================

# Use the original subclass labels for 5C. Never infer them from the map colors.
prepare_cells <- function(obj, ann, region_name, source_col) {
  md <- obj$metadata
  idx <- match(ann$cell_id, rownames(md))
  if (anyNA(idx)) stop("Unmatched cells in ", region_name)
  md <- md[idx, , drop = FALSE]
  if ("distal_subclass" %in% names(ann)) {
    label <- ann$distal_subclass
  } else if (source_col %in% names(md)) {
    label <- md[[source_col]]
  } else {
    stop("Add distal_subclass to ", region_name, " using the original ", source_col, " labels.")
  }

  # The original region mask defines cortex. Never derive it from the zoom.
  for (v in c("region", "x_centroid", "y_centroid")) {
    if (v %in% names(ann)) {
      if (v != "region" && v %in% names(md)) {
        delta <- abs(ann[[v]] - md[[v]])
        if (any(delta > 0.01, na.rm = TRUE))
          stop("Centroid mismatch in ", region_name, ". Check IDs and units (micrometers).")
      }
      md[[v]] <- ann[[v]]
    }
    if (!v %in% names(md)) stop("Missing ", v, " in ", region_name, ". Add it to the annotation CSV.")
  }
  md$subclass.CNT <- as.character(label)
  md$subclass.CNT[md$subclass.CNT == "" & !is.na(md$subclass.CNT)] <- NA_character_
  if (region_name == "Region7") {
    md$subclass.CNT[md$subclass.CNT %in% "CD"] <- "PC-CD"
  } else {
    md$subclass.CNT[md$subclass.CNT %in% c("PC-C", "PC-M")] <- "PC-CD"
  }
  md$subclass.CNT[toupper(md$subclass.CNT) %in% "DOUBLET"] <- "Doublet"
  md[, c("region", "x_centroid", "y_centroid", "subclass.CNT"), drop = FALSE]
}

md_R1 <- prepare_cells(SO_R1, ann_R1, "Region1", "subclass.distal.l3")
md_R7 <- prepare_cells(SO_R7, ann_R7, "Region7", "subclass3.distal")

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
stopifnot(
  all(na.omit(md_R7$subclass.CNT) %in% celltype_order),
  all(na.omit(md_R1$subclass.CNT) %in% celltype_order)
)                           


# ============================================================================
# Cortical cells
# ============================================================================                           
cell_types <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

radius_um <- 20

get_spatial_cells <- function(df, sample_name) {

  df$cell_id <- rownames(df)
  df$celltype <- as.character(df$subclass.CNT)

  df <- df %>%
    dplyr::filter(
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

spatial_R1 <- get_spatial_cells(md_R1, "Region1")
spatial_R7 <- get_spatial_cells(md_R7, "Region7")

print(table(spatial_R1$celltype))
print(table(spatial_R7$celltype))

stopifnot(all(spatial_R1$region == "cortex"), all(spatial_R7$region == "cortex"))


# ============================================================================
# Neighbor matrix
# ============================================================================
                           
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


# ============================================================================
# Replicates
# ============================================================================   

neighbors_R1 <- calculate_neighbors(
  spatial_R1,
  radius_um
)

neighbors_R7 <- calculate_neighbors(
  spatial_R7,
  radius_um
)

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
stopifnot(isSymmetric(neighbors_R1$counts), isSymmetric(neighbors_R7$counts))



# ============================================================================
# Heatmap
# ============================================================================   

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
      labels = c("DCT2", "CNT1", "CNTt", "CNT2", "CCD"),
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

                           
# ============================================================================
# Export Heatmap Figure 5C
# ============================================================================   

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
  "Spatial adjacency of cortical distal tubule cell types"
)

plots <- list(
  Figure_5C_combined = p_neighbors_combined,
  Figure_S14A_region1 = p_neighbors_R1,
  Figure_S14A_region7 = p_neighbors_R7
)
for (nm in names(plots)) {
  print(plots[[nm]])
  ggsave(
    filename = file.path(out_dir, paste0(nm, "_spatial_adjacency.svg")),
    plot = plots[[nm]],
    device = svglite::svglite,
    width = 7, height = 5, units = "in", bg = "white"
  )
}

saveRDS(list(Region1 = neighbors_R1, Region7 = neighbors_R7,
             combined = matrix_combined, sample_matches = matches),
        file.path(out_dir, "Figure_5C_adjacency_results.rds"))

# Record geometry diagnostics without changing original segmentation.
validity <- st_is_valid(poly_sf_rot, reason = TRUE)
invalid <- validity != "Valid Geometry"
write.csv(data.frame(cell_id = poly_sf_rot$cell_id[invalid], reason = validity[invalid]),
          file.path(out_dir, "segmentation_diagnostics.csv"), row.names = FALSE)
cat("Mapped polygons:", nrow(poly_sf_rot), "\n")
cat("Invalid polygons retained from the source:", sum(invalid), "\n")
cat("Polygons intersecting the selected region:", nrow(poly_sf_rot_zoom), "\n")
cat("Selection area (square micrometers):", as.numeric(st_area(selection_sf_rot)), "\n")
stopifnot(all(abs(rowSums(matrix_R1, na.rm = TRUE) - 1) < 1e-12),
          all(abs(rowSums(matrix_R7, na.rm = TRUE) - 1) < 1e-12))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

                           
