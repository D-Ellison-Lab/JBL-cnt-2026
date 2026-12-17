#  Supplemental Figure 14. Heterotypic spatial adjacency of distal tubule cell types
#
# This analysis uses the same public data and annotation file as Figure 5.
# See [`fig5/README.md`](../../fig5/README.md) for data-access instructions.
# The source data are from [GEO GSE334656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656)
# ([Bahena-Lopez et al., JASN 2026](https://doi.org/10.1681/ASN.0000001290)).
# Spatial mapping follows the approach used for Figure 5, adapted from the
# [TAL spatial-analysis workflow](https://github.com/usckrc/TAL_spatial_analysis).
#
# Required inputs: 
# Sample A: GSM9792808_xso_sample_a.rds
# Sample B: GSM10012817_xso_083026_sample_b.rds
#
# Run from supplemental/figS14/.
# Required annotation files in ../../fig5/data/:
# region1_distal_annotation_JASN2026.csv
# region7_distal_annotation_JASN2026.csv


# ============================================================
# SETUP
# ============================================================

packages <- c(
  "Seurat",
  "ggplot2",
  "dbscan",
  "digest",
  "patchwork",
  "svglite"
)

missing <- packages[
  !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing)) {
  stop(
    "Install required packages: ",
    paste(missing, collapse = ", ")
  )
}

library(Seurat)
library(ggplot2)

set.seed(12345)

data_dir <- Sys.getenv(
  "FIG5_DATA_DIR",
  unset = "../../fig5/data"
)

out_dir <- "figures"

dir.create(
  data_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

radius_um <- 20

inputs <- data.frame(
  sample = c("Region1", "Region7"),
  accession = c("GSM9792808", "GSM10012817"),
  file = c(
    "GSM9792808_xso_sample_a.rds",
    "GSM10012817_xso_083026_sample_b.rds"
  ),
  bytes = c(5089791490, 4670428447),
  cells = c(155070L, 149583L),
  sha256 = c(
    "b7e1974ce1be9733216af3fbb308a71c58d75cc09cdead9e3c253f3a0ba62966",
    "5ef87bf0931ee5398b0b5d659adcf8e3027ce5b7c31f322a2fcfe554986e7f19"
  ),
  annotation = c(
    "region1_distal_annotation_JASN2026.csv",
    "region7_distal_annotation_JASN2026.csv"
  )
)


# ============================================================
# LOAD GEO DATA AND FIGURE 5 ANNOTATIONS
# ============================================================

# Cell-type annotations and anatomical regions are taken from
# the shared Figure 5 CSV files. Coordinates come from GEO.

read_sample <- function(spec) {

  path <- file.path(data_dir, spec$file)
  ann_path <- file.path(data_dir, spec$annotation)

  if (!file.exists(ann_path)) {
    stop("Missing Figure 5 annotation: ", ann_path)
  }

  if (!file.exists(path)) {

    options(
      timeout = max(86400, getOption("timeout"))
    )

    bucket <- paste0(
      substr(spec$accession, 1, nchar(spec$accession) - 3),
      "nnn"
    )

    url <- paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/samples/",
      bucket, "/", spec$accession, "/suppl/", spec$file
    )

    tmp <- paste0(path, ".part")

    if (download.file(url, tmp, mode = "wb") != 0) {
      stop("GEO download failed.")
    }

    if (file.info(tmp)$size != spec$bytes) {
      stop("Incomplete download.")
    }

    if (
      digest::digest(file = tmp, algo = "sha256") != spec$sha256
    ) {
      stop("Checksum mismatch.")
    }

    if (!file.rename(tmp, path)) {
      stop("Could not finalize download.")
    }
  }

  stopifnot(
    file.info(path)$size == spec$bytes,
    digest::digest(file = path, algo = "sha256") == spec$sha256
  )

  obj <- readRDS(path)

  stopifnot(
    inherits(obj, "Seurat"),
    ncol(obj) == spec$cells
  )

  md <- obj[[]]

  stopifnot(
    identical(colnames(obj), rownames(md)),
    !anyDuplicated(rownames(md))
  )

  rm(obj)
  invisible(gc())

  ann <- read.csv(
    ann_path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = c(cell_id = "character")
  )

  stopifnot(
    all(c(
      "cell_id",
      "distal_subclass",
      "region",
      "x_centroid",
      "y_centroid"
    ) %in% names(ann)),
    !anyNA(ann$cell_id),
    all(nzchar(ann$cell_id)),
    !anyDuplicated(ann$cell_id),
    all(ann$cell_id %in% rownames(md)),
    nrow(ann) == if (spec$sample == "Region1") 155070L else 22784L
  )

  md <- md[
    match(ann$cell_id, rownames(md)),
    ,
    drop = FALSE
  ]

  for (v in c("x_centroid", "y_centroid")) {

    stopifnot(
      all(is.finite(ann[[v]])),
      all(is.finite(md[[v]])),
      max(abs(ann[[v]] - md[[v]])) < 0.01
    )
  }

  df <- data.frame(
    cell_id = ann$cell_id,
    distal_subclass = ann$distal_subclass,
    region = ann$region,
    x_centroid = md$x_centroid,
    y_centroid = md$y_centroid
  )

  valid_regions <- c(
    "cortex",
    "outer_medulla",
    "inner_medulla",
    "papilla",
    "fat"
  )

  labeled <- !is.na(df$distal_subclass) &
    nzchar(df$distal_subclass)

  stopifnot(
    !anyNA(df$region[labeled]),
    all(df$region[labeled] %in% valid_regions)
  )

  df[labeled, , drop = FALSE]
}

samples <- setNames(
  lapply(
    seq_len(nrow(inputs)),
    function(i) read_sample(inputs[i, ])
  ),
  inputs$sample
)


# ============================================================
# CALCULATE HETEROTYPIC NEIGHBORS
# ============================================================

# Count all heterotypic neighbors within the specified radius.
# Exclude self and same-type contacts.
# Rows without heterotypic contacts remain NA.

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

  source_types <- df$distal_subclass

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
# HEATMAP FUNCTION FOR PANEL A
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

  # X axis: left to right
  df$Neighbor <- factor(
    df$Neighbor,
    levels = cell_types
  )

  # Y axis: bottom to top
  # DCT2 will appear at the bottom
  df$Source <- factor(
    df$Source,
    levels = cell_types
  )

  df$Label <- ifelse(
    is.na(df$Fraction),
    "",
    paste0(round(df$Fraction * 100), "%")
  )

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
# HEATMAP FUNCTION FOR PANEL B
# ============================================================

plot_neighbor_matrix_all <- function(mat, title) {

  df <- as.data.frame(as.table(mat))

  colnames(df) <- c(
    "Source",
    "Neighbor",
    "Fraction"
  )

  # X axis: left to right
  df$Neighbor <- factor(
    df$Neighbor,
    levels = cell_types_all
  )

  # Y axis: bottom to top
  # DCT1 at bottom, followed by DCT2, CNT1, etc.
  df$Source <- factor(
    df$Source,
    levels = cell_types_all
  )

  df$Label <- ifelse(
    is.na(df$Fraction),
    "",
    paste0(round(df$Fraction * 100), "%")
  )

  ggplot(
    df,
    aes(
      x = Neighbor,
      y = Source,
      fill = Fraction
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.7
    ) +
    geom_text(
      aes(label = Label),
      size = 3.2,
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
      limits = cell_types_all,
      drop = FALSE
    ) +
    scale_y_discrete(
      limits = cell_types_all,
      drop = FALSE
    ) +
    coord_fixed() +
    labs(
      title = title,
      subtitle = paste(
        "Radius:", radius_um,
        "µm | Heterotypic neighbors"
      ),
      x = "Neighbor cell type",
      y = "Source cell type"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        color = "black"
      ),
      axis.text.y = element_text(
        color = "black"
      ),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      )
    )
}


# ============================================================
# PANEL A: INDIVIDUAL CORTICAL SAMPLES
# ============================================================

cell_types <- c(
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC-CD"
)

cells_A <- lapply(samples, function(df) {

  df$distal_subclass[
    df$distal_subclass %in% c("PC-C", "PC-M", "CD")
  ] <- "PC-CD"

  df[
    df$region == "cortex" &
      df$distal_subclass %in% cell_types,
    ,
    drop = FALSE
  ]
})

results_A <- lapply(
  cells_A,
  calculate_neighbors,
  radius_um = radius_um
)

p_A <- patchwork::wrap_plots(
  plot_neighbor_matrix(
    results_A$Region1$fractions,
    "Sample 1"
  ),
  plot_neighbor_matrix(
    results_A$Region7$fractions,
    "Sample 2"
  ),
  ncol = 2,
  guides = "collect"
)

print(p_A)


# ============================================================
# PANEL B: BOTH SAMPLES, ALL REGIONS ALL CELLS
# ============================================================

# Include the nine annotated distal/collecting-duct types.
# This panel does not include every kidney cell type.
# Use the same neighbor calculation for both samples.
# Exclude fat and ambiguous annotations.

cell_types_all <- c(
  "DCT1",
  "DCT2",
  "CNT1",
  "CNTt",
  "CNT2",
  "PC",
  "ICA",
  "ICB",
  "URO"
)

cell_types <- cell_types_all

cells_B <- lapply(samples, function(df) {

  df$distal_subclass <- trimws(df$distal_subclass)

  # Merge subclusters belonging to the same cell type
  for (type in setdiff(cell_types, "PC")) {

    idx <- grepl(
      paste0("^", type, "($|[-_. ])"),
      df$distal_subclass
    )

    df$distal_subclass[idx] <- type
  }

  # Preserve the broad PC/CD grouping used in the original panel
  idx <- grepl(
    "^(CD|PC)($|[-_. ])",
    df$distal_subclass
  )

  df$distal_subclass[idx] <- "PC"

  exclude <- grepl(
    "doublet|multiplet|unassigned|unknown",
    df$distal_subclass,
    ignore.case = TRUE
  )

  df <- df[
    !exclude &
      df$region %in% c(
        "cortex",
        "outer_medulla",
        "inner_medulla",
        "papilla"
      ),
    ,
    drop = FALSE
  ]

  stopifnot(
    all(df$distal_subclass %in% cell_types)
  )

  df
})

results_B <- lapply(
  cells_B,
  calculate_neighbors,
  radius_um = radius_um
)

# Equal-weight mean of sample fractions, not pooled cell counts.
# Entries not estimable in either sample remain NA.
combined_B <- (
  results_B$Region1$fractions +
    results_B$Region7$fractions
) / 2

p_B <- plot_neighbor_matrix_all(
  combined_B,
  "Combined biological replicates - All cell types"
)

print(p_B)


# ============================================================
# EXPORT PANELS A AND B
# ============================================================

# Save each panel as a 600-dpi PNG and a vector SVG.

for (panel in c("A", "B")) {

  p <- if (panel == "A") p_A else p_B

  width <- if (panel == "A") 12 else 9
  height <- if (panel == "A") 6 else 8

  stem <- file.path(
    out_dir,
    paste0("Figure_S14", panel)
  )

  ggsave(
    paste0(stem, ".png"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )

  ggsave(
    paste0(stem, ".svg"),
    plot = p,
    width = width,
    height = height,
    units = "in",
    device = svglite::svglite,
    bg = "white"
  )
}

      
