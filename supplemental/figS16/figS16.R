# Supplemental Figure 16. 
# Corticomedullary expression profiles and principal and intercalated cell distribution
#
# Run from supplemental/figS16/ or set FIG5_DATA_DIR.
# Data access follows ../../fig5/README.md.
# GEO accession: GSE334656.
#
# Required annotation files:
# region1_distal_annotation_JASN2026.csv
# region7_distal_annotation_JASN2026.csv
#
# Signed distance convention:
# Cortex, OSOM and ISOM: negative.
# Inner medulla: positive.
# Fat is excluded.
# Zero denotes the original reference point.

# ============================================================
# 1. SETUP
# ============================================================

packages <- c(
  "Seurat",
  "dplyr",
  "ggplot2",
  "tidyr",
  "digest",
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
library(dplyr)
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


# ============================================================
# 2. LOAD GEO DATA AND CURRENT ANNOTATIONS
# ============================================================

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

# Retain stored SCT/data and distances without recomputing them.
# Match annotations by cell ID and verify centroid coordinates.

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
      bucket, "/",
      spec$accession, "/suppl/",
      spec$file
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

  d <- data.frame(
    cell_id = ann$cell_id,
    distal_subclass = ann$distal_subclass,
    region = ann$region,
    x_centroid = md$x_centroid,
    y_centroid = md$y_centroid
  )

  # Validate original labels before converting them.
  valid_regions <- c(
    "cortex",
    "outer_medulla",
    "inner_medulla",
    "papilla",
    "fat"
  )

  labeled <- !is.na(d$distal_subclass) &
    nzchar(d$distal_subclass)

  stopifnot(
    !anyNA(d$region[labeled]),
    all(d$region[labeled] %in% valid_regions)
  )

  stopifnot(
    "dist_from_center" %in% names(md),
    "SCT" %in% Assays(obj)
  )

  d$dist_from_center <- md$dist_from_center
  d <- d[labeled, , drop = FALSE]

  # Convert labels once in the temporary analysis table.
  # Do not apply this mapping again downstream.
  region_map <- c(
    cortex = "cortex",
    outer_medulla = "OSOM",
    inner_medulla = "ISOM",
    papilla = "inner_medulla",
    fat = "fat"
  )

  d$region <- unname(
    region_map[as.character(d$region)]
  )

  stopifnot(!anyNA(d$region))

  rownames(d) <- d$cell_id

  stopifnot(
    all(is.finite(d$dist_from_center)),
    "data" %in% Layers(obj[["SCT"]])
  )

  expression <- LayerData(
    obj[["SCT"]],
    layer = "data"
  )

  genes <- c(
    "Avpr2",
    "Aqp2",
    "Calb1",
    "Trpv5"
  )

  stopifnot(
    all(genes %in% rownames(expression)),
    all(d$cell_id %in% colnames(expression))
  )

  expression <- expression[
    genes,
    d$cell_id,
    drop = FALSE
  ]

  rm(obj)
  invisible(gc())

  list(
    metadata = d,
    expression = expression
  )
}

samples <- setNames(
  lapply(
    seq_len(nrow(inputs)),
    function(i) read_sample(inputs[i, ])
  ),
  inputs$sample
)


# ============================================================
# PANEL A: SPATIAL GENE EXPRESSION
# ============================================================

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

genes_plot <- c(
  "Avpr2",
  "Aqp2",
  "Calb1",
  "Trpv5"
)

x_min <- -3000
x_max <- 2000

# Bin size in micrometers.
bin_width <- 250

bin_breaks <- seq(
  x_min,
  x_max,
  by = bin_width
)

bin_centers <- head(bin_breaks, -1) + bin_width / 2

# The loader retains the stored SCT/data layer.
expression_assay <- "SCT"

distance_col <- "dist_from_center"

# Minimum number of cells per sample and bin.
min_cells <- 1L


# ------------------------------------------------------------
# 2. Extract expression and signed distances
# ------------------------------------------------------------

extract_gene_expression <- function(
    object,
    sample_name
) {

  md <- object$metadata

  stopifnot(
    "region" %in% colnames(md),
    distance_col %in% colnames(md)
  )

  # Stored GEO SCT/data, validated during loading.
  expr <- object$expression

  missing_genes <- setdiff(
    genes_plot,
    rownames(expr)
  )

  if (length(missing_genes) > 0) {
    stop(
      sample_name,
      ": missing genes in SCT/data: ",
      paste(missing_genes, collapse = ", ")
    )
  }

  cells <- intersect(
    colnames(expr),
    rownames(md)
  )

  expr <- as.matrix(
    t(expr[genes_plot, cells, drop = FALSE])
  )

  original_region <- as.character(
    md[cells, "region"]
  )

  original_distance <- as.numeric(
    md[cells, distance_col]
  )

  # Anatomical labels have already been converted by the loader.
  # Exclude fat and unknown regions.
  valid_regions <- c(
    "cortex",
    "OSOM",
    "ISOM",
    "inner_medulla"
  )

  # Cortex, OSOM and ISOM: negative.
  # Inner medulla: positive.
  # Zero remains the original reference point.
  distance <- ifelse(
    original_region == "inner_medulla",
    abs(original_distance),
    -abs(original_distance)
  )

  valid <- (
    original_region %in% valid_regions &
      is.finite(distance)
  )

  df <- data.frame(
    Sample = sample_name,
    Cell = cells,
    Region = original_region,
    Distance = distance,
    expr,
    check.names = FALSE
  )

  df <- df[valid, , drop = FALSE]

  df_long <- tidyr::pivot_longer(
    df,
    cols = dplyr::all_of(genes_plot),
    names_to = "Gene",
    values_to = "Expression"
  )

  cat("\n====================================\n")
  cat("SAMPLE:", sample_name, "\n")
  cat("====================================\n")

  cat("Cells included:", sum(valid), "\n")
  cat("Distance summary:\n")
  print(summary(df$Distance))

  cat("Anatomical regions:\n")
  print(table(df$Region))

  return(df_long)
}


# ------------------------------------------------------------
# 3. Process both biological replicates
# ------------------------------------------------------------

expression_R1 <- extract_gene_expression(
  samples$Region1,
  "Region1"
)

expression_R7 <- extract_gene_expression(
  samples$Region7,
  "Region7"
)

expression_all <- dplyr::bind_rows(
  expression_R1,
  expression_R7
)


# ------------------------------------------------------------
# 4. Assign distance bins
# ------------------------------------------------------------

expression_all <- expression_all %>%
  dplyr::filter(
    Distance >= x_min,
    Distance < x_max,
    is.finite(Expression)
  ) %>%
  dplyr::mutate(
    Bin_index = floor(
      (Distance - x_min) / bin_width
    ) + 1L,
    Bin_center = bin_centers[Bin_index]
  )


# ------------------------------------------------------------
# 5. Calculate mean expression per sample and bin
# ------------------------------------------------------------

sample_expression <- expression_all %>%
  dplyr::group_by(
    Sample,
    Gene,
    Bin_center
  ) %>%
  dplyr::summarise(
    Mean_expression = mean(Expression),
    N_cells = dplyr::n(),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 6. Complete all bins
# ------------------------------------------------------------

all_combinations <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  Gene = genes_plot,
  Bin_center = bin_centers
)

sample_expression <- dplyr::left_join(
  all_combinations,
  sample_expression,
  by = c(
    "Sample",
    "Gene",
    "Bin_center"
  )
)

sample_expression$N_cells[
  is.na(sample_expression$N_cells)
] <- 0L

# Missing expression bins are not zero expression.
sample_expression$Mean_expression[
  sample_expression$N_cells < min_cells
] <- NA_real_


# ------------------------------------------------------------
# 7. Average the two biological replicates
# ------------------------------------------------------------

# Calculate SD before overwriting Mean_expression.
# Retain the original rule requiring both replicate means.

average_expression <- sample_expression %>%
  dplyr::group_by(
    Gene,
    Bin_center
  ) %>%
  dplyr::summarise(
    N_replicates = sum(
      !is.na(Mean_expression)
    ),

    SD_expression = if (
      all(!is.na(Mean_expression))
    ) {
      sd(Mean_expression)
    } else {
      NA_real_
    },

    Mean_expression = if (
      all(!is.na(Mean_expression))
    ) {
      mean(Mean_expression)
    } else {
      NA_real_
    },

    .groups = "drop"
  )

average_expression$Gene <- factor(
  average_expression$Gene,
  levels = genes_plot
)

cat("\n====================================\n")
cat("AVERAGE EXPRESSION\n")
cat("====================================\n")

print(
  average_expression,
  n = Inf
)


# ------------------------------------------------------------
# 8. Generate panel A
# ------------------------------------------------------------

p_expression_combined <- ggplot(
  average_expression,
  aes(
    x = Bin_center,
    y = Mean_expression
  )
) +
  geom_line(
    color = "black",
    linewidth = 0.8
  ) +
  geom_point(
    color = "black",
    size = 1.8
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.5
  ) +
  facet_wrap(
    ~ Gene,
    ncol = 2,
    scales = "free_y"
  ) +
  scale_x_continuous(
    breaks = seq(-3000, 2000, 500)
  ) +
  coord_cartesian(
    xlim = c(x_min, x_max)
  ) +
  labs(
    title = "Spatial expression of distal tubule markers",
    subtitle = "Mean of two Xenium biological replicates",
    x = "Signed distance from reference (µm)",
    y = "Mean SCT expression"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),
    axis.title = element_text(
      size = 13,
      color = "black"
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    panel.spacing = grid::unit(
      1.5,
      "lines"
    )
  )

print(p_expression_combined)


# ------------------------------------------------------------
# 9. Export panel A and numerical results
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_Spatial_Gene_Expression_Combined.svg"
  ),
  plot = p_expression_combined,
  device = svglite::svglite,
  width = 10,
  height = 7,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_Spatial_Gene_Expression_Combined.png"
  ),
  plot = p_expression_combined,
  device = "png",
  width = 10,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)

write.csv(
  sample_expression,
  file.path(
    out_dir,
    "Xenium_Gene_Expression_PerSample.csv"
  ),
  row.names = FALSE
)

write.csv(
  average_expression,
  file.path(
    out_dir,
    "Xenium_Gene_Expression_Mean_SD.csv"
  ),
  row.names = FALSE
)


# ============================================================
# PANEL B: ICA, ICB AND PC SPATIAL DISTRIBUTION
# ============================================================

# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

cell_types_hist <- c("ICA", "ICB", "PC")

cell_colors_hist <- c(
  ICA = "#AD649F",
  ICB = "#B8A65D",
  PC  = "#3A6380"
)

bin_width <- 100
x_min <- -3000
x_max <- 2000

bin_breaks <- seq(
  x_min,
  x_max,
  by = bin_width
)

bin_centers <- head(bin_breaks, -1) + bin_width / 2


# ------------------------------------------------------------
# 2. Extract cells and signed distances
# ------------------------------------------------------------

extract_distance_data <- function(
    object,
    sample_name,
    annotation_col
) {

  md <- object$metadata

  stopifnot(
    annotation_col %in% colnames(md),
    "region" %in% colnames(md)
  )

  if ("dist_from_center" %in% colnames(md)) {

    distance_abs <- abs(
      as.numeric(md$dist_from_center)
    )

    # Cortex, OSOM and ISOM: negative.
    # Inner medulla: positive.
    distance <- ifelse(
      as.character(md$region) == "inner_medulla",
      distance_abs,
      -distance_abs
    )

    distance[!as.character(md$region) %in% c(
      "cortex",
      "OSOM",
      "ISOM",
      "inner_medulla"
    )] <- NA_real_

  } else {

    stop(
      sample_name,
      ": missing dist_from_center. ",
      "Check the stored distance metadata."
    )
  }

  original_type <- as.character(
    md[[annotation_col]]
  )

  # Group ICA, ICB and PC/CD subtypes.
  cell_type <- rep(
    NA_character_,
    length(original_type)
  )

  cell_type[
    grepl("^ICA($|[-_. ])", original_type)
  ] <- "ICA"

  cell_type[
    grepl("^ICB($|[-_. ])", original_type)
  ] <- "ICB"

  cell_type[
    grepl("^(PC|CD)($|[-_. ])", original_type)
  ] <- "PC"

  df <- data.frame(
    Sample = sample_name,
    CellType = cell_type,
    Distance = distance
  )

  df <- df[
    !is.na(df$CellType) &
      is.finite(df$Distance),
  ]

  cat("\n========================\n")
  cat(sample_name, "\n")
  cat("========================\n")

  print(table(df$CellType))
  print(summary(df$Distance))

  return(df)
}


# ------------------------------------------------------------
# 3. Process both biological replicates
# ------------------------------------------------------------

distance_R1 <- extract_distance_data(
  samples$Region1,
  "Region1",
  "distal_subclass"
)

distance_R7 <- extract_distance_data(
  samples$Region7,
  "Region7",
  "distal_subclass"
)

distance_all <- dplyr::bind_rows(
  distance_R1,
  distance_R7
)


# ------------------------------------------------------------
# 4. Assign distance bins
# ------------------------------------------------------------

distance_all <- distance_all %>%
  dplyr::filter(
    Distance >= x_min,
    Distance < x_max
  ) %>%
  dplyr::mutate(
    Bin_index = findInterval(
      Distance,
      bin_breaks
    ),
    Bin_center = bin_centers[Bin_index]
  )


# ------------------------------------------------------------
# 5. Count cells by sample and bin
# ------------------------------------------------------------

hist_counts <- dplyr::count(
  distance_all,
  Sample,
  CellType,
  Bin_center,
  name = "N_cells"
)

# Include bins without cells.
all_bins <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  CellType = cell_types_hist,
  Bin_center = bin_centers
)

hist_counts <- dplyr::left_join(
  all_bins,
  hist_counts,
  by = c(
    "Sample",
    "CellType",
    "Bin_center"
  )
)

hist_counts$N_cells[
  is.na(hist_counts$N_cells)
] <- 0L


# ------------------------------------------------------------
# 6. Average biological replicates
# ------------------------------------------------------------

hist_average <- hist_counts %>%
  dplyr::group_by(
    CellType,
    Bin_center
  ) %>%
  dplyr::summarise(
    Mean_cells = mean(N_cells),
    SD_cells = sd(N_cells),
    .groups = "drop"
  )

hist_average$CellType <- factor(
  hist_average$CellType,
  levels = cell_types_hist
)


# ------------------------------------------------------------
# 7. Generate panel B
# ------------------------------------------------------------

p_spatial_histograms <- ggplot(
  hist_average,
  aes(
    x = Bin_center,
    y = Mean_cells,
    fill = CellType
  )
) +
  geom_col(
    width = bin_width,
    color = NA
  ) +
  geom_vline(
    xintercept = 0,
    color = "red",
    linewidth = 0.5
  ) +
  facet_grid(
    CellType ~ .,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = cell_colors_hist
  ) +
  scale_x_continuous(
    breaks = seq(-3000, 2000, 500)
  ) +
  coord_cartesian(
    xlim = c(x_min, x_max)
  ) +
  labs(
    title = "Spatial distribution of ICA, ICB and PC",
    subtitle = "Mean of two biological replicates",
    x = "Signed distance from reference (µm)",
    y = "Mean number of cells / 100 µm"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    axis.text.x = element_text(
      size = 9
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    panel.spacing = grid::unit(
      1,
      "lines"
    )
  )

print(p_spatial_histograms)


# ------------------------------------------------------------
# 8. Export panel B and numerical results
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_ICA_ICB_PC_Spatial_Distribution.svg"
  ),
  plot = p_spatial_histograms,
  device = svglite::svglite,
  width = 10,
  height = 10,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_ICA_ICB_PC_Spatial_Distribution.png"
  ),
  plot = p_spatial_histograms,
  device = "png",
  width = 10,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white"
)

write.csv(
  hist_counts,
  file.path(
    out_dir,
    "Xenium_Spatial_Distribution_PerSample.csv"
  ),
  row.names = FALSE
)

write.csv(
  hist_average,
  file.path(
    out_dir,
    "Xenium_Spatial_Distribution_Mean_SD.csv"
  ),
  row.names = FALSE
)


# ============================================================
# RECORD SOFTWARE VERSIONS
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)
