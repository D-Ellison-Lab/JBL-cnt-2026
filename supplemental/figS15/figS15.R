# Supplemental Figure 15.
# Regional distribution and pseudospatial expression
#
# Run from supplemental/figS15/.
# Data access: ../../fig5/README.md.
# GEO accession: GSE334656.
#
# Required annotation files in ../../fig5/data/:
# region1_distal_annotation_JASN2026.csv
# region7_distal_annotation_JASN2026.csv
#
# Use distal_subclass and region directly.
# Both samples follow the same workflow.
# S15A: per-sample regional percentages, averaged with equal weights.
# S15B: original Xenium counts, shared genes, Monocle3 PCA/UMAP/graph,
# DCT2 root, 150 pseudotime positions and smooth.spline(df = 3).

# ============================================================================
# SETUP
# ============================================================================

packages <- c(
  "Seurat",
  "dplyr",
  "ggplot2",
  "tidyr",
  "digest",
  "monocle3",
  "Matrix",
  "igraph",
  "ComplexHeatmap",
  "circlize",
  "RColorBrewer",
  "SummarizedExperiment",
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
library(monocle3)
library(ComplexHeatmap)
library(grid)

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

# ============================================================================
# LOAD GEO COUNTS AND FIGURE 5 ANNOTATIONS
# ============================================================================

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

# Retain the required spatial metadata and original Xenium counts.
# Match annotation cell IDs and centroids to the GEO objects.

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

  d <- d[labeled, , drop = FALSE]

  counts <- GetAssayData(
    obj,
    assay = "Xenium",
    layer = "counts"
  )[, d$cell_id, drop = FALSE]

  rownames(d) <- d$cell_id

  rm(obj)
  invisible(gc())

  list(
    metadata = d,
    counts = counts
  )
}

samples <- setNames(
  lapply(
    seq_len(nrow(inputs)),
    function(i) read_sample(inputs[i, ])
  ),
  inputs$sample
)
    
# ============================================================================
# PANEL A: REGIONAL DISTRIBUTION
# ============================================================================
# Calculate percentages separately for each sample.
# Final percentages are the mean of the two biological replicates.

cell_types <- c(
  "DCT1", "DCT2", "CNT1", "CNTt",
  "CNT2", "PC", "ICA", "ICB"
)

cell_colors <- c(
  DCT1 = "#5CAE8B",
  DCT2 = "#C85C43",
  CNT1 = "#56B4E9",
  CNTt = "#E4007C",
  CNT2 = "#2962FF",
  PC   = "#3A6380",
  ICA  = "#AD649F",
  ICB  = "#B8A65D"
)

# Preserve the original anatomical display labels.
regions <- c(
  "Cortex",
  "OSOM",
  "ISOM",
  "Inner medulla"
)

region_map <- c(
  cortex = "Cortex",
  outer_medulla = "OSOM",
  inner_medulla = "ISOM",
  papilla = "Inner medulla"
)


# ------------------------------------------------------------
# Harmonize labels within the analysis table
# ------------------------------------------------------------

harmonize_type <- function(x) {

  x <- trimws(as.character(x))
  out <- rep(NA_character_, length(x))

  for (type in c(
    "DCT1", "DCT2",
    "CNT1", "CNTt", "CNT2",
    "ICA", "ICB"
  )) {

    pattern <- paste0("^", type, "($|[-_. ])")

    out[
      !is.na(x) & grepl(pattern, x)
    ] <- type
  }

  # Combine PC and CD labels
  out[
    !is.na(x) &
      grepl("^(PC|CD)($|[-_. ])", x)
  ] <- "PC"

  return(out)
}


# ------------------------------------------------------------
# Extract each sample
# ------------------------------------------------------------

extract_sample <- function(
    object,
    sample_name,
    annotation_col
) {

  md <- object

  stopifnot(
    annotation_col %in% colnames(md),
    "region" %in% colnames(md)
  )

  df <- data.frame(
    Sample = sample_name,
    Original_type = as.character(md[[annotation_col]]),
    Original_region = as.character(md$region),
    stringsAsFactors = FALSE
  )

  df$CellType <- harmonize_type(df$Original_type)

  n_fat <- sum(
    df$Original_region == "fat",
    na.rm = TRUE
  )

  df <- df %>%
    filter(
      !is.na(Original_region),
      Original_region != "fat"
    )

  unknown_regions <- setdiff(
    unique(df$Original_region),
    names(region_map)
  )

  if (length(unknown_regions) > 0) {
    stop(
      sample_name,
      ": unknown anatomical regions: ",
      paste(unknown_regions, collapse = ", ")
    )
  }

  df$Compartment <- unname(
    region_map[df$Original_region]
  )

  df <- df %>%
    filter(
      !is.na(CellType),
      !is.na(Compartment)
    )

  df$CellType <- factor(
    df$CellType,
    levels = cell_types
  )

  df$Compartment <- factor(
    df$Compartment,
    levels = regions
  )

  cat("\n======================================\n")
  cat("SAMPLE:", sample_name, "\n")
  cat("======================================\n")

  cat("\nFat cells excluded:", n_fat, "\n")

  cat("\nFinal anatomical distribution:\n")
  print(table(df$Compartment))

  cat("\nCell types:\n")
  print(table(df$CellType))

  return(df)
}

df_R1 <- extract_sample(
  samples$Region1$metadata,
  "Region1",
  "distal_subclass"
)

df_R7 <- extract_sample(
  samples$Region7$metadata,
  "Region7",
  "distal_subclass"
)

df_all <- dplyr::bind_rows(df_R1, df_R7)

stopifnot(
  is.data.frame(df_all),
  all(c(
    "Sample",
    "CellType",
    "Compartment"
  ) %in% colnames(df_all))
)


# ------------------------------------------------------------
# Count cells by sample, cell type and anatomical region
# ------------------------------------------------------------

cell_counts <- dplyr::count(
  df_all,
  Sample,
  CellType,
  Compartment,
  name = "N_cells"
)

# Include combinations with zero cells.
all_combinations <- tidyr::expand_grid(
  Sample = c("Region1", "Region7"),
  CellType = cell_types,
  Compartment = regions
)

cell_counts <- dplyr::left_join(
  all_combinations,
  cell_counts,
  by = c("Sample", "CellType", "Compartment")
)

cell_counts$N_cells <- dplyr::coalesce(
  cell_counts$N_cells,
  0L
)

print(cell_counts, n = Inf)


# ------------------------------------------------------------
# Calculate percentages within each cell type
# ------------------------------------------------------------

sample_percentages <- cell_counts %>%
  group_by(Sample, CellType) %>%
  mutate(
    Total_type = sum(N_cells),
    Percent = ifelse(
      Total_type > 0,
      100 * N_cells / Total_type,
      NA_real_
    )
  ) %>%
  ungroup()

if (any(sample_percentages$Total_type == 0)) {

  print(
    sample_percentages %>%
      filter(Total_type == 0) %>%
      distinct(Sample, CellType)
  )

  stop(
    "One or more populations are absent ",
    "from at least one sample. Check annotations."
  )
}


# ------------------------------------------------------------
# Mean and SD across biological replicates
# ------------------------------------------------------------

average_percentages <- sample_percentages %>%
  group_by(CellType, Compartment) %>%
  summarise(
    Mean = mean(Percent),
    SD = sd(Percent),
    n_replicates = n(),
    .groups = "drop"
  ) %>%
  mutate(
    CellType = factor(
      CellType,
      levels = cell_types
    ),
    Compartment = factor(
      Compartment,
      levels = regions
    )
  )

cat("\nAVERAGE DISTRIBUTION (%)\n")
print(average_percentages, n = Inf)


# ------------------------------------------------------------
# Generate the original regional-distribution plot
# ------------------------------------------------------------

p_distribution_combined <- ggplot(
  average_percentages,
  aes(
    x = Compartment,
    y = Mean,
    fill = CellType
  )
) +
  geom_col(
    width = 0.8,
    color = NA
  ) +
  facet_wrap(
    ~ CellType,
    ncol = 2
  ) +
  scale_fill_manual(
    values = cell_colors
  ) +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.05))
  ) +
  coord_cartesian(
    ylim = c(0, 100)
  ) +
  labs(
    title = "Anatomical distribution of distal nephron cell types",
    subtitle = "Mean of two biological replicates",
    x = NULL,
    y = "Percent of each cell type"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      color = "black",
      size = 10
    ),
    axis.text.y = element_text(
      color = "black",
      size = 9
    ),
    axis.title.y = element_text(
      size = 14
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    panel.spacing = grid::unit(
      1.2,
      "lines"
    )
  )

print(p_distribution_combined)


# ------------------------------------------------------------
# Show both biological replicates
# ------------------------------------------------------------

p_distribution_replicates <- p_distribution_combined +
  geom_point(
    data = sample_percentages,
    aes(
      x = Compartment,
      y = Percent
    ),
    inherit.aes = FALSE,
    position = position_jitter(
      width = 0.07,
      height = 0,
      seed = 123
    ),
    size = 1.6,
    color = "black",
    alpha = 0.7
  )

print(p_distribution_replicates)


# ------------------------------------------------------------
# Export panel A and its numerical results
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_Anatomical_Distribution_Combined.svg"
  ),
  plot = p_distribution_combined,
  device = svglite::svglite,
  width = 9,
  height = 12,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    out_dir,
    "Xenium_Anatomical_Distribution_Replicates.svg"
  ),
  plot = p_distribution_replicates,
  device = svglite::svglite,
  width = 9,
  height = 12,
  units = "in",
  bg = "white"
)

write.csv(
  sample_percentages,
  file.path(
    out_dir,
    "Xenium_Anatomical_Distribution_PerSample.csv"
  ),
  row.names = FALSE
)

write.csv(
  average_percentages,
  file.path(
    out_dir,
    "Xenium_Anatomical_Distribution_Mean_SD.csv"
  ),
  row.names = FALSE
)


    
# ============================================================
# PANEL B: PREPARE THE TWO CORTICAL SAMPLES
# ============================================================

# Use the existing annotations in temporary cortical subsets.
# No subclass.CNT, legacy annotation or sample_id columns are added.
# Seurat's standard orig.ident records the project/sample on creation.

celltypes_CNT <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

cortex <- lapply(samples, function(sample) {

  md <- sample$metadata

  md$distal_subclass[
    md$distal_subclass %in% c("PC-C", "PC-M", "CD")
  ] <- "PC-CD"

  md <- md[
    md$region == "cortex" &
      md$distal_subclass %in% celltypes_CNT,
    ,
    drop = FALSE
  ]

  stopifnot(nrow(md) > 0)

  list(
    metadata = md,
    counts = sample$counts[, md$cell_id, drop = FALSE]
  )
})

shared_genes <- intersect(
  rownames(cortex$Region7$counts),
  rownames(cortex$Region1$counts)
)

stopifnot(length(shared_genes) > 0)

R7_cortex <- CreateSeuratObject(
  counts = cortex$Region7$counts[
    shared_genes, , drop = FALSE
  ],
  meta.data = cortex$Region7$metadata,
  assay = "Xenium",
  project = "Region7"
)

R1_cortex <- CreateSeuratObject(
  counts = cortex$Region1$counts[
    shared_genes, , drop = FALSE
  ],
  meta.data = cortex$Region1$metadata,
  assay = "Xenium",
  project = "Region1"
)

# ------------------------------------------------------------
# Merge cortical samples
# ------------------------------------------------------------

SO_CNT_cortex <- merge(
  x = R7_cortex,
  y = R1_cortex,
  add.cell.ids = c("R7", "R1"),
  project = "CNT_Cortex"
)

print(SO_CNT_cortex)

print(table(
  SO_CNT_cortex$orig.ident,
  SO_CNT_cortex$distal_subclass
))

# ------------------------------------------------------------
# Join Seurat v5 count layers
# ------------------------------------------------------------

cat("\nLayers before joining:\n")
print(Layers(SO_CNT_cortex[["Xenium"]]))

SO_CNT_cortex <- JoinLayers(
  object = SO_CNT_cortex,
  assay = "Xenium"
)

cat("\nLayers after joining:\n")
print(Layers(SO_CNT_cortex[["Xenium"]]))

counts_CNT <- GetAssayData(
  SO_CNT_cortex,
  assay = "Xenium",
  layer = "counts"
)

cat("\nCombined count matrix dimensions:\n")
print(dim(counts_CNT))

# ------------------------------------------------------------
# Create the Monocle3 object
# ------------------------------------------------------------

cell_metadata_CNT <- SO_CNT_cortex[[]][
  colnames(counts_CNT),
  ,
  drop = FALSE
]

gene_metadata_CNT <- data.frame(
  gene_short_name = rownames(counts_CNT),
  row.names = rownames(counts_CNT)
)

stopifnot(
  identical(
    rownames(cell_metadata_CNT),
    colnames(counts_CNT)
  )
)

cds_CNT_cortex <- new_cell_data_set(
  expression_data = counts_CNT,
  cell_metadata = cell_metadata_CNT,
  gene_metadata = gene_metadata_CNT
)

    
# ============================================================
# PANEL B: ORIGINAL MONOCLE3 WORKFLOW
# ============================================================

# Preserve the original preprocessing and trajectory parameters.

cds_CNT_cortex <- preprocess_cds(
  cds_CNT_cortex,
  num_dim = 30,
  method = "PCA",
  norm_method = "log"
)

set.seed(12345)

cds_CNT_cortex <- reduce_dimension(
  cds_CNT_cortex,
  reduction_method = "UMAP",
  preprocess_method = "PCA"
)


# ------------------------------------------------------------
# UMAP by cell type
# ------------------------------------------------------------

CNT_colors <- c(
  "DCT2" = "#E69F00",
  "CNT1" = "#B5A800",
  "CNTt" = "#28A745",
  "CNT2" = "#00B894",
  "PC-CD" = "#008DCC"
)

p_cortex_celltypes <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "distal_subclass",
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  cell_size = 0.6
) +
  scale_color_manual(
    values = CNT_colors
  ) +
  ggtitle(
    "Cortical distal nephron - Combined samples"
  )

print(p_cortex_celltypes)
   
    
# ------------------------------------------------------------
# UMAP by sample
# ------------------------------------------------------------

p_cortex_samples <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "orig.ident",
  show_trajectory_graph = FALSE,
  label_cell_groups = FALSE,
  cell_size = 0.6
) +
  ggtitle(
    "Cortical distal nephron - Region 7 vs Region 1"
  )

print(p_cortex_samples)


# ------------------------------------------------------------
# Unsupervised clustering and partition checks
# ------------------------------------------------------------

cds_CNT_cortex <- cluster_cells(
  cds_CNT_cortex,
  reduction_method = "UMAP"
)

cat("\n===== PARTITIONS BY CELL TYPE =====\n")

print(table(
  partition = partitions(cds_CNT_cortex),
  celltype = colData(cds_CNT_cortex)$distal_subclass
))

cat("\n===== PARTITIONS BY SAMPLE =====\n")

print(table(
  partition = partitions(cds_CNT_cortex),
  sample = colData(cds_CNT_cortex)$orig.ident
))


# ------------------------------------------------------------
# Learn the principal graph
# ------------------------------------------------------------

cds_CNT_cortex <- learn_graph(
  cds_CNT_cortex,
  use_partition = TRUE,
  close_loop = FALSE
)

stopifnot(
  !is.null(principal_graph(cds_CNT_cortex)[["UMAP"]]),
  !is.null(
    cds_CNT_cortex@principal_graph_aux[["UMAP"]]$
      pr_graph_cell_proj_closest_vertex
  )
)

p_CNT_graph <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "distal_subclass",
  show_trajectory_graph = TRUE,
  label_cell_groups = FALSE,
  label_leaves = TRUE,
  label_branch_points = TRUE,
  cell_size = 0.6,
  graph_label_size = 3
) +
  scale_color_manual(
    values = CNT_colors
  ) +
  ggtitle(
    "Cortical distal nephron - Principal graph"
  )

print(p_CNT_graph)
    
# ------------------------------------------------------------
# Identify the DCT2 root
# ------------------------------------------------------------

root_cells <- colnames(cds_CNT_cortex)[
  as.character(
    colData(cds_CNT_cortex)$distal_subclass
  ) == "DCT2"
]

stopifnot(length(root_cells) > 0)

closest_vertex <- as.matrix(
  cds_CNT_cortex@principal_graph_aux[["UMAP"]]$
    pr_graph_cell_proj_closest_vertex
)

closest_vertex <- closest_vertex[
  colnames(cds_CNT_cortex),
  ,
  drop = FALSE
]

root_vertex <- names(
  which.max(
    table(closest_vertex[root_cells, 1])
  )
)

graph_nodes <- igraph::V(
  principal_graph(cds_CNT_cortex)[["UMAP"]]
)$name

root_DCT2 <- graph_nodes[
  as.integer(root_vertex)
]

stopifnot(
  length(root_DCT2) == 1,
  !is.na(root_DCT2)
)

cat("\nSelected DCT2 root node:", root_DCT2, "\n")


# ------------------------------------------------------------
# Calculate DCT2-rooted pseudotime
# ------------------------------------------------------------

cds_CNT_cortex <- order_cells(
  cds_CNT_cortex,
  reduction_method = "UMAP",
  root_pr_nodes = root_DCT2
)

p_CNT_pseudotime <- plot_cells(
  cds_CNT_cortex,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  cell_size = 0.6
) +
  ggtitle(
    "Cortical distal nephron - DCT2-rooted pseudotime"
  )

print(p_CNT_pseudotime)

CNT_pseudotime <- pseudotime(cds_CNT_cortex)

cat("\n===== PSEUDOTIME SUMMARY =====\n")
print(summary(CNT_pseudotime))


# ------------------------------------------------------------
# Keep pseudotime in a separate analysis table
# ------------------------------------------------------------

CNT_pseudotime_df <- data.frame(
  cell_id = colnames(cds_CNT_cortex),
  pseudotime = as.numeric(
    CNT_pseudotime[colnames(cds_CNT_cortex)]
  ),
  distal_subclass = as.character(
    colData(cds_CNT_cortex)$distal_subclass
  ),
  orig.ident = as.character(
    colData(cds_CNT_cortex)$orig.ident
  )
)

cat("\n===== FINITE PSEUDOTIME BY SAMPLE =====\n")

print(table(
  sample = CNT_pseudotime_df$orig.ident,
  finite = is.finite(CNT_pseudotime_df$pseudotime)
))

CNT_pseudotime_summary <- CNT_pseudotime_df %>%
  group_by(orig.ident, distal_subclass) %>%
  summarise(
    n_total = n(),
    n_finite = sum(is.finite(pseudotime)),
    median_pseudotime = if (any(is.finite(pseudotime))) {
      median(pseudotime[is.finite(pseudotime)])
    } else {
      NA_real_
    },
    mean_pseudotime = if (any(is.finite(pseudotime))) {
      mean(pseudotime[is.finite(pseudotime)])
    } else {
      NA_real_
    },
    .groups = "drop"
  )

print(CNT_pseudotime_summary)


# ------------------------------------------------------------
# Pseudotime distribution by cell type and sample
# ------------------------------------------------------------

p_CNT_boxplot <- CNT_pseudotime_df %>%
  filter(is.finite(pseudotime)) %>%
  mutate(
    distal_subclass = factor(
      distal_subclass,
      levels = celltypes_CNT
    )
  ) %>%
  ggplot(
    aes(
      x = distal_subclass,
      y = pseudotime,
      fill = orig.ident
    )
  ) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.75
  ) +
  scale_fill_manual(
    values = c(
      "Region1" = "#F8766D",
      "Region7" = "#00BFC4"
    )
  ) +
  labs(
    title = "Pseudotime distribution by cell type and sample",
    x = "Cell type",
    y = "Pseudotime",
    fill = "Sample"
  ) +
  theme_classic(
    base_size = 14
  )

print(p_CNT_boxplot)


# ============================================================
# PANEL B: PSEUDOTIME-ORDERED EXPRESSION HEATMAPS
# ============================================================

Ca_genes <- c(
  "Slc8a1", "Calb1", "Trpv5", "Kl",
  "Vdr", "Pth1r", "Casr"
)

Na_genes <- c(
  "Slc12a3", "Scnn1a", "Scnn1b",
  "Scnn1g", "Nedd4l", "Nr3c2"
)

Water_genes <- c(
  "Aqp2", "Aqp3", "Aqp4", "Avpr2"
)

ordered_genes <- c(
  Ca_genes,
  Na_genes,
  Water_genes
)

cell_type_order <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

cell_type_colors <- c(
  "DCT2"  = "#C85C43",
  "CNT1"  = "#56B4E9",
  "CNTt"  = "#E4007C",
  "CNT2"  = "#2962FF",
  "PC-CD" = "#3A6380"
)


# ------------------------------------------------------------
# Extract shared pseudotime and current annotations
# ------------------------------------------------------------

stopifnot(exists("cds_CNT_cortex"))

pt <- monocle3::pseudotime(cds_CNT_cortex)

metadata <- as.data.frame(
  SummarizedExperiment::colData(cds_CNT_cortex)
)

metadata$cell_id <- rownames(metadata)

metadata$pseudotime <- as.numeric(
  pt[metadata$cell_id]
)

metadata$orig.ident <- as.character(
  metadata$orig.ident
)

metadata <- metadata %>%
  filter(
    is.finite(pseudotime),
    orig.ident %in% c("Region1", "Region7"),
    distal_subclass %in% cell_type_order
  )

cat("\n===== CELLS WITH VALID PSEUDOTIME =====\n")

print(table(
  metadata$orig.ident,
  metadata$distal_subclass
))

stopifnot(
  all(c("Region1", "Region7") %in% metadata$orig.ident)
)


# ------------------------------------------------------------
# Verify that genes are present in both panels
# ------------------------------------------------------------

# Do not treat genes absent from a Xenium panel as zero.

stopifnot(exists("shared_genes"))

genes_present <- ordered_genes[
  ordered_genes %in% rownames(cds_CNT_cortex) &
    ordered_genes %in% shared_genes
]

genes_missing <- setdiff(
  ordered_genes,
  genes_present
)

cat("\nGenes present in both samples:\n")
print(genes_present)

cat("\nMissing genes:\n")
print(genes_missing)

stopifnot(length(genes_present) >= 2)


# ------------------------------------------------------------
# Extract normalized expression
# ------------------------------------------------------------

expr_matrix <- monocle3::normalized_counts(
  cds_CNT_cortex,
  norm_method = "log"
)[
  genes_present,
  metadata$cell_id,
  drop = FALSE
]

expr_matrix <- as.matrix(expr_matrix)

stopifnot(
  identical(
    colnames(expr_matrix),
    metadata$cell_id
  )
)


# ------------------------------------------------------------
# Define the common pseudotime grid
# ------------------------------------------------------------

# Use the overlapping pseudotime range.
# Quantiles reduce the influence of extreme values.

pt_ranges <- lapply(
  c("Region1", "Region7"),
  function(s) {
    quantile(
      metadata$pseudotime[metadata$orig.ident == s],
      probs = c(0.01, 0.99),
      names = FALSE
    )
  }
)

pt_min <- max(
  vapply(pt_ranges, function(x) x[1], numeric(1))
)

pt_max <- min(
  vapply(pt_ranges, function(x) x[2], numeric(1))
)

stopifnot(
  is.finite(pt_min),
  is.finite(pt_max),
  pt_max > pt_min
)

n_bins <- 150

pt_grid <- seq(
  pt_min,
  pt_max,
  length.out = n_bins
)

cat("\nShared pseudotime range:\n")
print(c(pt_min, pt_max))


# ------------------------------------------------------------
# Fit expression curves separately for each sample
# ------------------------------------------------------------

smooth_df <- 3

smooth_sample <- function(sample_name) {

  sample_meta <- metadata %>%
    filter(
      orig.ident == sample_name,
      pseudotime >= pt_min,
      pseudotime <= pt_max
    ) %>%
    arrange(pseudotime)

  x <- sample_meta$pseudotime
  cells <- sample_meta$cell_id

  if (length(cells) < 30) {
    stop(paste("Too few cells in", sample_name))
  }

  result <- matrix(
    NA_real_,
    nrow = length(genes_present),
    ncol = n_bins,
    dimnames = list(
      genes_present,
      paste0("Bin_", seq_len(n_bins))
    )
  )

  for (gene in genes_present) {

    y <- as.numeric(expr_matrix[gene, cells])

    if (
      length(unique(x)) < 5 ||
      !is.finite(sd(y)) ||
      sd(y) < 1e-8
    ) {
      next
    }

    fit <- tryCatch(
      stats::smooth.spline(
        x = x,
        y = y,
        df = smooth_df
      ),
      error = function(e) NULL
    )

    if (is.null(fit)) next

    result[gene, ] <- predict(
      fit,
      x = pt_grid
    )$y
  }

  return(result)
}

profile_R1 <- smooth_sample("Region1")
profile_R7 <- smooth_sample("Region7")

# Only retain genes modeled in both samples.
valid_genes <- genes_present[
  rowSums(
    is.finite(profile_R1[genes_present, , drop = FALSE])
  ) == n_bins &
    rowSums(
      is.finite(profile_R7[genes_present, , drop = FALSE])
    ) == n_bins
]

profile_R1 <- profile_R1[
  valid_genes, , drop = FALSE
]

profile_R7 <- profile_R7[
  valid_genes, , drop = FALSE
]

stopifnot(length(valid_genes) >= 2)


# ------------------------------------------------------------
# Combine profiles with equal sample weights
# ------------------------------------------------------------

profile_combined <- (
  profile_R1 + profile_R7
) / 2


    
    
    

# ------------------------------------------------------------
# Standardize using a common z-score scale
# ------------------------------------------------------------

# Derive mean and SD from the combined expression profile.
# Apply identical parameters to all three profiles.

gene_means <- rowMeans(profile_combined)

gene_sds <- apply(
  profile_combined,
  1,
  sd
)

keep <- is.finite(gene_sds) & gene_sds > 1e-8

profile_R1 <- profile_R1[keep, , drop = FALSE]
profile_R7 <- profile_R7[keep, , drop = FALSE]
profile_combined <- profile_combined[keep, , drop = FALSE]

gene_means <- gene_means[keep]
gene_sds <- gene_sds[keep]

stopifnot(nrow(profile_combined) >= 2)

make_zscore <- function(mat) {

  z <- sweep(mat, 1, gene_means, "-")
  z <- sweep(z, 1, gene_sds, "/")

  pmax(pmin(z, 2), -2)
}

z_R1 <- make_zscore(profile_R1)
z_R7 <- make_zscore(profile_R7)
z_combined <- make_zscore(profile_combined)


# ------------------------------------------------------------
# Gene groups
# ------------------------------------------------------------

row_group <- dplyr::case_when(
  rownames(z_combined) %in% Ca_genes ~
    "Calcium transport",
  rownames(z_combined) %in% Na_genes ~
    "Sodium/Potassium transport",
  rownames(z_combined) %in% Water_genes ~
    "Water transport"
)

row_group <- factor(
  row_group,
  levels = c(
    "Calcium transport",
    "Sodium/Potassium transport",
    "Water transport"
  )
)


# ------------------------------------------------------------
# Cell-type annotation for the sample-level heatmaps
# ------------------------------------------------------------

# Find the dominant identity among the 40 nearest cells
# from each sample at each pseudotime position.

get_annotation <- function(sample_names) {

  result <- character(length(pt_grid))

  for (i in seq_along(pt_grid)) {

    selected_types <- character()

    for (s in sample_names) {

      m <- metadata[
        metadata$orig.ident == s,
        ,
        drop = FALSE
      ]

      distances <- abs(
        m$pseudotime - pt_grid[i]
      )

      idx <- head(
        order(distances),
        40
      )

      selected_types <- c(
        selected_types,
        m$distal_subclass[idx]
      )
    }

    counts <- table(
      factor(
        selected_types,
        levels = cell_type_order
      )
    )

    result[i] <- names(which.max(counts))
  }

  factor(
    result,
    levels = cell_type_order
  )
}

annotation_R1 <- get_annotation("Region1")
annotation_R7 <- get_annotation("Region7")

annotation_combined <- get_annotation(
  c("Region1", "Region7")
)


# ------------------------------------------------------------
# Original heatmap colors
# ------------------------------------------------------------

col_fun <- circlize::colorRamp2(
  seq(-2, 2, length.out = 11),
  rev(RColorBrewer::brewer.pal(11, "Spectral"))
)


# ------------------------------------------------------------
# Original heatmap function
# ------------------------------------------------------------

make_heatmap <- function(mat, annotation, title) {

  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    Cell_type = annotation,
    col = list(
      Cell_type = cell_type_colors
    ),
    show_annotation_name = FALSE,
    simple_anno_size = grid::unit(3, "mm")
  )

  ComplexHeatmap::Heatmap(
    mat,
    name = "Z-score",
    col = col_fun,
    top_annotation = top_ha,
    row_split = row_group,
    row_gap = grid::unit(2.5, "mm"),
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_side = "right",
    row_names_gp = grid::gpar(
      fontsize = 11,
      fontface = "italic"
    ),
    show_column_names = FALSE,
    row_title_side = "left",
    row_title_rot = 90,
    row_title_gp = grid::gpar(
      fontsize = 11,
      fontface = "bold"
    ),
    column_title = title,
    column_title_gp = grid::gpar(
      fontsize = 12,
      fontface = "bold"
    ),
    heatmap_legend_param = list(
      title = "Z-score",
      at = c(-2, -1, 0, 1, 2)
    ),
    use_raster = FALSE,
    rect_gp = grid::gpar(col = NA),
    border = TRUE
  )
}


# ------------------------------------------------------------
# Create and display the original three heatmaps
# ------------------------------------------------------------

ht_R1 <- make_heatmap(
  z_R1,
  annotation_R1,
  "Region 1 | DCT2 --> PC-CD"
)

ht_R7 <- make_heatmap(
  z_R7,
  annotation_R7,
  "Region 7 | DCT2 --> PC-CD"
)

ht_combined <- make_heatmap(
  z_combined,
  annotation_combined,
  "Combined samples | DCT2 --> PC-CD"
)

ComplexHeatmap::draw(
  ht_R1,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

ComplexHeatmap::draw(
  ht_R7,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

ComplexHeatmap::draw(
  ht_combined,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)


# ------------------------------------------------------------
# Optional comparison before z-score scaling
# ------------------------------------------------------------

profile_difference <- profile_R7 - profile_R1

cat("\n===== PROFILE DIMENSIONS =====\n")
print(dim(profile_R1))
print(dim(profile_R7))
print(dim(profile_combined))


# ------------------------------------------------------------
# Export heatmaps
# ------------------------------------------------------------

# Use the platform's default bitmap device instead of forcing Cairo.
# Preserve the original dimensions and 600-dpi resolution.

save_heatmap_png <- function(ht, filename) {

  png(
    filename = file.path(out_dir, filename),
    width = 10,
    height = 8,
    units = "in",
    res = 600,
    type = getOption("bitmapType")
  )

  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )

  dev.off()

  cat("Saved:", file.path(out_dir, filename), "\n")
}

save_heatmap_pdf <- function(ht, filename) {

  pdf(
    file = file.path(out_dir, filename),
    width = 10,
    height = 6,
    useDingbats = FALSE
  )

  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )

  dev.off()

  cat("Saved:", file.path(out_dir, filename), "\n")
}

save_heatmap_png(
  ht_R1,
  "Figure_Cortex_Pseudotime_Region1.png"
)

save_heatmap_png(
  ht_R7,
  "Figure_Cortex_Pseudotime_Region7.png"
)

save_heatmap_png(
  ht_combined,
  "Figure_Cortex_Pseudotime_Combined.png"
)

save_heatmap_pdf(
  ht_R1,
  "Figure_Cortex_Pseudotime_Region1.pdf"
)

save_heatmap_pdf(
  ht_R7,
  "Figure_Cortex_Pseudotime_Region7.pdf"
)

save_heatmap_pdf(
  ht_combined,
  "Figure_Cortex_Pseudotime_Combined.pdf"
)


# ============================================================
# PANEL B: FINAL COMBINED CELL-TYPE ANNOTATION BAR
# ============================================================

# Use the same pseudotime axis as the heatmap.
# Assign the closest real cell in the combined dataset
# to each of the 150 pseudotime positions.

cell_type_order <- c(
  "DCT2", "CNT1", "CNTt", "CNT2", "PC-CD"
)

cell_type_colors <- c(
  "DCT2"  = "#C85C43",
  "CNT1"  = "#56B4E9",
  "CNTt"  = "#E4007C",
  "CNT2"  = "#2962FF",
  "PC-CD" = "#3A6380"
)

annotation_cells <- character(length(pt_grid))

for (i in seq_along(pt_grid)) {

  distances <- abs(
    metadata$pseudotime - pt_grid[i]
  )

  annotation_cells[i] <- metadata$cell_id[
    which.min(distances)
  ]
}

cell_type_lines <- factor(
  metadata$distal_subclass[
    match(annotation_cells, metadata$cell_id)
  ],
  levels = cell_type_order
)

stopifnot(
  length(cell_type_lines) == ncol(z_combined)
)

top_ha_lines <- HeatmapAnnotation(
  Cell_type = cell_type_lines,
  col = list(
    Cell_type = cell_type_colors
  ),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3, "mm")
)

ht_combined_lines <- make_heatmap(
  z_combined,
  cell_type_lines,
  "Combined samples | DCT2 --> PC-CD"
)

ComplexHeatmap::draw(
  ht_combined_lines,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

# Export the final combined heatmap with the nearest-cell annotation bar.
save_heatmap_png(
  ht_combined_lines,
  "Figure_S15B_Combined.png"
)

save_heatmap_pdf(
  ht_combined_lines,
  "Figure_S15B_Combined.pdf"
)


# ============================================================
# RECORD SOFTWARE VERSIONS
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "sessionInfo.txt")
)


  
