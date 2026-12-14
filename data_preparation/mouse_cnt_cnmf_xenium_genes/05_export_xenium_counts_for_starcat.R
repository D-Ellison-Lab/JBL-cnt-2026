# Step 5. Export Xenium counts (reference genes) for starCAT projection of the K = 6 programs
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Run once per Xenium sample: xenium_qs = data/xen_obj.qs (sample 1, folder cnmf/xenium_projection) and
# data/xen_obj2.qs (sample 2, folder cnmf/xenium_projection2).


# ============================================================================
# Settings
# ============================================================================

params <- list(
  xenium_qs = "data/xen_obj.qs",
  cnmf_analysis_dir = "cnmf/xenium_genes/results/xenium_cnmf",
  k = 6,
  density_threshold = 0.1,
  python_exe = "python",
  run_projection = TRUE,
  broad_annotation_col = NULL,
  cnt_candidate_labels = c(),
  min_dominance_margin = 0.15
)

# ============================================================================
# Projection to Xenium
# ============================================================================

knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = FALSE,
  fig.align = "center",
  out.width = "100%",
  dpi = 150
)

options(stringsAsFactors = FALSE)

required_r_pkgs <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "qs",
  "here",
  "dplyr",
  "tidyr",
  "ggplot2",
  "patchwork",
  "knitr"
)

missing_r_pkgs <- required_r_pkgs[
  !vapply(required_r_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_r_pkgs) > 0) {
  stop(
    "Install these R packages before knitting: ",
    paste(missing_r_pkgs, collapse = ", ")
  )
}

state_program_map <- c(
  "cNMF_Prog1" = "CNTt-like",
  "cNMF_Prog2" = "CNT1-like",
  "cNMF_Prog3" = "CNT2-like"
)

state_colors <- c(
  "CNT1-like" = "#3B82F6",
  "CNTt-like" = "#10B981",
  "CNT2-like" = "#F97316",
  "Mixed/uncertain" = "#9CA3AF",
  "Outside candidate compartment" = "#D1D5DB"
)

program_colors <- c(
  "cNMF_Prog1" = "#10B981",
  "cNMF_Prog2" = "#3B82F6",
  "cNMF_Prog3" = "#F97316",
  "cNMF_Prog4" = "#8B5CF6",
  "cNMF_Prog5" = "#EC4899",
  "cNMF_Prog6" = "#64748B"
)

dt_tag <- gsub("\\.", "_", as.character(params$density_threshold))

# ============================================================================
# Projection to Xenium
# ============================================================================

xenium_file <- here::here(params$xenium_qs)

if (!file.exists(xenium_file)) {
  stop("Xenium object not found: ", xenium_file)
}

xen_obj <- qs::qread(xenium_file)

xen_obj

# ============================================================================
# Projection to Xenium
# ============================================================================

cnmf_dir <- here::here(params$cnmf_analysis_dir)

if (!dir.exists(cnmf_dir)) {
  stop("cNMF analysis directory not found: ", cnmf_dir)
}

exact_ref_name <- paste0(
  "xenium_cnmf.starcat_spectra.k_",
  params$k,
  ".dt_",
  dt_tag,
  ".txt"
)

reference_file <- file.path(
  cnmf_dir,
  exact_ref_name
)

if (!file.exists(reference_file)) {

  ref_candidates <- list.files(
    cnmf_dir,
    pattern = paste0(
      "starcat_spectra\\.k_",
      params$k,
      ".*\\.txt$"
    ),
    full.names = TRUE,
    recursive = TRUE
  )

  if (length(ref_candidates) != 1) {
    stop(
      "Could not uniquely identify the starCAT reference. Candidates found: ",
      paste(ref_candidates, collapse = "\n")
    )
  }

  reference_file <- ref_candidates[[1]]
}

reference_file

# ============================================================================
# Projection to Xenium
# ============================================================================

reference_spectra <- utils::read.delim(
  reference_file,
  row.names = 1,
  check.names = FALSE
)

reference_summary <- data.frame(
  Metric = c(
    "Programs",
    "Reference genes"
  ),
  Value = c(
    nrow(reference_spectra),
    ncol(reference_spectra)
  )
)

knitr::kable(
  reference_summary,
  caption = "Fixed cNMF/starCAT reference"
)

rownames(reference_spectra)

# ============================================================================
# Projection to Xenium
# ============================================================================

xen_counts <- SeuratObject::LayerData(
  object = xen_obj,
  assay = "Xenium",
  layer = "counts"
)

reference_genes <- colnames(reference_spectra)
xenium_genes <- rownames(xen_counts)

projection_genes <- intersect(
  reference_genes,
  xenium_genes
)

missing_reference_genes <- setdiff(
  reference_genes,
  xenium_genes
)

gene_overlap_tbl <- data.frame(
  Metric = c(
    "Genes in cNMF reference",
    "Reference genes present in Xenium",
    "Reference genes missing from Xenium",
    "Reference genes retained (%)"
  ),
  Value = c(
    length(reference_genes),
    length(projection_genes),
    length(missing_reference_genes),
    round(
      100 * length(projection_genes) /
        length(reference_genes),
      2
    )
  )
)

knitr::kable(
  gene_overlap_tbl,
  caption = "Gene overlap between the fixed cNMF reference and Xenium"
)

# ============================================================================
# Projection to Xenium
# ============================================================================

projection_dir <- here::here(
  "cnmf",
  "xenium_projection"
)

dir.create(
  projection_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

xen_counts_projection <- xen_counts[
  projection_genes,
  ,
  drop = FALSE
]

matrix_file <- file.path(
  projection_dir,
  "xenium_counts.mtx"
)

barcode_file <- file.path(
  projection_dir,
  "barcodes.tsv"
)

gene_file <- file.path(
  projection_dir,
  "genes.tsv"
)

Matrix::writeMM(
  t(xen_counts_projection),
  file = matrix_file
)

utils::write.table(
  colnames(xen_counts_projection),
  file = barcode_file,
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

utils::write.table(
  rownames(xen_counts_projection),
  file = gene_file,
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

export_summary <- data.frame(
  Item = c(
    "Cells exported",
    "Genes exported",
    "Matrix orientation",
    "Projection directory"
  ),
  Value = c(
    ncol(xen_counts_projection),
    nrow(xen_counts_projection),
    "cells × genes",
    projection_dir
  )
)

knitr::kable(
  export_summary,
  caption = "Xenium data exported for fixed-program projection"
)
