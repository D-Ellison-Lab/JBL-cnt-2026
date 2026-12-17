# Figure 5A–C and Figure S14A: mouse Xenium spatial analysis

This section reproduces mouse kidney Xenium spatial maps and cortical heterotypic-neighbor heatmaps using `fig5_A-C_xenium.R`.

The public data are available under [GEO GSE334656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656) and are associated with Bahena-Lopez et al., JASN 2026 ([DOI: 10.1681/ASN.0000001290](https://doi.org/10.1681/ASN.0000001290)).

Spatial mapping was adapted from the [TAL spatial-analysis workflow](https://github.com/usckrc/TAL_spatial_analysis) by Jonathan W. Nelson and colleagues.

## Required input files

Place these three CSV files in `fig5/data/`:

- `region1_distal_annotation_JASN2026.csv`
- `region7_distal_annotation_JASN2026.csv`
- `region1_cortical_selection_JASN2026.csv`

The script automatically downloads the following public RDS files into the working directory’s `data/` folder when they are missing:

- `GSM9792808_xso_sample_a.rds`
- `GSM10012817_xso_083026_sample_b.rds`

The public RDS files total approximately 9.76 GB. The script verifies their file sizes and SHA-256 checksums before loading them.

The original QS objects are not required to run this analysis.

## Software requirements

Required R packages:

```r
install.packages(c(
  "Seurat", "dplyr", "ggplot2", "sf",
  "sp", "dbscan", "svglite", "digest"
))
```

The validated execution used R 4.5.2, Seurat 5.5.1, and SeuratObject 5.4.0.

## Run the analysis

Starting from the repository root, run:

```r
setwd("fig5")
source("fig5_A-C_xenium.R")
```

If your working directory is already `fig5`, run only the `source()` command.

The script writes figures and analysis outputs to `fig5/figures/`.

## Analysis notes

Sample 2 (GSM10012817; Region 7) was processed using the same cortical cell-selection and spatial-neighbor analysis workflow as Sample 1 (GSM9792808; Region 1).

The neighbor analysis uses a 20-µm centroid-distance radius and includes cortical DCT2, CNT1, CNTt, CNT2, and principal collecting-duct cells. Self and same-type neighbors are excluded. Heterotypic counts are row-normalized within each sample, and the two replicate fraction matrices are averaged with equal weight.

The original anatomical annotations define the cortical mask. The rectangular selection is used for spatial visualization and does not define the cortical population used for neighbor analysis.

## Validation

Both complete public RDS files were successfully loaded in R. All 155,070 Region 1 annotation IDs and all 22,784 Region 7 annotation IDs matched their corresponding samples.

The final neighbor counts and fraction matrices matched the original-input validation exactly. All 155,070 mapped polygon geometries matched the original local segmentation.

The original segmentation contains 64 geometries flagged as invalid by `sf`; none intersects the selected zoom. These geometries were retained. Neighbor calculations use centroids.
