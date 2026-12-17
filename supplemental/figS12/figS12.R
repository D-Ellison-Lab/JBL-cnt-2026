# Supplemental Figure 12. Regional distribution of distal tubule populations in Xenium sample 1
#
# This analysis uses the same public data and annotation file as Figure 5.
# See [`fig5/README.md`](../../fig5/README.md) for data-access instructions.
# The source data are from [GEO GSE334656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656)
# ([Bahena-Lopez et al., JASN 2026](https://doi.org/10.1681/ASN.0000001290)).
# Spatial mapping follows the approach used for Figure 5, adapted from the
# [TAL spatial-analysis workflow](https://github.com/usckrc/TAL_spatial_analysis).
#
# Required inputs: `GSM9792808_xso_sample_a.rds` and `region1_distal_annotation_JASN2026.csv`, both in `fig5/data/`.
# Only sample 1 (Region 1) is required for S12. 

# ============================================================================
# Setup
# ============================================================================

packages <- c("Seurat", "ggplot2", "sf", "sp", "patchwork", "digest")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
library(Seurat)
library(ggplot2)
library(sf)
set.seed(12345)
data_dir <- Sys.getenv("FIG5_DATA_DIR", unset = "../../fig5/data")
out_dir <- "figures"
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
save_panel <- function(p, name, width, height) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p,
         width = width, height = height, units = "in", dpi = 600, bg = "white")
}



# ============================================================================
# Load the public sample
# ============================================================================

geo_file <- "GSM9792808_xso_sample_a.rds"
geo_path <- file.path(data_dir, geo_file)
expected_bytes <- 5089791490
expected_sha256 <- "b7e1974ce1be9733216af3fbb308a71c58d75cc09cdead9e3c253f3a0ba62966"
annotation_path <- file.path(data_dir, "region1_distal_annotation_JASN2026.csv")
if (!file.exists(annotation_path)) stop("Missing Figure 5 annotation: ", annotation_path)
if (!file.exists(geo_path)) {
  options(timeout = max(86400, getOption("timeout")))
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9792nnn/",
                "GSM9792808/suppl/", geo_file)
  tmp <- paste0(geo_path, ".part")
  if (download.file(url, tmp, mode = "wb") != 0) stop("GEO download failed.")
  if (file.info(tmp)$size != expected_bytes) stop("Incomplete GEO download.")
  if (digest::digest(file = tmp, algo = "sha256") != expected_sha256)
    stop("Downloaded RDS checksum mismatch.")
  if (!file.rename(tmp, geo_path)) stop("Could not finalize the GEO download.")
}
stopifnot(file.info(geo_path)$size == expected_bytes)
observed_sha256 <- digest::digest(file = geo_path, algo = "sha256")
if (observed_sha256 != expected_sha256) stop("RDS checksum mismatch.")
XSO <- readRDS(geo_path)
stopifnot(inherits(XSO, "Seurat"), ncol(XSO) == 155070L,
          "SCT" %in% Assays(XSO), "umap" %in% Reductions(XSO))
ids <- colnames(XSO)
stopifnot(!anyDuplicated(ids), identical(ids, rownames(XSO[[]])),
          setequal(ids, rownames(Embeddings(XSO, "umap"))))
DefaultAssay(XSO) <- "SCT"
stopifnot("data" %in% Layers(XSO[["SCT"]]))

# ============================================================================
# Annotations and anatomical regions
# ============================================================================

ann <- read.csv(annotation_path, check.names = FALSE, stringsAsFactors = FALSE,
                colClasses = c(cell_id = "character"))
required <- c("cell_id", "group", "x_centroid", "y_centroid")
stopifnot(all(required %in% names(ann)), !anyNA(ann$cell_id),
          all(nzchar(ann$cell_id)), !anyDuplicated(ann$cell_id),
          setequal(ann$cell_id, ids))
ann <- ann[match(ids, ann$cell_id), , drop = FALSE]
md <- XSO[[]]
stopifnot(all(c("region", "x_centroid", "y_centroid") %in% names(md)))
for (v in c("x_centroid", "y_centroid")) {
  stopifnot(all(is.finite(ann[[v]])), all(is.finite(md[[v]])),
            max(abs(ann[[v]] - md[[v]])) < 1e-6)
}
celltype_cols <- c(DCT1 = "#5FAE8B", DCT2 = "#C85C43", CNT1 = "#56B4E9",
                  CNTt = "#E4007C", CNT2 = "#2962FF", "PC-CD" = "#3A6380",
                  ICA = "#B565A7", ICB = "#B8AA68", URO = "#8E7DBE",
                  other = "#D9D9D9")
cell_type <- ann$group
cell_type[is.na(cell_type) | cell_type %in% c("", "DOUBLET", "Doublet")] <- "other"
cell_type[cell_type %in% c("PC-C", "PC-M")] <- "PC-CD"
stopifnot(all(cell_type %in% names(celltype_cols)))
XSO$distal_type <- factor(cell_type, levels = names(celltype_cols))
# The public RDS uses these original anatomical labels throughout the full sample.
region_key <- c(cortex = "cortex", outer_medulla = "OSOM",
                inner_medulla = "ISOM", papilla = "inner_medulla", fat = "fat")
stopifnot(!anyNA(md$region), all(as.character(md$region) %in% names(region_key)))
region <- unname(region_key[as.character(md$region)])
region_cols <- c(cortex = "#4CAF50", OSOM = "#00BFC4", ISOM = "#3F51B5",
                 inner_medulla = "#9C27B0", fat = "#F06292")
region_labels <- c(cortex = "Cortex", OSOM = "OSOM", ISOM = "ISOM",
                   inner_medulla = "Inner Medulla", fat = "Fat")
XSO$anatomical_region <- factor(region, levels = names(region_cols))
print(table(XSO$distal_type))
print(table(XSO$anatomical_region))



# ============================================================================
# Segmentation and orientation
# ============================================================================

fov <- XSO@images[["fov"]]
if (is.null(fov) || !"segmentation" %in% names(fov@boundaries))
  stop("The public RDS must contain fov/segmentation.")
polygons <- fov@boundaries[["segmentation"]]@polygons
polygon_ids <- names(polygons)
if (is.null(polygon_ids) || any(!nzchar(polygon_ids)))
  polygon_ids <- vapply(polygons, function(p) p@ID, character(1))
stopifnot(!anyNA(polygon_ids), !anyDuplicated(polygon_ids))
ix <- match(ids, polygon_ids)
if (anyNA(ix)) stop("Some cells lack segmentation polygons.")
polygons <- polygons[ix]
stopifnot(all(vapply(polygons, inherits, logical(1), "Polygons")))
geom <- st_sfc(lapply(polygons, function(p) {
  st_as_sfc(sp::SpatialPolygons(list(p)))[[1]]
}), crs = sf::NA_crs_)
polys_sf <- st_sf(cell_id = ids, region = XSO$anatomical_region, geometry = geom)
# Original swap-XY followed by a 90-degree rotation is equivalent to (x, -y).
st_geometry(polys_sf) <- st_geometry(polys_sf) * matrix(c(1, 0, 0, -1), 2)
# UMAP and expression plots do not need spatial images or transcript molecules.
# Remove them only from the in-memory analysis copy to avoid old FOV slot issues.
XSO@images <- list()
rm(fov, polygons, geom)
invisible(gc())


# ============================================================================
# Panel A: annotated full-sample UMAP
# ============================================================================

p_A <- DimPlot(XSO, reduction = "umap", group.by = "distal_type",
               cols = celltype_cols, pt.size = 1.5, raster = TRUE,
               raster.dpi = c(1024, 1024)) +
  labs(title = "Xenium-Spatial dataset", color = "Distal cell type") +
  theme(plot.title = element_text(hjust = 0.5))
save_panel(p_A, "Figure_S12A_distal_umap", 8, 6)
p_A        


# ============================================================================
# Panel B: anatomical map
# ============================================================================

x_reference <- 3320.59
y_bottom <- unname(st_bbox(polys_sf)["ymin"])
scale_df <- data.frame(distance = seq(-3000, 3000, length.out = 500))
scale_df$x <- x_reference + scale_df$distance
scale_df$y <- y_bottom
line_sf <- st_as_sf(scale_df, coords = c("x", "y"), crs = st_crs(polys_sf))
ticks <- data.frame(distance = seq(-3000, 3000, by = 500))
ticks$x <- x_reference + ticks$distance
p_B <- ggplot() +
  geom_sf(data = polys_sf, aes(fill = region), color = NA) +
  scale_fill_manual(values = region_cols, breaks = names(region_cols),
                    labels = unname(region_labels), name = "Region", drop = FALSE) +
  geom_sf(data = line_sf, aes(color = distance), linewidth = 1.6) +
  scale_color_gradient2(low = "#2FA4A3", mid = "white", high = "#F2A51A",
                        midpoint = 0, limits = c(-3000, 3000),
                        breaks = seq(-3000, 3000, by = 1000),
                        name = expression("Distance (" * mu * "m)")) +
  annotate("point", x = x_reference, y = y_bottom, color = "red", size = 5) +
  geom_text(data = ticks, aes(x = x, label = distance), y = y_bottom - 120,
            size = 3, angle = 45, hjust = 1) +
  coord_sf(clip = "off") + theme_void() +
  theme(legend.position = "right", plot.margin = margin(10, 10, 45, 10))
save_panel(p_B, "Figure_S12B_anatomical_map", 8, 6)
p_B

# ============================================================
# Panel C: marker expression Dotplot
# ============================================================

 markers <- c("Slc12a3", "Egf", "Umod", "Trpm7", "Calb1", "Scnn1g",
             "Slc8a1", "Vdr", "Pth1r", "Kl", "Trpv5", "Aqp2", "Cav1",
             "Tbck", "Atp2b2", "Col26a1", "Aqp3", "Aqp4", "Slco4a1",
             "Slc4a1", "Slc26a4", "Upk1b")
stopifnot(all(markers %in% rownames(XSO[["SCT"]])))
Idents(XSO) <- "distal_type"
distal_levels <- setdiff(names(celltype_cols), "other")
p_C <- DotPlot(XSO, assay = "SCT", features = markers,
               idents = distal_levels, group.by = "distal_type",
               dot.scale = 8, dot.min = 0, scale.max = 100, scale.min = 0,
               col.min = -2.5, col.max = 2.5, cols = c("#E6E6E6", "darkblue")) +
  coord_flip() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Gene", y = "Distal cell type", title = "Distal tubule markers")
save_panel(p_C, "Figure_S12C_marker_dotplot", 8, 9)
write.csv(p_C$data, file.path(out_dir, "Figure_S12C_dotplot_values.csv"), row.names = FALSE)
p_C                       


  
# ============================================================================
# Panel D: UMAP by anatomical region
# ============================================================================

                        umap <- Embeddings(XSO, "umap")
x_limits <- range(umap[, 1])
y_limits <- range(umap[, 2])
region_panels <- lapply(names(region_cols)[1:4], function(r) {
  cells <- ids[region == r]
  p <- DimPlot(XSO, reduction = "umap", cells = cells, group.by = "distal_type",
          cols = celltype_cols, pt.size = 1.5, raster = TRUE,
          raster.dpi = c(1024, 1024)) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    scale_color_manual(values = celltype_cols, limits = names(celltype_cols), drop = FALSE) +
    labs(title = region_labels[[r]], color = "Distal cell type") +
    theme(plot.title = element_text(hjust = 0.5))
  # Keep one complete legend; absent regional types otherwise create duplicate guides.
  if (r != "cortex") p <- p + theme(legend.position = "none")
  p
})
p_D <- patchwork::wrap_plots(region_panels, ncol = 2, guides = "collect")
save_panel(p_D, "Figure_S12D_regional_umap", 12, 10)
p_D

# ============================================================================
# Validation and software versions
# ============================================================================

write.csv(data.frame(file = geo_file, bytes = file.info(geo_path)$size,
                     sha256 = observed_sha256, cells = ncol(XSO),
                     annotation_sha256 = digest::digest(file = annotation_path, algo = "sha256")),
          file.path(out_dir, "input_validation.csv"), row.names = FALSE)
write.csv(as.data.frame(table(cell_type = XSO$distal_type,
                              region = XSO$anatomical_region)),
          file.path(out_dir, "Figure_S12_cell_counts.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
stopifnot(all(file.exists(file.path(out_dir, paste0(c(
  "Figure_S12A_distal_umap", "Figure_S12B_anatomical_map",
  "Figure_S12C_marker_dotplot", "Figure_S12D_regional_umap"), ".png")))))
sessionInfo()

