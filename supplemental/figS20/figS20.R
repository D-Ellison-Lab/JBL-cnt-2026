# Supplemental Figure 20A-B. Human Ca2+ and Na+/K+-water genes from DCT2 to the cortical collecting duct
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: KPMP Atlas v2 human snRNA-seq, healthy reference nuclei (data_preparation/human_kpmp/01_extract_healthy_distal.py)
# and the human CNT mixture-model groups of Fig. 5F (human_per_nucleus_call_final.csv, supplemental/figS17/figS17_A_C_D.R; run that first).
# Panel A = KPMP labels (DCT2, CNT, CNT-PC, CCD-PC), relative-to-gene-max version of the first section.
# Panel B = mixture-model CNT groups (DCT2, CNT1, CNTt, CNT2, CCD-PC): the second section computes the dot plot table,
# the third section draws the relative-to-gene-max panel from it.
# Average expression and percent expressed come from Seurat DotPlot; color = average expression / the gene's highest group.

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)

# ============================================================================
# Supplemental Figure 20A (KPMP labels)
# ============================================================================

# Ca2+ / Na+-K+-water dot plot on the plain KPMP annotations, with no reanalysis or cleaning of our own:
# DCT2 -> CNT -> CNT-PC -> CCD-PC (KPMP SubclassLevel3), healthy-reference nuclei from
# data_preparation/human_kpmp/01_extract_healthy_distal.py (CCD-PC randomly subsampled to 5,000 in that step).
# Three colorings: scaled (z-score, Seurat default), unscaled (DotPlot scale = FALSE,
# log1p average) and relative to each gene's highest group (average / max).
out <- "results/human_atlas_CNT/confident_cnt_figures/figures"
tab_dir <- "results/human_atlas_CNT/confident_cnt_figures/tables"
obs <- read.csv("data/human_atlas/healthy_distal_obs.csv")

X <- Matrix::readMM("data/human_atlas/healthy_distal_counts.mtx"); X <- as(X, "CsparseMatrix")
g <- readLines("data/human_atlas/healthy_distal_genes.tsv"); cells <- readLines("data/human_atlas/healthy_distal_barcodes.tsv")
keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]; colnames(X) <- cells
stopifnot(identical(obs$cell, cells))

grp_levels <- c("DCT2", "CNT", "CNT-PC", "CCD-PC")
grp <- obs %>% filter(SubclassLevel3 %in% grp_levels) %>% transmute(cell, group = factor(SubclassLevel3, grp_levels))
so <- CreateSeuratObject(X[, grp$cell], meta.data = data.frame(grp, row.names = grp$cell)); rm(X); invisible(gc())
so <- NormalizeData(so, verbose = FALSE)

ca_genes <- c("CASR", "PTH1R", "VDR", "KL", "S100G", "TRPV5", "CALB1", "SLC8A1")
na_genes <- c("AVPR2", "AQP3", "AQP2", "NR3C2", "HSD11B2", "SCNN1G", "SCNN1B", "SCNN1A")
all_genes <- c(ca_genes, na_genes)
missing <- setdiff(all_genes, rownames(so)); if (length(missing)) message("missing genes: ", paste(missing, collapse = ", "))
dp <- DotPlot(so, features = intersect(all_genes, rownames(so)), group.by = "group")$data
dp <- dp %>% group_by(features.plot) %>% mutate(rel_max = avg.exp / max(avg.exp)) %>% ungroup() %>%
  mutate(avg_log = log1p(avg.exp),
         gene = factor(as.character(features.plot), rev(all_genes)),
         category = factor(ifelse(features.plot %in% ca_genes, "Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related"),
                           c("Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related")),
         id = factor(id, grp_levels))

expr_high <- "#2B1D8F"
plot_dp <- function(col, colour_scale) {
  ggplot(dp, aes(id, gene)) + geom_point(aes(size = pct.exp, colour = .data[[col]])) + colour_scale +
    scale_size_area(max_size = 6.5, limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), name = "Percent\nexpressed") +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
    theme_classic(base_size = 12) +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 0),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 90, face = "bold", size = 11),
          panel.spacing = unit(0.6, "lines")) +
    labs(x = NULL, y = NULL)
}
versions <- list(
  scaled = plot_dp("avg.exp.scaled", scale_colour_gradient(low = "grey85", high = expr_high, name = "Average\nexpression\n(scaled)")),
  unscaled = plot_dp("avg_log", scale_colour_gradient(low = "grey85", high = expr_high, name = "Average\nexpression")),
  relative_to_gene_max = plot_dp("rel_max", scale_colour_gradient(low = "grey85", high = expr_high, limits = c(0, 1),
                                 breaks = c(0, 0.25, 0.5, 0.75, 1), name = "Relative\nexpression\n(fraction of\ngene max)")))
for (v in names(versions)) {
  stem <- paste0("Dotplot_human_KPMP_labels_DCT2_CNT_CNTPC_CCDPC_Ca_water_genes_", v)
  ggsave(file.path(out, paste0(stem, ".png")), versions[[v]], width = 6.6, height = 6.4, dpi = 300, bg = "white")
  ggsave(file.path(out, paste0(stem, ".pdf")), versions[[v]], width = 6.6, height = 6.4, bg = "white", useDingbats = FALSE)
}
write.csv(dp %>% transmute(group = id, gene = features.plot, pct_expressed = round(pct.exp, 1), avg_expression = signif(avg.exp, 4),
                           avg_expression_scaled = round(avg.exp.scaled, 3), relative_of_gene_max = round(rel_max, 3)),
          file.path(tab_dir, "dotplot_KPMP_labels_DCT2_CNT_CNTPC_CCDPC_Ca_water_genes.csv"), row.names = FALSE)
n_grp <- table(so$group); n_donor <- tapply(obs$donor_id[match(colnames(so), obs$cell)], so$group, function(x) length(unique(x)))
cat("groups (nuclei / donors):", paste0(names(n_grp), " ", n_grp, " / ", n_donor, collapse = "; "), "\ndone\n")

# ============================================================================
# Supplemental Figure 20B, step 1: dot plot table for the mixture-model CNT groups
# ============================================================================

# Human Ca2+ / Na+-K+-water dot plot extended to the neighboring segments:
# DCT2 -> CNT1 -> CNTt -> CNT2 -> CCD-PC (collecting duct principal cells).
# CNT groups: the mixture-model groups of the 12,559 human CNT nuclei, same as Fig. 5F; uncertain nuclei are left out.
# DCT2 and CCD-PC: all healthy-reference nuclei with that KPMP SubclassLevel3 label.
out <- "results/human_atlas_CNT/confident_cnt_figures/figures"
calls <- read.csv("results/human_cntt_discovery/human_per_nucleus_call_final.csv")
obs <- read.csv("data/human_atlas/healthy_distal_obs.csv")

X <- Matrix::readMM("data/human_atlas/healthy_distal_counts.mtx"); X <- as(X, "CsparseMatrix")
g <- readLines("data/human_atlas/healthy_distal_genes.tsv"); cells <- readLines("data/human_atlas/healthy_distal_barcodes.tsv")
keep <- !duplicated(g); X <- X[keep, ]; rownames(X) <- g[keep]; colnames(X) <- cells
stopifnot(identical(obs$cell, cells))

# ---------------- groups ----------------
call_to_group <- c("CNT1-like" = "CNT1", "both (CNTt)" = "CNTt", "CNT2-like" = "CNT2")
cnt <- calls %>% filter(call != "uncertain") %>% transmute(cell, group = unname(call_to_group[call]))
stopifnot(!anyNA(cnt$group))
nb  <- obs %>% filter(SubclassLevel3 %in% c("DCT2", "CCD-PC")) %>% transmute(cell, group = SubclassLevel3)
stopifnot(!any(nb$cell %in% cnt$cell))
grp <- bind_rows(cnt, nb)
grp_levels <- c("DCT2", "CNT1", "CNTt", "CNT2", "CCD-PC")
grp$group <- factor(grp$group, grp_levels)

so <- CreateSeuratObject(X[, grp$cell], meta.data = data.frame(grp, row.names = grp$cell)); rm(X); invisible(gc())
so <- NormalizeData(so, verbose = FALSE)

# ---------------- dot plot ----------------
expr_high <- "#2B1D8F"
ca_genes <- c("CASR", "PTH1R", "VDR", "KL", "S100G", "TRPV5", "CALB1", "SLC8A1")
na_genes <- c("AVPR2", "AQP3", "AQP2", "NR3C2", "HSD11B2", "SCNN1G", "SCNN1B", "SCNN1A")
all_genes <- c(ca_genes, na_genes)
missing <- setdiff(all_genes, rownames(so)); if (length(missing)) message("missing genes: ", paste(missing, collapse = ", "))
dp <- DotPlot(so, features = intersect(all_genes, rownames(so)), group.by = "group")$data
dp$gene <- factor(as.character(dp$features.plot), rev(all_genes))
dp$category <- factor(ifelse(dp$features.plot %in% ca_genes, "Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related"),
                      c("Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related"))
dp$id <- factor(dp$id, grp_levels)
pd <- ggplot(dp, aes(id, gene)) + geom_point(aes(size = pct.exp, colour = avg.exp.scaled)) +
  scale_colour_gradient(low = "grey85", high = expr_high, name = "Average\nexpression\n(scaled)") +
  scale_size_area(max_size = 6.5, limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), name = "Percent\nexpressed") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 0),
        strip.placement = "outside", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 11),
        panel.spacing = unit(0.6, "lines")) +
  labs(x = NULL, y = NULL)
stem <- "Dotplot_human_DCT2_CNT_CD_Ca_water_genes"
ggsave(file.path(out, paste0(stem, ".png")), pd, width = 7.2, height = 6.4, dpi = 300, bg = "white")
ggsave(file.path(out, paste0(stem, ".pdf")), pd, width = 7.2, height = 6.4, bg = "white", useDingbats = FALSE)

# numbers behind the plot
tab <- dp %>% transmute(group = id, gene = features.plot, pct_expressed = round(pct.exp, 1),
                        avg_expression = signif(avg.exp, 4), avg_expression_scaled = round(avg.exp.scaled, 3))
write.csv(tab, "results/human_atlas_CNT/confident_cnt_figures/tables/dotplot_DCT2_CNT_CD_Ca_water_genes.csv", row.names = FALSE)
n_grp <- table(so$group); n_donor <- tapply(obs$donor_id[match(colnames(so), obs$cell)], so$group, function(x) length(unique(x)))
cat("groups (nuclei / donors):", paste0(names(n_grp), " ", n_grp, " / ", n_donor, collapse = "; "), "\n")
cat("done\n")

# ============================================================================
# Supplemental Figure 20B, step 2: relative-to-gene-max panel
# ============================================================================

# Same dot plot as step 1, colored per gene relative to that gene's highest group:
# color = average expression / maximum average expression of the gene across the five groups.
# Top group = 1; other groups keep their true fraction (lowest group is not set to 0). Reads the table saved by step 1
# (avg_expression there is Seurat's DotPlot avg.exp).
out <- "results/human_atlas_CNT/confident_cnt_figures/figures"
tab <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/dotplot_DCT2_CNT_CD_Ca_water_genes.csv")

ca_genes <- c("CASR", "PTH1R", "VDR", "KL", "S100G", "TRPV5", "CALB1", "SLC8A1")
na_genes <- c("AVPR2", "AQP3", "AQP2", "NR3C2", "HSD11B2", "SCNN1G", "SCNN1B", "SCNN1A")
all_genes <- c(ca_genes, na_genes)
grp_levels <- c("DCT2", "CNT1", "CNTt", "CNT2", "CCD-PC")
expr_high <- "#2B1D8F"

tab <- tab %>%
  group_by(gene) %>% mutate(rel_max = avg_expression / max(avg_expression)) %>% ungroup() %>%
  mutate(
         gene = factor(gene, rev(all_genes)),
         category = factor(ifelse(gene %in% ca_genes, "Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related"),
                           c("Ca\u00B2\u207A-related", "Na\u207A/K\u207A & water-related")),
         id = factor(group, grp_levels))

pd <- ggplot(tab, aes(id, gene)) + geom_point(aes(size = pct_expressed, colour = rel_max)) +
  scale_colour_gradient(low = "grey85", high = expr_high, limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                        name = "Relative\nexpression\n(fraction of\ngene max)") +
  scale_size_area(max_size = 6.5, limits = c(0, 100), breaks = c(0, 25, 50, 75, 100), name = "Percent\nexpressed") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 0),
        strip.placement = "outside", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 90, face = "bold", size = 11),
        panel.spacing = unit(0.6, "lines")) +
  labs(x = NULL, y = NULL)
stem <- "Dotplot_human_DCT2_CNT_CD_Ca_water_genes_relative_to_gene_max"
ggsave(file.path(out, paste0(stem, ".png")), pd, width = 7.2, height = 6.4, dpi = 300, bg = "white")
ggsave(file.path(out, paste0(stem, ".pdf")), pd, width = 7.2, height = 6.4, bg = "white", useDingbats = FALSE)
print(tab %>% group_by(gene) %>% summarise(min_rel = round(min(rel_max), 2)) %>% arrange(desc(min_rel)), n = 16); cat("", "\ndone\n")
