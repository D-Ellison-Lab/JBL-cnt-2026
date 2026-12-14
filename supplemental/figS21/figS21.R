# Supplemental Figure 21A-B. Five-dataset intermediacy panels
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Panel A = gene_level_scatter_CNTt_5datasets_vertical; panel B = cell_two_scores_CNTt_5datasets_vertical.

library(dplyr)
library(ggplot2)

# ============================================================================
# Supplemental Figure 21A and 21B
# ============================================================================

# Plot the five-dataset intermediacy figures from the saved results.
out_dir <- "results/CNT_intermediacy_gene_level"; fig_dir <- file.path(out_dir, "figures")
res <- readRDS(file.path(out_dir, "tables", "intermediacy_five_datasets.rds"))
titles <- c(mouse = "Mouse distal-enriched snRNA-seq", xen1 = "Mouse Xenium Rep 1", xen2 = "Mouse Xenium Rep 2",
            atlas = "Mouse whole-kidney snRNA-seq", human = "Human whole-kidney snRNA-seq")
cols <- c(CNT1 = "#0072B2", CNTt = "#009E73", CNT2 = "#D55E00"); fs <- 15
th <- theme_bw(base_size = fs) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
                                       strip.text = element_text(size = 11, face = "bold"), legend.text = element_text(size = fs))
gdf <- bind_rows(lapply(names(res), function(k) res[[k]]$genes |> mutate(dataset = titles[[k]]))) |>
  mutate(dataset = factor(dataset, titles), y = LM - L1, class = factor(class, c("between", "above both", "below both")))
p1 <- ggplot(gdf, aes(diff, y, colour = class)) +
  geom_abline(slope = 1, intercept = 0, colour = cols[["CNT2"]], linetype = 2, linewidth = 0.7) + geom_hline(yintercept = 0, colour = cols[["CNT1"]], linetype = 2, linewidth = 0.7) +
  geom_point(size = 1, alpha = 0.55) + facet_wrap(~dataset, ncol = 1, scales = "free") +
  scale_colour_manual(values = c(between = "#009E73", `above both` = "#B2182B", `below both` = "#2166AC"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) + th + theme(legend.position = "bottom") +
  labs(x = "CNT2 level − CNT1 level (log2)", y = "CNTt level − CNT1 level (log2)")
ggsave(file.path(fig_dir, "gene_level_scatter_CNTt_5datasets_vertical.png"), p1, width = 5.6, height = 17, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "gene_level_scatter_CNTt_5datasets_vertical.pdf"), p1, width = 5.6, height = 17, bg = "white", useDingbats = FALSE)
cdf <- bind_rows(lapply(names(res), function(k) res[[k]]$cells |> mutate(dataset = titles[[k]]))) |> filter(group != "Simulated mix") |>
  mutate(dataset = factor(dataset, titles), group = factor(dplyr::recode(group, Middle = "CNTt"), names(cols)))
set.seed(5); cdf_s <- cdf |> group_by(dataset, group) |> slice_sample(n = 1500) |> ungroup()
clip <- function(x) pmin(pmax(x, -0.75), 1.75)
p2 <- ggplot(cdf_s, aes(clip(k1), clip(k2), colour = group)) +
  annotate("rect", xmin = 0.25, xmax = 1.75, ymin = 0.25, ymax = 1.75, fill = cols[["CNTt"]], alpha = 0.06) +
  geom_point(size = 0.6, alpha = 0.4) + stat_density_2d(data = cdf |> filter(group == "CNTt"), colour = "black", linewidth = 0.45, bins = 6) +
  geom_vline(xintercept = 0.25, linetype = 3, colour = "grey45") + geom_hline(yintercept = 0.25, linetype = 3, colour = "grey45") +
  scale_colour_manual(values = cols, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  facet_wrap(~dataset, ncol = 1) + coord_equal() + th + theme(legend.position = "bottom") +
  labs(x = "CNT1-gene score\n(1 = CNT1 level, 0 = CNT2 level)", y = "CNT2-gene score (0 = CNT1 level, 1 = CNT2 level)")
ggsave(file.path(fig_dir, "cell_two_scores_CNTt_5datasets_vertical.png"), p2, width = 5.6, height = 17, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "cell_two_scores_CNTt_5datasets_vertical.pdf"), p2, width = 5.6, height = 17, bg = "white", useDingbats = FALSE)
cat("done\n")
