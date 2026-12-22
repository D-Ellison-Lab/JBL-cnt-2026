# Supplemental Figure 17A, C and D. Human CNTT on the UMAP; mouse positive control
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Inputs: results of data_preparation/human_cntt_discovery. Panel A = the last section (CNT1 end on the left, as in Figure 5);
# panels C and D = mouse_positive_control (pm: scatter, then the % table). Also writes
# human_per_nucleus_call_final.csv, used by Supplemental Figs. 20B and 21.

library(ggplot2)
library(patchwork)
library(dplyr)

# ============================================================================
# Supplemental Figure 17A, C, D
# ============================================================================

# Final figures/tables for human CNTt discovery using GROUP posteriors (summed over components with the same name).
d0 <- "results/human_cntt_discovery"; lev <- c("CNT1-like", "both (CNTt)", "CNT2-like", "uncertain")
cols <- c(`CNT1-like` = "#0072B2", `both (CNTt)` = "#009E73", `CNT2-like` = "#D55E00", uncertain = "grey80")
rd <- function(p) { s <- read.csv(file.path(d0, paste0(p, "_scores.csv"))); g <- read.csv(file.path(d0, paste0(p, "_grouped.csv")), check.names = FALSE)
  c0 <- read.csv(file.path(d0, paste0(p, "_components.csv"))); s$call <- factor(g$call[match(s$cell, g$cell)], lev); list(s = s, comp = c0) }
sp <- function(x, title) { set.seed(2); s <- x$s[sample(nrow(x$s), min(6000, nrow(x$s))), ]
  ggplot(s, aes(k1, k2, colour = call)) + annotate("rect", xmin = 0.25, xmax = 0.75, ymin = 0.25, ymax = 0.75, fill = NA, colour = "black", linetype = 2) +
    geom_point(size = 0.5, alpha = 0.5) + geom_point(data = x$comp, aes(mean_k1, mean_k2), inherit.aes = FALSE, shape = 4, size = 5, stroke = 1.5) +
    scale_colour_manual(values = cols, drop = FALSE, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
    coord_equal() + theme_bw(base_size = 14) + labs(x = "CNT1-end program (1 = CNT1-end level)", y = "CNT2-end program (1 = CNT2-end level)", title = title,
      subtitle = sprintf("Gaussian mixture, K = %d by BIC (X = centres); dashed box = both 0.25-0.75", nrow(x$comp))) }
um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))

# human
h <- rd("human_q15"); sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv")
hd <- data.frame(UMAP_1 = sc$UMAP_1, UMAP_2 = sc$UMAP_2, call = h$s$call[match(sc$cell, h$s$cell)], report = sc$state); hd$is <- hd$call == "both (CNTt)"
pu1 <- ggplot(hd[order(hd$call != "uncertain"), ], aes(UMAP_1, UMAP_2, colour = call)) + geom_point(size = 0.35) + scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = "Discovered groups")
pu2 <- ggplot(hd[order(hd$is), ], aes(UMAP_1, UMAP_2, colour = is)) + geom_point(size = 0.35) +
  scale_colour_manual(values = c(`FALSE` = "grey88", `TRUE` = "#009E73"), labels = c("other", "human CNTt (both)"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = sprintf("Human CNTt: %.1f%% of nuclei", 100 * mean(hd$is)))
p <- (sp(h, "Human confident CNT (12,559 nuclei)") | pu1 | pu2) + plot_layout(widths = c(1.1, 1, 1))
ggsave(file.path(d0, "human_cntt_discovery.png"), p, width = 20, height = 6.5, dpi = 230, bg = "white")
ggsave(file.path(d0, "human_cntt_discovery.pdf"), p, width = 20, height = 6.5, bg = "white", useDingbats = FALSE)
ggsave(file.path(d0, "human_CNTt_only_umap.png"), pu2, width = 7, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(d0, "human_CNTt_only_umap.pdf"), pu2, width = 7, height = 5.5, bg = "white", useDingbats = FALSE)
write.csv(data.frame(cell = sc$cell, call = hd$call), file.path(d0, "human_per_nucleus_call_final.csv"), row.names = FALSE)
hx <- round(100 * prop.table(table(report = hd$report, discovered = hd$call), 1), 1)

# mouse control
m <- rd("mouse_q15"); rs <- read.csv("cnmf/full_genes/cnt_full_cell_states.csv"); m$s$ann <- factor(rs$state[match(m$s$cell, rs$cell)], c("CNT1", "CNTt", "CNT2"))
pc <- table(annotation = m$s$ann, discovered = m$s$call); pcp <- round(100 * prop.table(pc, 1), 1)
prec <- round(100 * mean(m$s$ann[m$s$call == "both (CNTt)"] == "CNTt"), 1)
pm <- sp(m, "Mouse VEH positive control (6,892 cells)") +
  (as.data.frame(pcp) |> ggplot(aes(discovered, annotation, fill = Freq)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.0f%%", Freq)), size = 5) +
     scale_fill_gradient(low = "white", high = "#009E73", limits = c(0, 100), guide = "none") + scale_y_discrete(limits = rev) + theme_classic(base_size = 14) +
     theme(axis.text.x = element_text(angle = 25, hjust = 1)) + labs(x = "Discovered (mixture model)", y = "Annotation", title = sprintf("%% of each annotated state (CNTt precision %.0f%%)", prec)))
ggsave(file.path(d0, "mouse_positive_control.png"), pm, width = 14, height = 6.5, dpi = 230, bg = "white")
ggsave(file.path(d0, "mouse_positive_control.pdf"), pm, width = 14, height = 6.5, bg = "white", useDingbats = FALSE)

shr <- function(p) { x <- rd(p); round(100 * prop.table(table(x$s$call)), 1) }
summ <- bind_rows(lapply(c(`Human, ends 15% (main)` = "human_q15", `Human, ends 10%` = "human_q10", `Human, ends 20%` = "human_q20", `Mouse VEH control, ends 15%` = "mouse_q15"),
  function(p) { x <- rd(p); t <- round(100 * prop.table(table(x$s$call)), 1)
    data.frame(K = nrow(x$comp), `centres of "both" components (k1, k2)` = paste(sprintf("(%.2f, %.2f)", x$comp$mean_k1, x$comp$mean_k2)[x$comp$mean_k1 >= .25 & x$comp$mean_k1 <= .75 & x$comp$mean_k2 >= .25 & x$comp$mean_k2 <= .75], collapse = "; "),
               `% CNT1-like` = t[["CNT1-like"]], `% both (CNTt)` = t[["both (CNTt)"]], `% CNT2-like` = t[["CNT2-like"]], `% uncertain` = t[["uncertain"]], check.names = FALSE) }), .id = "run")
write.csv(summ, file.path(d0, "summary_final.csv"), row.names = FALSE)
sink(file.path(d0, "summary_final.txt")); print(summ); cat("\nMouse control (% of each annotated state):\n"); print(pcp); cat("\nCNTt precision:", prec, "%\n")
cat("\nHuman: discovered group by report cluster-level state (% of row):\n"); print(hx); sink()
print(summ); print(pcp); cat("precision", prec, "\n"); print(hx)

# ============================================================================
# Supplemental Figure 17A (UMAP mirrored, CNT1 end on the left)
# ============================================================================

out <- "results/human_atlas_CNT/mirrored_umaps"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
sc <- read.csv("results/human_atlas_CNT/confident_cnt_figures/tables/per_nucleus_scores.csv"); rownames(sc) <- sc$cell
sc$UMAP_1 <- -sc$UMAP_1   # mirror left-right so the CNT1 end is on the left (as in Figure 5)

# ---------------- S17A: human CNTt only ----------------
d0 <- "results/human_cntt_discovery"; lev <- c("CNT1-like", "both (CNTt)", "CNT2-like", "uncertain")
rd <- function(p) { s <- read.csv(file.path(d0, paste0(p, "_scores.csv"))); g <- read.csv(file.path(d0, paste0(p, "_grouped.csv")), check.names = FALSE)
  c0 <- read.csv(file.path(d0, paste0(p, "_components.csv"))); s$call <- factor(g$call[match(s$cell, g$cell)], lev); list(s = s, comp = c0) }
um <- theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
h <- rd("human_q15")
hd <- data.frame(UMAP_1 = sc$UMAP_1, UMAP_2 = sc$UMAP_2, call = h$s$call[match(sc$cell, h$s$cell)], report = sc$state); hd$is <- hd$call == "both (CNTt)"
pu2 <- ggplot(hd[order(hd$is), ], aes(UMAP_1, UMAP_2, colour = is)) + geom_point(size = 0.35) +
  scale_colour_manual(values = c(`FALSE` = "grey88", `TRUE` = "#009E73"), labels = c("other", "human CNTt (both)"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 4))) + um + labs(title = sprintf("Human CNTt: %.1f%% of nuclei", 100 * mean(hd$is)))
ggsave(file.path(out, "FigureS17A_human_CNTt_only_umap_CNT1left.png"), pu2, width = 7, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(out, "FigureS17A_human_CNTt_only_umap_CNT1left.pdf"), pu2, width = 7, height = 5.5, bg = "white", useDingbats = FALSE)
