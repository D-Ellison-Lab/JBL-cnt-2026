# Supplemental Figure 17. Gaussian mixture model identification of human CNTT (panel B)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Data: KPMP Atlas v2 human snRNA-seq (healthy reference) and the CALB1-INTACT mouse CNT nuclei.

library(dplyr)
library(ggplot2)

# ============================================================================
# Data
# ============================================================================

data_dir <- "."

out_dir <- "."

# ============================================================================
# Colors
# ============================================================================

state_colors <- c("CNT1"      = "#0072B2",
                  "CNTt"      = "#009E73",
                  "CNT2"      = "#D55E00",
                  "uncertain" = "grey70")

control_color <- "grey40"

plot_font <- "sans"

# ============================================================================
# Figure S17B: Transitional nuclei across pole definitions
# ============================================================================

# One calls file per dataset and pole definition
calls_files <- data.frame(
  dataset    = rep(c("CNT", "TAL vs DCT1"), each = 3),
  ends       = rep(c(10, 15, 20), times = 2),
  file       = c("human_cnt_gmm_calls_ends10.csv",
                 "human_cnt_gmm_calls.csv",
                 "human_cnt_gmm_calls_ends20.csv",
                 "human_tal_dct1_gmm_calls_ends10.csv",
                 "human_tal_dct1_gmm_calls.csv",
                 "human_tal_dct1_gmm_calls_ends20.csv"),
  transitional_label = rep(c("CNTt", "transitional"), each = 3)
)

# Percentage of nuclei called transitional in each file
figs17b_data <- calls_files
figs17b_data$percent <- NA
for (i in 1:nrow(calls_files)) {
  calls <- read.csv(file.path(data_dir, "data/human_atlas", calls_files$file[i]))
  figs17b_data$percent[i] <- 100 * mean(calls$call == calls_files$transitional_label[i])
}

figs17b_data %>% select(dataset, ends, percent) %>% mutate(percent = round(percent, 1))

# ============================================================================
# Figure S17B: Transitional nuclei across pole definitions
# ============================================================================

figs17b <- ggplot(figs17b_data, aes(x = ends, y = percent, color = dataset)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_text(aes(label = sprintf("%.1f%%", percent)), vjust = -1, size = 3, family = plot_font, show.legend = FALSE) +
  scale_color_manual(values = c("CNT" = state_colors[["CNTt"]], "TAL vs DCT1" = control_color),
                     name = NULL) +
  scale_x_continuous(breaks = c(10, 15, 20), labels = c("10%", "15%", "20%"),
                     expand = expansion(add = 2)) +
  scale_y_continuous(limits = c(0, 25)) +
  labs(x = "Ends used to define the poles", y = "Nuclei called transitional (%)") +
  theme_classic(base_size = 11, base_family = plot_font) +
  theme(legend.position = "top",
        legend.text = element_text(size = 11))

figs17b

# ============================================================================
# Figure S17B: Transitional nuclei across pole definitions
# ============================================================================

figs17b_width  <- 3.6
figs17b_height <- 3.4

ggsave(file.path(out_dir, "FigureS17B_Transitional_by_Pole_Definition.png"), figs17b,
       width = figs17b_width, height = figs17b_height, dpi = 600, bg = "white", device = ragg::agg_png)

# ============================================================================
# Session info
# ============================================================================

sessionInfo()
