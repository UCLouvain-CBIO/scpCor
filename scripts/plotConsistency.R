
#!/usr/bin/env Rscript

# Packages
library("tidyverse")
library("ggplot2")
library("patchwork")
library("ggpubr")

## Load pre-computed data
all_results <- readRDS("data/consistency_kegg.rds") |>
  mutate(change = factor(change, levels = c("preprocess", "method", "parameters"))) |>
  group_by(data, cell_type) |>
  ungroup()

## Rename dataset names
all_results$data <- sub("derks2021.rds", "Derks et. al., (2021)", all_results$data)
all_results$data <- sub("khan2023.rds", "Khan et. al., (2023)", all_results$data)
all_results$data <- sub("krull2024.rds", "Krull et. al., (2024)", all_results$data)
all_results$data <- sub("leduc2022.rds", "Leduc et. al., (2022)", all_results$data)
all_results$data <- sub("schoof2021.rds", "Schoof et. al., (2021)", all_results$data)
all_results$data <- sub("specht2021.rds", "Specht et. al., (2021)", all_results$data)
all_results$data <- sub("woo2022.rds", "Woo et. al., (2022)", all_results$data)

## Rename cell type names
all_results$cell_type <- sub("mono", "Monocyte", all_results$cell_type)
all_results$cell_type <- sub("macro", "Macrophage", all_results$cell_type)
all_results$cell_type <- sub("day0", "Control", all_results$cell_type)
all_results$cell_type <- sub("day9", "TGFB", all_results$cell_type)
all_results$cell_type <- sub("cdPos", "CD 38+", all_results$cell_type)
all_results$cell_type <- sub("control", "Control", all_results$cell_type)
all_results$cell_type <- sub("mela", "Melanoma", all_results$cell_type)
all_results$Change <- all_results$change

## Box plots for medianJI
p1 <- ggplot(all_results, aes(x = Change, y = medianJI, color = Change)) +
  geom_boxplot(
    outlier.alpha = 0.2,
    position = position_dodge(width = 0.8)
  ) +
  facet_wrap(~ data + cell_type, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    legend.position = "none",
    strip.text = element_text(size = 7, margin = margin(1, 1, 1, 1))
  ) +
  labs(
    x = "",
    y = "Median Jaccard Index",
    title = "Module Protein Overlaps"
  )

## Box plots for annotationJI
p2 <- ggplot(all_results, aes(x = Change, y = annotJI, color = Change)) +
  geom_boxplot(
    outlier.alpha = 0.2,
    position = position_dodge(width = 0.8)
  ) +
  facet_wrap(~ data + cell_type, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    strip.text = element_text(size = 7, margin = margin(1, 1, 1, 1))
  ) +
  labs(
    x = "",
    y = "Jaccard Index",
    title = "Interpretation Overlaps"
  )
combined_plot <- (p1 + p2) +
  plot_annotation(tag_levels = 'a', tag_suffix = ')') &
  theme(
    plot.tag = element_text(size = 14, face = "bold"),
    plot.tag.position = c(0, 1.05),
    plot.margin = margin(t = 25, r = 5, b = 5, l = 5)
  )
# ggsave(
#   filename = "figures/Figure2.svg",
#   plot = combined_plot,
#   width = 3800, height = 2200, units = "px")
ggsave(
  filename = "figures/Figure2.jpeg",
  plot = combined_plot,
  width = 3800, height = 2200, units = "px")

## Figure 3
## medianJI vs annotationJI
library("ggpointdensity")
library("viridis")
p <- ggplot(all_results, aes(x = annotJI, y = medianJI)) +
  geom_pointdensity(size = 0.5) +
  scale_color_viridis_c(name = "Density", trans = "log10") +
  guides(color = "none") +
  geom_smooth(method = "loess", color = "red", se = FALSE) +
  # Use aes() to specify the label
  stat_cor(
    mapping = aes(label = after_stat(r.label)),
    method = "spearman",
    label.x = 0.2,
    label.y = 0.9,
    color = "red",
    fontface = "bold",
    vjust = 0.5
  ) +
  facet_wrap(~ data + cell_type) +
  theme_bw() +
  labs(
    x = "Annotation Jaccard Index",
    y = "Module Jaccard Index",
    title = "Relationship between Annotation and Module JI"
  )
# ggsave(
#   filename = "figures/Figure3.svg",
#   plot = p,
#   width = 2000, height = 1500, units = "px")
ggsave(
  filename = "figures/Figure3.jpeg",
  plot = p,
  width = 2000, height = 1500, units = "px")

