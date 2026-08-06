
#!/usr/bin/env Rscript

# Packages
library("ggplot2")
library("patchwork")
library("scp")

data_names <- c("derks2021_mela", "derks2021_U937", "khan2023_day0",
                "khan2023_day9", "krull2024_control", "krull2024_IFNy",
                "leduc2022_mela", "leduc2022_mono", "schoof2021_cdPos",
                "schoof2021_LSC", "woo2022_control", "woo2022_LPS48",
                "specht2021_macro", "specht2021_mono")
all_benchmark <- readRDS("data/all_benchmark.rds")
best_mods <- all_benchmark$best_mods ## Best module sets

all_box_data <- list()
all_benchmarks <- list()

# Loop through all datasets to GATHER data
for (data_name in data_names) {
  mod_names <- names(best_mods)[grepl(data_name, names(best_mods))]
  if (length(mod_names) == 0) next

  all_mods <- lapply(best_mods[mod_names], function(x) { x[[1]]$modules })
  uniq_prots <- unique(unlist(all_mods))

  data <- readRDS(paste0("data/input/", strsplit(data_name, "_")[[1]][1], ".rds"))
  assay_data <- assay(data$raw$scplainer)

  uniq_prots <- uniq_prots[uniq_prots %in% rownames(assay_data)]

  mod_means <- lapply(all_mods, function(x) {
    unlist(lapply(x, function(y) {
      y <- y[y %in% rownames(assay_data)]
      mean(!is.finite(assay_data[y, ]))
    }))
  })
  mod_means <- unlist(mod_means)
  rest_mean <- mean(!is.finite(assay_data[setdiff(rownames(assay_data), uniq_prots), ]))

  clean_title <- switch(data_name,
                        "derks2021" = "Derks et. al., 2021",
                        "khan2023" = "Khan et. al., 2023",
                        "krull2024" ="Krull et. al., 2024",
                        "leduc2022" = "Leduc et. al., 2022",
                        "schoof2021" = "Schoof et. al., 2021",
                        "specht2021" = "Specht et. al., 2021",
                        "woo2022" = "Woo et. al., 2022")

  # Store everything with a Dataset identifier column
  all_box_data[[data_name]] <- data.frame(
    Dataset = clean_title,
    Value = mod_means * 100
  )

  all_benchmarks[[data_name]] <- data.frame(
    Dataset = clean_title,
    rest_val = rest_mean * 100
  )
}

# Combine all loop results into 2 master dataframes
df_box_master <- do.call(rbind, all_box_data)
df_bench_master <- do.call(rbind, all_benchmarks)

# GENERATE THE SINGLE COMBINED PLOT
final_plot <- ggplot() +
  geom_boxplot(data = df_box_master, aes(x = Dataset, y = Value,
                                         fill = "Module Proteins"),
               width = 0.5, outlier.shape = NA, color = "black") +
  geom_point(data = df_bench_master, aes(x = Dataset, y = rest_val,
                                         color = "Non-module Proteins",
                                         shape = "Non-module Proteins"),
             size = 4) +
  # Customizing the appearance and keys of the legend
  scale_fill_manual(name = "", values = c("Module Proteins" = "lightblue")) +
  scale_color_manual(name = "", values = c("Non-module Proteins" = "firebrick")) +
  scale_shape_manual(name = "", values = c("Non-module Proteins" = 17)) +

  theme_minimal() +
  ylim(0, 100) +
  labs(
    title = "Module Protein Missingness Across Datasets",
    x = "Dataset",
    y = "Missingness (%)"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.text.x = element_text(face = "bold", size = 11, angle = 30, hj = 1),
    axis.text.y = element_text(size = 11),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid.major.x = element_blank()
  )

# Display the combined plot
ggsave(
  filename = "figures/Fig5.jpeg",
  plot = final_plot,
  width = 3500, height = 2000, units = "px")
# ggsave(
#   filename = "figures/Fig5.svg",
#   plot = final_plot,
#   width = 3500, height = 2000, units = "px")

