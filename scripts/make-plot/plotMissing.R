
#!/usr/bin/env Rscript

# Packages
library("ggplot2")
library("patchwork")
library("scp")
library("Hmisc")

data_names <- c("khan2023_day0", "khan2023_day9", "krull2024_control",
                "krull2024_IFNy", "leduc2022_mela", "leduc2022_mono",
                "schoof2021_cdPos", "schoof2021_LSC", "woo2022_control",
                "woo2022_LPS48", "derks2021_mela", "derks2021_U937",
                "specht2021_macro", "specht2021_mono")
all_benchmark <- readRDS("data/all_benchmark.rds")
best_mods <- all_benchmark$best_mods ## Best module sets

# Loop through all datasets to GATHER data
all_box_data <- list()
for (data_name in data_names) {
  mod_names <- names(best_mods)[grepl(data_name, names(best_mods))]
  if (length(mod_names) == 0) next

  all_mods <- lapply(best_mods[mod_names], function(x) { x[[1]]$modules })
  mod_prots <- unique(unlist(all_mods))

  data <- readRDS(paste0("data/input/", strsplit(data_name, "_")[[1]][1], ".rds"))
  scplainer_data <- data$raw$scplainer

  cType <- strsplit(data_name, "_")[[1]][2]
  cType <- switch(cType,
                  "mela" = "Melanoma", "U937" = "U-937",
                  "day0" = "Day_0", "day9" = "Day_9",
                  "mono" = "Monocyte", "cdPos" = "BLAST CD38+",
                  "macro" = "Macrophage", "control" = "control",
                  "IFNy" = "IFNy", "LPS48" = "LPS48", "LSC" = "LSC")
  if (data_name == "woo2022_control") cType <- "CON"

  scplainer_data <- assay(scplainer_data[, scplainer_data$SampleType == cType])

  mod_prots <- mod_prots[mod_prots %in% rownames(scplainer_data)]
  nonmod_prots <- rownames(scplainer_data)[!(rownames(scplainer_data) %in% mod_prots)]

  mod_cor <- rcorr(t(scplainer_data[mod_prots, ]))
  nonmod_cor <- rcorr(t(scplainer_data[nonmod_prots, ]))

  mod_r_vec  <- mod_cor$r[upper.tri(mod_cor$r)]
  mod_n_vec  <- mod_cor$n[upper.tri(mod_cor$n)]
  corNA <- is.na(mod_r_vec) | is.na(mod_n_vec) | mod_n_vec < 5
  mod_r_vec <- mod_r_vec[!corNA]
  mod_n_vec <- mod_n_vec[!corNA]

  nonmod_r_vec <- nonmod_cor$r[upper.tri(nonmod_cor$r)]
  nonmod_n_vec <- nonmod_cor$n[upper.tri(nonmod_cor$n)]
  corNA <- is.na(nonmod_r_vec) | is.na(nonmod_n_vec) | nonmod_n_vec < 5
  nonmod_r_vec <- nonmod_r_vec[!corNA]
  nonmod_n_vec <- nonmod_n_vec[!corNA]

  clean_title <- switch(data_name,
                        "derks2021_mela" = "Derks et. al., (2021), Melanoma",
                        "derks2021_U937" = "Derks et. al., (2021), U-937",
                        "khan2023_day0" = "Khan et. al., (2023), Control",
                        "khan2023_day9" = "Khan et. al., (2023), TGFB",
                        "krull2024_control" ="Krull et. al., (2024), Control",
                        "krull2024_IFNy" ="Krull et. al., (2024), IFNy",
                        "leduc2022_mela" = "Leduc et. al., (2022), Melanoma",
                        "leduc2022_mono" = "Leduc et. al., (2022), Monocyte",
                        "schoof2021_cdPos" = "Schoof et. al., (2021), CD38 +",
                        "schoof2021_LSC" = "Schoof et. al., (2021), LSC",
                        "specht2021_mono" = "Specht et. al., (2021), Monocyte",
                        "specht2021_macro" = "Specht et. al., (2021), Macrophage",
                        "woo2022_control" = "Woo et. al., (2022), Control",
                        "woo2022_LPS48" = "Woo et. al., (2022), LPS")

  # Store everything with a Dataset identifier column
  all_box_data[[data_name]] <- rbind(
    data.frame(Dataset = clean_title,
               Value_R = mod_r_vec,
               Value_N = mod_n_vec,
               Condition = "Module Proteins"),
    data.frame(Dataset = clean_title,
               Value_R = nonmod_r_vec,
               Value_N = nonmod_n_vec,
               Condition = "Non-module Proteins")
  )
}

# Combine all datasets into one data frame
plot_data <- do.call(rbind, all_box_data)

plot_data$Dataset <- factor(plot_data$Dataset,
                            levels = rev(sort(unique(plot_data$Dataset))))

## Violin and box plot for overlapping observations
p1 <- ggplot(plot_data, aes(x = Condition, y = Value_N, fill = Condition)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, alpha = 0.8) +
  facet_wrap(~ Dataset, scales = "free_y") +
  scale_y_log10() +
  theme_bw() +
  theme(legend.position = "bottom",
        axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(x = NULL,
       y = expression(paste("Number of overlapping observations")),
       fill = "")

p2 <- ggplot(plot_data, aes(x = Condition, y = Value_R, fill = Condition)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.1, outlier.size = 0.3, alpha = 0.8) +
  facet_wrap(~ Dataset, scales = "free_y") +
  #scale_y_log10() +
  theme_bw() +
  theme(legend.position = "bottom",
        axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(x = NULL,
       y = expression(paste("Pearson Correlation Coefficient")),
       fill = "")

# Save the plot
ggsave(
  filename = "figures/Figure5.jpeg",
  plot = p1,
  width = 3000, height = 2800, units = "px")
# ggsave(
#   filename = "figures/Figure5.svg",
#   plot = p,
#   width = 3000, height = 2800, units = "px")

