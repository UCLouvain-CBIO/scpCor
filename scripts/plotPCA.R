
library("pcaMethods")
library("scp")
library("ggplot2")
library("patchwork")
dataDir <- "data/input/"

## Plot PCA
plot_pca <- function(matrix, batch_col, data_name, preprocess){
  mat <- t(assay(matrix))
  mat[is.nan(mat)] <- NA
  mat[mat == 0] <- NA
  keep <- colSums(!is.na(mat)) > 1
  mat <- mat[, keep]

  nipals_res <- pca(mat,
                    method = "nipals",
                    nPcs = 2,
                    scale = "pareto")
  # Extract Variance Explained
  pc1_var <- round(nipals_res@R2[1] * 100, 1)
  pc2_var <- round(nipals_res@R2[2] * 100, 1)
  scores_df <- data.frame(
    PC1 = scores(nipals_res)[,1],
    PC2 = scores(nipals_res)[,2],
    Batch = matrix[[batch_col]],
    SampleType = matrix[["SampleType"]])

  if (preprocess == "ref") preprocess <- "uncorrected"
  if (preprocess == "scp") preprocess <- "original"
  title <- paste(data_name, preprocess)
  ex_batch <- unique(scores_df$Batch)
  show_labels <- ex_batch
  if (length(ex_batch) > 5) {
    ex_batch <- c(ex_batch[1], ex_batch[2], ex_batch[length(ex_batch)])
    show_labels <- c(ex_batch[1], "...", ex_batch[length(ex_batch)])
  }

  p1 <- ggplot(scores_df, aes(PC1, PC2, color = Batch)) +
    geom_point(size = 1) +
    scale_color_discrete(breaks = ex_batch, labels = show_labels) +
    labs(title = title,
         x = paste0("PC1 (", pc1_var, "%)"),
         y = paste0("PC2 (", pc2_var, "%)")) +
    theme_minimal() +
    theme(legend.position = "bottom")

  p2 <- ggplot(scores_df, aes(PC1, PC2, color = SampleType)) +
    geom_point(size = 1) +
    labs(title = "",
         x = paste0("PC1 (", pc1_var, "%)"),
         y = paste0("PC2 (", pc2_var, "%)")) +
    theme_minimal() +
    theme(legend.position = "bottom")

  p1 + p2
}


datasets <- c("leduc2022.rds", "specht2021.rds", "woo2022.rds", "khan2023.rds",
              "derks2021.rds", "schoof2021.rds", "krull2024.rds")
data_names <- c("Leduc et al. (2022)", "Specht et al. (2021)",
                "Woo et al. (2022)", "Khan et al. (2025)", "Derks et al. (2022)",
                "Schoof et al. (2021)", "Krull et al. (2024)")
batch_cols <- c("lcbatch", "lcbatch", "Chip", "Set", "Instrument", "Plate", "Date")

## Plot all
for (i in 1:length(datasets)) {
  data <- readRDS(paste0(dataDir, datasets[i]))
  for (preprocess in c("ref", "scp", "scplainer", "omicsGMF")) {
    p <- plot_pca(data$raw[[preprocess]], batch_cols[i], data_names[i], preprocess)

    d <- sub(".rds", "", datasets[i])
    f <- paste(c("pca", d, preprocess), collapse = "_")
    # ggsave(
    #   filename = paste0("figures/pca/", f, ".svg"),
    #   plot = p,
    #   width = 2500, height = 1000, units = "px"
    # )
    ggsave(
      filename = paste0("figures/pca/", f, ".jpeg"),
      plot = p,
      width = 2500, height = 1000, units = "px"
    )
  }
}

