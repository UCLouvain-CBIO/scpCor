
#!/usr/bin/env Rscript

# Packages
library("ggplot2")
library("tidyverse")
library("patchwork")

params <- list(annot = c("kegg200.rds", "go_cc200.rds",
                         "go_bp200.rds", "go_mf200.rds"),
               title = c("KEGG Pathways", "GO Cellular Compartment",
                         "GO Biological Process", "GO Molecular Function"),
               file = c("bhi_kegg", "bhi_gocc", "bhi_gobp", "bhi_gomf"),
               thr = "200_")
top_n <- 1
padj_thr <- 0.05
shapiro_thr <- 0.0001
summaries <- data.frame()
for (i in seq(1, 4)) {
  dir <- "data/benchmark/"
  benchmark <- readRDS(paste0(dir, params$annot[i]))

  benchmark$moduleSet <- as.vector(sapply(benchmark$moduleSet, function(x) {
                              sub("scplainer_mis", "scplainer", x)}))
  benchmark$moduleSet <- as.vector(sapply(benchmark$moduleSet, function(x) {
                              sub("omicsGMFmis", "omicsGMF", x)}))
  benchmark <- benchmark |>
    separate(
      col = moduleSet,
      into = c("preprocess", "cell_type", "method", "parameter"),
      sep = "_",
      extra = "merge")
  benchmark$preprocess <- sub("ref", "no batch correction", benchmark$preprocess)
  benchmark$preprocess <- sub("original", "original publication", benchmark$preprocess)
  benchmark$method <- sub("slavov", "differential hierarchical", benchmark$method)
  benchmark$method <- sub("diffcoex", "DiffCoEx", benchmark$method)

  ## Adjust p-values
  benchmark <- benchmark |>
    group_by(data, cell_type) |>
    mutate(
      adj_emp_p = p.adjust(emp_p, method = "fdr") # 'fdr' (Benjamini-Hochberg)
    ) |>
    ungroup()

  annot <- params$title[i]
  data_names <- c("derks2021", "khan2023", "krull2024", "leduc2022",
                  "schoof2021", "woo2022", "specht2021")

  results_list <- list()
  for (data_name in data_names) {
    plot_data <- benchmark |>
      filter(data == data_name) |>
      mutate(score = as.numeric(bhi)) |>
      filter(adj_emp_p <= padj_thr, !is.na(score)) |>
      droplevels() |>
      mutate(method = factor(method, levels = sort(unique(method))))

    plot_data_z <- benchmark |>
      filter(data == data_name) |>
      mutate(score = as.numeric(z)) |>
      filter(adj_emp_p <= padj_thr, !is.na(score), shapiro >= shapiro_thr) |>
      droplevels() |>
      mutate(method = factor(method, levels = sort(unique(method))))

    ## TOP METHODS and PREPROCESS ##
    not_outlier <- function(x) !(x %in% boxplot.stats(x)$out) ## Remove outliers
    for (ct in unique(plot_data$cell_type)) {
      top_bhi <- plot_data |>
        filter(cell_type == ct) |>
        filter(not_outlier(score)) |>
        distinct(data, preprocess, cell_type, method, parameter, bhi,
                 .keep_all = TRUE) |>
        slice_max(order_by = score, n = top_n, with_ties = FALSE)

      top_zbhi <- plot_data_z |>
        filter(cell_type == ct) |>
        filter(not_outlier(score)) |>
        distinct(data, preprocess, cell_type, method, parameter, z,
                 .keep_all = TRUE) |>
        slice_max(order_by = score, n = top_n, with_ties = FALSE)

      # Combine into a temporary row
      results_list[[length(results_list) + 1]] <- data.frame(
        dataset = data_name,
        cell_type = ct,
        metric = c("BHI", "BHI Z-score"),
        top_method = c(top_bhi$method[1], top_zbhi$method[1]),
        top_preprocess = c(top_bhi$preprocess[1], top_zbhi$preprocess[1])
      )
    }

    my_plot <- function(data, scoring, tit = TRUE) {
      data_label <- switch(data_name,
                           derks2021 = "Derks et al. (2023)",
                           khan2023 = "Khan et al. (2025)",
                           krull2024 = "Krull et al. (2024)",
                           leduc2022 = "Leduc et al. (2022)",
                           schoof2021 = "Schoof et al. (2021)",
                           specht2021 = "Specht et al. (2021)",
                           woo2022 = "Woo et al. (2022)")

      if (tit) {
        title <- paste("Module Set BHI Scores with", annot)
        subtitle <- paste0("Adjusted Empirical p-values <= 0.05\n",
                           "Data: ", data_label)
        y_label <- "Module Detection Method"
        legend <- "none"
      } else {
        title <- ""
        subtitle <- ""
        y_label <- ""
        legend <- "right"
      }

      data$score <- as.numeric(data$score)
      p <- ggplot(data = data, aes(x = score, y = method, color = preprocess)) +
        geom_boxplot(
          position = position_dodge(0.8),
          alpha = 0.4,
          outlier.shape = NA,
          width = 0.6
        ) +
        facet_grid(~ cell_type, scales = "free_y", space = "free_y") +
        scale_y_discrete(drop = FALSE, limits = rev) +
        # Shared color scale locked to all_preprocess levels
        scale_color_manual(values = preprocess_colors, drop = FALSE) +
        theme_minimal() +
        labs(
          title = title, subtitle = subtitle,
          y = y_label, x = scoring, color = "Preprocess"
        ) +
        theme(
          legend.position = legend,
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2)
        )

      if (scoring == "BHI") {
        p <- p
      }
      return(p)
    }

    # Build a shared, ordered preprocess palette
    all_preprocess <- sort(unique(benchmark$preprocess))
    preprocess_colors <- setNames(
      scales::hue_pal()(length(all_preprocess)),
      all_preprocess)

    # Force both plot datasets to use the same factor levels
    plot_data <- plot_data |>
      mutate(preprocess = factor(preprocess, levels = all_preprocess))

    plot_data_z <- plot_data_z |>
      mutate(preprocess = factor(preprocess, levels = all_preprocess))

    ## Rename cell types
    plot_data$cell_type <- sub("mono", "Monocyte", plot_data$cell_type)
    plot_data$cell_type <- sub("macro", "Macrophage", plot_data$cell_type)
    plot_data$cell_type <- sub("day0", "Control", plot_data$cell_type)
    plot_data$cell_type <- sub("day9", "TGFB", plot_data$cell_type)
    plot_data$cell_type <- sub("cdPos", "CD 38+", plot_data$cell_type)
    plot_data$cell_type <- sub("control", "Control", plot_data$cell_type)
    plot_data$cell_type <- sub("mela", "Melanoma", plot_data$cell_type)

    plot_data_z$cell_type <- sub("mono", "Monocyte", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("macro", "Macrophage", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("day0", "Control", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("day9", "TGFB", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("cdPos", "CD 38+", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("control", "Control", plot_data_z$cell_type)
    plot_data_z$cell_type <- sub("mela", "Melanoma", plot_data_z$cell_type)

    p1 <- my_plot(plot_data, "BHI")
    p2 <- my_plot(plot_data_z, "BHI Z-score", tit = FALSE)

    # Combine them for saving
    combined_plot <- (p1 + p2) +
      plot_annotation(tag_levels = 'a', tag_suffix = ')') &
      theme(
        plot.tag = element_text(size = 14, face = "bold"),
        plot.tag.position = c(0, 1.05),
        plot.margin = margin(t = 25, r = 5, b = 5, l = 5))

    # ggsave(
    #   filename = paste0("figures/benchmark/", params$file[i], params$thr,
    #                     data_name, ".svg"),
    #   plot = combined_plot,
    #   width = 3500, height = 1200, units = "px")
    ggsave(
      filename = paste0("figures/benchmark/", params$file[i], params$thr,
                        data_name, ".jpeg"),
      plot = combined_plot,
      width = 3500, height = 1200, units = "px")
  }

  summary_df <- bind_rows(results_list)
  summary_df2 <- summary_df
  summary_df2$DB <- annot
  summaries <- rbind(summaries, summary_df2)

  counts_base <- summary_df |>
    # remove any rows where method or preprocess is NA
    filter(!is.na(top_method), !is.na(top_preprocess)) |>
    group_by(metric, top_method, top_preprocess) |>
    summarise(wins = n(), .groups = 'drop')

  # Calculate Row Totals (per Preprocess)
  row_totals <- counts_base |>
    group_by(metric, top_preprocess) |>
    summarise(wins = sum(wins), top_method = "Total", .groups = "drop")

  # Calculate Column Totals (per Method)
  col_totals <- counts_base |>
    group_by(metric, top_method) |>
    summarise(wins = sum(wins), top_preprocess = "Total", .groups = "drop")

  # Calculate Grand Total (Corner cell)
  grand_total <- counts_base |>
    group_by(metric) |>
    summarise(wins = sum(wins), top_method = "Total", top_preprocess = "Total",
              .groups = "drop")

  # Combine and fix Factor Levels
  all_methods <- sort(unique(benchmark$method))
  all_preprocess_levels <- sort(unique(benchmark$preprocess))

  final_plot_data <- bind_rows(counts_base, row_totals, col_totals, grand_total) |>
    mutate(
      top_method = factor(top_method, levels = c(all_methods, "Total")),
      top_preprocess = factor(top_preprocess,
                              levels = c("Total", all_preprocess_levels))) |>
    complete(metric, top_method, top_preprocess, fill = list(wins = 0))

  p <- ggplot(final_plot_data, aes(x = top_method, y = top_preprocess, fill = wins)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_tile(data = filter(final_plot_data, top_method == "Total" | top_preprocess == "Total"),
              fill = "#ffc0c0", color = "white", linewidth = 1) +
    geom_text(aes(label = wins,
                  color = case_when(
                    wins > (max(wins) / 2) & top_method != "Total" & top_preprocess != "Total" ~ "white_text",
                    TRUE ~ "black_text"
                  )),
              size = 1, fontface = "bold") +
    scale_color_manual(values = c("white_text" = "white",
                                  "black_text" = "black"),
                       guide = "none") +
    scale_fill_gradient(low = "#f0f0f0", high = "#084594") +
    theme_minimal() +
    facet_wrap(~metric, ncol = 2) +
    labs(
      title = paste("Top Performing Workflow by", annot),
      x = "Module Detection Method",
      y = "Preprocessing",
      fill = "Total Wins"
    ) +
    theme(
      plot.title = element_text(size = 5, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 4),
      axis.text = element_text(size = 3),
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
      strip.text = element_text(color = "white", face = "bold", size = 3),
      strip.background = element_rect(fill = "black", linewidth = 1),
      panel.spacing = unit(1, "lines"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.1),
      panel.grid = element_blank(),
      legend.position = "none"
    )

  ggsave(
    filename = paste0("figures/Figure3", c("a", "b", "c", "d")[i], ".svg"),
    plot = p,
    width = 900, height = 400, units = "px")
  ggsave(
    filename = paste0("figures/Figure3", c("a", "b", "c", "d")[i], ".jpeg"),
    plot = p,
    width = 900, height = 400, units = "px")
}

