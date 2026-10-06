
#!/usr/bin/env Rscript

# Packages
library("tidyverse")
library("SingleCellExperiment")
library("parallel")

dir <- "data/"
benchDir <- paste0(dir, "/benchmark/")
benchmarks <- list.files(benchDir)

top_n <- 1 ## Top module sets, e.g. top 10 per dataset cell type
annot_size_thr <- 200
padj_thr <- 0.05
shapiro_thr <- 0.0001
all_results <- data.frame()
benchmarks <- c("kegg200.rds", "go_cc200.rds", "go_bp200.rds", "go_mf200.rds")
for (bench in benchmarks) {
  benchmark <- readRDS(paste0(benchDir, bench))

  benchmark$moduleSet <- as.vector(sapply(benchmark$moduleSet, function(x) {
    sub("scplainer_mis", "scplainer", x)}))
  benchmark$moduleSet <- as.vector(sapply(benchmark$moduleSet, function(x) {
    sub("omicsGMFmis", "omicsGMF", x)}))

  benchmark <- benchmark |>
    separate(
      col = moduleSet,
      into = c("preprocess", "cell_type", "method", "parameter"),
      sep = "_",
      extra = "merge"
    )

  data_names <- c("derks2021", "khan2023", "krull2024", "leduc2022", "schoof2021",
                  "specht2021", "woo2022")
  ## Adjust p-values
  benchmark <- benchmark |>
    group_by(data, cell_type) |>
    mutate(
      adj_emp_p = p.adjust(emp_p, method = "fdr")) |> # 'fdr' (Benjamini-Hoch.)
    ungroup()

  results_list <- list()
  for (data_name in data_names) {
    # Filter data for BHI
    plot_data <- benchmark |>
      filter(data == data_name) |>
      filter(adj_emp_p <= padj_thr, !is.na(bhi)) |>
      droplevels() |>
      mutate(method = factor(method, levels = sort(unique(method))))
    # Filter data for Z-score
    plot_data_z <- benchmark |>
      filter(data == data_name) |>
      filter(adj_emp_p <= padj_thr, !is.na(z), shapiro >= shapiro_thr) |>
      droplevels() |>
      mutate(method = factor(method, levels = sort(unique(method))))

    not_outlier <- function(x) {!(x %in% boxplot.stats(x)$out)}
    for (ct in unique(plot_data$cell_type)) {
      # --- Top Performer for BHI ---
      top_bhi <- plot_data |>
        filter(cell_type == ct) |>
        filter(not_outlier(bhi)) |>
        distinct(data, preprocess, cell_type, method, parameter, bhi,
                 .keep_all = TRUE) |>
        slice_max(order_by = bhi, n = top_n, with_ties = FALSE)
      # --- Top Performer for Z-BHI ---
      top_zbhi <- plot_data_z |>
        filter(cell_type == ct) |>
        filter(not_outlier(z)) |>
        distinct(data, preprocess, cell_type, method, parameter, z,
                 .keep_all = TRUE) |>
        slice_max(order_by = z, n = top_n, with_ties = FALSE)

      # Combine into the results list
      rows <- list()
      if (nrow(top_bhi) > 0) {
        rows[[length(rows) + 1]] <- data.frame(
          dataset = data_name,
          cell_type = ct,
          metric = "BHI",
          top_method = as.vector(top_bhi$method),
          top_preprocess = top_bhi$preprocess,
          best_parameter = top_bhi$parameter,
          bhi = top_bhi$bhi,
          z_score = top_bhi$z
        )
      }

      if (nrow(top_zbhi) > 0) {
        rows[[length(rows) + 1]] <- data.frame(
          dataset = data_name,
          cell_type = ct,
          metric = "Z_score",
          top_method = as.vector(top_zbhi$method),
          top_preprocess = top_zbhi$preprocess,
          best_parameter = top_zbhi$parameter,
          bhi = top_zbhi$bhi,
          z_score = top_zbhi$z
        )
      }

      if (length(rows) > 0) {
        results_list[[length(results_list) + 1]] <- bind_rows(rows)
      }
    }
  }
  final_summary <- bind_rows(results_list)
  final_summary$annotation <- sub(".rds", "", sub("benchmark_", "", bench))
  all_results <- bind_rows(all_results, final_summary)
}

# Best module sets
moduleDir <- paste0(dir, "modules/")
cores <- detectCores() - 2
best_mods <- mclapply(1:nrow(all_results), function(i) {
  data <- all_results$dataset[i]
  modules <- readRDS(paste0(moduleDir, paste0(data, ".rds")))
  p <- all_results$top_preprocess[i]
  c <- all_results$cell_type[i]
  m <- as.character(all_results$top_method[i])
  pr <- all_results$best_parameter[i]
  mod_name <- paste(c(p, c, m, pr), collapse = "_")
  setNames(list(modules[[mod_name]]), mod_name)
}, mc.cores = cores)
all_results$top_preprocess <- sub("ref", "no batch correction",
                                  all_results$top_preprocess)
all_results$top_preprocess <- sub("original", "original preprocess",
                                  all_results$top_preprocess)
all_results$top_method <- sub("slavov", "differential hierarchical",
                              all_results$top_method)

names(best_mods) <- paste(all_results$data, all_results$cell_type,
                          all_results$annotation, all_results$metric, sep = "_")

# Load universe(backgrounds) for datasets
files <- list.files(paste0(dir, "input/"))
universes <- lapply(files, function(x) {
  data <- readRDS(paste0(paste0(dir, "input/"), x))
  scp <- data$raw$scp
  ref <- data$raw$ref
  scplainer <- data$raw$scplainer
  universe <- c(rownames(scp), rownames(ref), rownames(scplainer),
                rownames(data$original[[1]]$quant),
                rownames(data$original[[2]]$quant))
  universe <- unique(unlist(strsplit(universe, ";")))
  universe
})
names(universes) <- sub(".rds", "", files)

saveRDS(list(benchmark = all_results,
             best_mods = best_mods,
             universes = universes),
        paste0(dir, "all_benchmark.rds"))

