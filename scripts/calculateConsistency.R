
#!/usr/bin/env Rscript

# Packages
library("roxygen2")
roxygenise()
library("scpCor")
library("data.table")
library("tibble")
library("tidyverse")
library("BiocParallel")

param <- MulticoreParam(workers = parallel::detectCores() - 2, progressbar = TRUE)
register(param)

dir_modules <- "data/modules/"
files <- c("derks2021.rds", "khan2023.rds", "krull2024.rds", "leduc2022.rds",
           "schoof2021.rds", "specht2021.rds", "woo2022.rds")
if (file.exists("data/consistency_kegg.rds")) {
  all_results <- readRDS("data/consistency_kegg.rds")
} else {
  all_results <- tibble()
}

for(data_file in files) {
  ## Load annotations
  if (startsWith(data_file, "woo")) {
    extid2pathid <- clusterProfiler::download_KEGG("mmu", keyType = "uniprot")
    annot_cache <- as.data.table(extid2pathid$KEGGPATHID2EXTID)
  } else {
    extid2pathid <- clusterProfiler::download_KEGG("hsa", keyType = "uniprot")
    annot_cache <- as.data.table(extid2pathid$KEGGPATHID2EXTID)
  }
  annot_sizes <- table(annot_cache$from)
  keep <- names(annot_sizes)[annot_sizes < 500]

  ## Load modules
  message("Data file:", data_file)
  modules <- readRDS(file.path(dir_modules, data_file))

  module_names <- names(modules)
  module_names <- as.vector(sapply(module_names,
                                   function(x) {sub("scplainer_mis", "scplainermis", x)}))

  cell_types <- unique(sapply(strsplit(module_names, "_"), function(x) {
    if (length(x) >= 2) x[2]
  }))

  for (ctype in cell_types) {
    message("Cell type:", ctype)

    df <- all_results
    exist <- unique(paste0(df$data, df$cell_type))
    if (paste0(data_file, ctype) %in% exist) next

    module_names <- names(modules)
    modules_sub <- modules[grepl(pattern = ctype, x = module_names)]
    module_names <- names(modules_sub)

    interprets <- lapply(modules_sub, function(x)
      {unique(as.vector(unlist(x$interprets_kegg)))})
    interprets <- lapply(interprets, function(x) { x[x %in% keep]})
    proteins <- lapply(modules_sub, function(x) {x$modules})

    module_df <- tibble(name = module_names) %>%
      mutate(
        preprocess = str_split(name, "_", simplify = TRUE)[,1],
        celltype   = str_split(name, "_", simplify = TRUE)[,2],
        method     = str_split(name, "_", simplify = TRUE)[,3],
        parameters       = sub("^[^_]+_[^_]+_[^_]+_", "", name)
      )

    pairs_preprocess <- tibble()
    pairs_preprocess <- module_df %>%
      inner_join(
        module_df,
        by = c("celltype", "method", "parameters"),
        suffix = c(".1", ".2")
      ) %>%
      filter(preprocess.1 < preprocess.2) %>%
      transmute(
        module1 = name.1,
        module2 = name.2,
        change = "preprocess"
      )

    pairs_method <- module_df %>%
      inner_join(
        module_df,
        by = c("preprocess", "celltype"),
        suffix = c(".1", ".2")
      ) %>%
      filter(method.1 < method.2) %>%
      transmute(
        module1 = name.1,
        module2 = name.2,
        change = "method"
      )
    pairs_method <- pairs_method[sample(1:nrow(pairs_method), nrow(pairs_method)/20), ]
    pairs_parameters <- tibble()
    pairs_parameters <- module_df %>%
      inner_join(
        module_df,
        by = c("preprocess", "celltype", "method"),
        suffix = c(".1", ".2")
      ) %>%
      filter(parameters.1 < parameters.2) %>%
      transmute(
        module1 = name.1,
        module2 = name.2,
        change = "parameters"
      )

    all_pairs <- rbind(pairs_preprocess, pairs_method, pairs_parameters)

    ############################ Protein Level Overlap #########################
    message("Protein Overlap")
    results <- bplapply(
      1:nrow(all_pairs),
      FUN = function(x) {
        mod1 <- all_pairs$module1[x]
        mod2 <- all_pairs$module2[x]

        jis <- highestJaccard(
          proteins[[mod1]],
          proteins[[mod2]]
        )
        median(jis)
      },
      BPPARAM = param
    )
    all_pairs$medianJI <- unlist(results)
    all_pairs$n1_size <- sapply(proteins[all_pairs$module1], length)
    all_pairs$n2_size <- sapply(proteins[all_pairs$module2], length)

    ######################## Overlap of Interpretations ########################
    message("Interpretation Overlap")
    results_annot <- bplapply(
      1:nrow(all_pairs),
      FUN = function(x) {
        mod1 <- all_pairs$module1[x]
        mod2 <- all_pairs$module2[x]

        jaccard(
          interprets[[mod1]],
          interprets[[mod2]]
        )
      },
      BPPARAM = param
    )

    all_pairs$annotJI <- unlist(results_annot)
    all_pairs$m1_size <- sapply(interprets[all_pairs$module1], length)
    all_pairs$m2_size <- sapply(interprets[all_pairs$module2], length)
    all_pairs$data <- data_file
    all_pairs$cell_type <- ctype
    all_results <- rbind(all_results, all_pairs)
    saveRDS(all_results, "data/consistency_kegg.rds")
  }
}

