#!/usr/bin/env Rscript
# Packages
library("roxygen2")
roxygenise()
library("scpCor")
library("scpdata")
library("impute")
library("QFeatures")
library("tidyverse")
library("parallel")
library("clusterSim")
library("reshape2")
set.seed(123)

files <- list.files("data/input/")
cores <- detectCores() - 2
for (file in files) {
  print(file)
  # Load Data
  data <- readRDS(paste0("data/input/", file))
  raw <- data$raw
  data <- data[-1]

  # module detection methods and their parameters
  clustering_methods <- moduleDetectionMethods()

  ## Get data
  ref <- raw$ref
  scp <- raw$scp
  scplainer <- raw$scplainer
  omicsGMF <- raw$omicsGMF

  ## Prepare GO_DATA for ORA
  universe <- c(rownames(scp), rownames(ref), rownames(scplainer),
                rownames(data$original[[1]]$quant),
                rownames(data$original[[2]]$quant))
  universe <- unique(unlist(strsplit(universe, ";")))

  if (startsWith(file, "woo")) {
    GO_DATA <- prepareGO("data/GO_DATA_mouse.rds", universe)
    KEGG_DATA <- prepareGO("data/KEGG_DATA_mouse.rds", universe)
    GO2ONT <- rep("BP", length(names(KEGG_DATA$PATHID2EXTID)))
    names(GO2ONT) <- names(KEGG_DATA$PATHID2EXTID)
    KEGG_DATA$GO2ONT <- GO2ONT
  } else {
    GO_DATA <- prepareGO("data/GO_DATA.rds", universe)
    KEGG_DATA <- prepareGO("data/KEGG_DATA.rds", universe)
    GO2ONT <- rep("BP", length(names(KEGG_DATA$PATHID2EXTID)))
    names(GO2ONT) <- names(KEGG_DATA$PATHID2EXTID)
    KEGG_DATA$GO2ONT <- GO2ONT
  }

  if (file.exists(paste0("data/modules/", file))){
    all_results <- readRDS(paste0("data/modules/", file))
  } else {
    all_results <- list()
  }

  for (batch in names(data)) {
    for (cell_type in names(data[[batch]])) {
      quant_mat <- data[[batch]][[cell_type]]$quant

      for (cor_type in c("pearson", "spearman")) {
        if (cor_type == "pearson") {
          cor_mat <- data[[batch]][[cell_type]]$cor_p
        } else {
          cor_mat <- data[[batch]][[cell_type]]$cor_s
        }

        for (method_name in names(clustering_methods)) {
          method <- clustering_methods[[method_name]]
          func <- method$func
          params <- method$params
          input_type <- method$input_type
          tolerate_NA <- method$tolerate_NA

          ## Skip methods that cannot handle NA, early skip and we also check later
          if ((batch == "scplainer_mis" | batch == "omicsGMFmis") & !tolerate_NA) next
          ## Prepare input data
          input_data <- if (input_type == "correlation") cor_mat else quant_mat

          ## Differential methods
          if (method_name == "slavov") {
            if (startsWith(batch, "scplainer")) {
              input_data <- scplainer
            } else if (batch == "ref") {
              input_data <- ref
            } else if (startsWith(batch, "omicsGMF")) {
              input_data <- omicsGMF
            } else {
              input_data <- scp
            }
          } else if (method_name == "diffcoex") {
            if (cor_type == "pearson") {
              cor_mat1 <- data[[batch]][[cell_type]]$cor_p
              other_c_type <- setdiff(names(data[[batch]]), cell_type)
              cor_mat2 <- data[[batch]][[other_c_type]]$cor_p
            } else {
              cor_mat1 <- data[[batch]][[cell_type]]$cor_s
              other_c_type <- setdiff(names(data[[batch]]), cell_type)
              cor_mat2 <- data[[batch]][[other_c_type]]$cor_s
            }
          }

          # Generate all combinations of parameters for the current method
          param_grid <- expand.grid(params, stringsAsFactors = FALSE)

          # Loop over parameter combinations
          added <- FALSE
          for (i in seq_len(nrow(param_grid))) {
            current_params <- param_grid[i, , drop = FALSE]
            c_p <- paste(current_params, collapse = "_")
            if (input_type == "correlation" | input_type == "diffcoex") {
              name <- paste(batch, cell_type, method_name, cor_type, c_p, sep = "_")
            } else {
              name <- paste(batch, cell_type, method_name, c_p, sep = "_")
            }

            if (name %in% names(all_results)) next ## If already calculated pass

            ## Detect modules
            message(paste0(file, "\n", name, "\n"))
            if (any(is.na(input_data)) & !tolerate_NA) next
            if (method_name == "slavov") {
              modules <- do.call(func, c(list(assay(input_data),
                                              colData(input_data)$SampleType),
                                         current_params))
            } else if (method_name == "diffcoex") {
              modules <- do.call(func, c(list(cor_mat1, cor_mat2), current_params))
            } else if(method_name == "wgcna" & nrow(input_data) >= 4500) {
              modules = list()
            } else if(method_name == "agglomerative" & nrow(input_data) >= 4500) {
              modules = list()
            } else if (method_name == "PWNCut") {
              cor_test <- cor(t(input_data)) ## For handling zero-imputation
              if (any(is.na(cor_test))) {
                complete_cor <- compCor(input_data)
                input_data <- input_data[rownames(complete_cor), ]
                modules <- do.call(func, c(list(input_data), current_params))
              } else {
                modules <- do.call(func, c(list(input_data), current_params))
              }
            } else {
              modules <- do.call(func, c(list(input_data), current_params))
            }
            if (length(modules) == 0) {
              all_results[[name]] <- list(modules = list(),
                                          interprets_go = list(),
                                          interprets_kegg = list())
              added <- TRUE
              next
            }

            ## ORA
            added <- TRUE
            modules <- lapply(modules, function(x) {unlist(strsplit(x, ";"))})
            interprets_go <- mclapply(modules, enrichParallel, DATA = GO_DATA,
                                      universe = universe, mc.cores = cores)
            interprets_kegg <- mclapply(modules, enrichParallel,
                                        DATA = KEGG_DATA, universe = universe,
                                        mc.cores = cores)
            all_results[[name]] <- list(modules = modules,
                                        interprets_go = interprets_go,
                                        interprets_kegg = interprets_kegg)
          }
          if (added) {saveRDS(all_results, paste0("data/modules/", file))}
        }
      }
    }
  }
}

