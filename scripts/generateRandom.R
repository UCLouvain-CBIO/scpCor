
#!/usr/bin/env Rscript

library("BiocParallel")
library("data.table")
library("SingleCellExperiment")
set.seed(123)

param <- MulticoreParam(workers = parallel::detectCores() - 2)
register(param)

dirModules <- "data/modules/"
dirData <- "data/input/"
n_rand <- 200
max_term_size <- 200
files <- list.files(dirModules)
files <- files[!startsWith(files, "random")]

for (annot in c("kegg", "go_bp", "go_cc", "go_mf")) {
  for (file in files) {
    modules <- readRDS(paste0(dirModules, file))
    modules <- lapply(modules, function(x) x$modules)
    data <- readRDS(paste0(dirData, file))
    ##
    universe <- c(rownames(data$raw$scp), rownames(data$raw$ref), rownames(data$raw$omicsGMF),
                  rownames(data$raw$scplainer), rownames(data$original[[1]]$quant),
                  rownames(data$original[[2]]$quant))
    universe <- unique(unlist(strsplit(universe, ";")))
    rm(data)
    gc()

    # Load KEGG/GO data once
    if (annot == "kegg") {
      if (startsWith(file, "woo")) {
        extid2pathid <- clusterProfiler::download_KEGG("mmu", keyType = "uniprot")
        annot_cache <- as.data.table(extid2pathid$KEGGPATHID2EXTID)
      } else {
        extid2pathid <- clusterProfiler::download_KEGG("hsa", keyType = "uniprot")
        annot_cache <- as.data.table(extid2pathid$KEGGPATHID2EXTID)
      }
    } else if (annot %in% c("go_bp", "go_cc", "go_mf")) {
      if (startsWith(file, "woo")) {
        GO_DATA <- readRDS("data/GO_DATA_mouse.rds")
      } else {
        GO_DATA <- readRDS("data/GO_DATA.rds")
      }
      if (annot == "go_bp") {
        terms <- names(GO_DATA$GO2ONT[GO_DATA$GO2ONT != "BP"])
        GO_DATA$PATHID2EXTID[terms] <- NULL
      } else if (annot == "go_mf") {
        terms <- names(GO_DATA$GO2ONT[GO_DATA$GO2ONT != "MF"])
        GO_DATA$PATHID2EXTID[terms] <- NULL
      } else {
        terms <- names(GO_DATA$GO2ONT[GO_DATA$GO2ONT != "CC"])
        GO_DATA$PATHID2EXTID[terms] <- NULL
      }
      df <- stack(GO_DATA$PATHID2EXTID)
      names(df) <- c("to", "from")
      annot_cache <- as.data.table(df)
    }

    ## Remove too large pathways/terms
    annot_sizes <- table(annot_cache$from)
    keep <- names(annot_sizes)[annot_sizes < max_term_size]
    annot_cache <- annot_cache[annot_cache$from %in% keep, ]

    # Filter annotation data
    annot_data <- annot_cache[to %in% universe]

    # Create occurrences table
    occurrences <- table(annot_data$to)
    not_annotated <- setdiff(universe, annot_data$to)
    occurrences[not_annotated] <- 0

    # Sampling pools
    sampling_pools <- list(
      zero = names(occurrences)[occurrences == 0],
      one = names(occurrences)[occurrences == 1],
      two_three = names(occurrences)[occurrences %in% 2:3],
      four_eight = names(occurrences)[occurrences %in% 4:8],
      nine_plus = names(occurrences)[occurrences >= 9]
    )

    pps <- c("ref", "original", "scplainer_mis", "scplainer", "omicsGMFmis", "omicsGMF")
    for (pre_process in pps) {
      sub_modules <- modules[startsWith(names(modules), pre_process)]
      modules <- modules[!startsWith(names(modules), pre_process)]
      gc()
      if (length(sub_modules) == 0) next

      # Process by cell type
      module_names <- names(sub_modules)
      y <- as.vector(sapply(module_names, function(x) {sub(pre_process, "", x)}))
      cell_types <- unique(sapply(strsplit(y, "_"), function(x) {
        if (length(x) >= 2) x[2]
      }))
      save_flag <- FALSE

      for (cell_type in cell_types) {

        randomDir <- paste0(dirModules, "random_", annot, max_term_size, "/")
        random_file <- paste0(randomDir,
                              pre_process, "_",
                              cell_type, "_", file)

        # Load existing random modules
        if (file.exists(random_file)) {
          random_modules <- readRDS(random_file)
        } else {
          random_modules <- list()
        }

        cell_pattern <- paste0(pre_process, "_", cell_type, "_")
        cell_modules <- sub_modules[startsWith(names(sub_modules), cell_pattern)]
        if (length(cell_modules) == 0) next

        for (n in 1:length(cell_modules)) {

          name <- names(cell_modules)[n]
          real_modules <- cell_modules[[name]]

          current_rand <- 0
          if (name %in% names(random_modules)) {
            current_rand <- length(random_modules[[name]])
            if (current_rand >= n_rand) next
          }
          save_flag <- TRUE

          occ_real_modules <- lapply(real_modules, function(x) unname(occurrences[x]))
          n_iter <- n_rand - current_rand
          if (n_iter == 0) next

          randoms <- bplapply(
            1:n_iter,
            FUN = function(j) {
              temp_pools <- sampling_pools
              lapply(occ_real_modules, function(module_occs) {
                unname(sapply(module_occs, function(occ) {
                  pool_name <- if (occ == 0) "zero" else
                    if (occ == 1) "one" else
                      if (occ %in% 2:3) "two_three" else
                        if (occ %in% 4:8) "four_eight" else "nine_plus"

                  if (length(temp_pools[[pool_name]]) == 0) return(NA)

                  protein <- sample(temp_pools[[pool_name]], 1)
                  if (!grepl("PWNCut", name)) {
                    temp_pools[[pool_name]] <- setdiff(temp_pools[[pool_name]], protein)
                  }
                  protein
                }))
              })
            },
            BPPARAM = param
          )

          random_modules[[name]] <- c(random_modules[[name]], randoms)
          rm(randoms)
          gc()

          print(paste(file, name))

          if (n == length(cell_modules) & save_flag) {
            saveRDS(random_modules, random_file, compress = "xz")
            cat("Completed", annot, file, pre_process, cell_type, "\n")
          }
        }

        rm(cell_modules)
        gc()
      }

      rm(random_modules, sub_modules)
      gc()
    }

    rm(modules, sampling_pools, occurrences)
    gc()
  }
}

