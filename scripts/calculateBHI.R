
#!/usr/bin/env Rscript

# Packages
library("roxygen2")
roxygenise()
library("scpCor")
library("scp")
library("tidyverse")
library("BiocParallel")

# Register BiocParallel
param <- MulticoreParam(workers = parallel::detectCores() - 2)
register(param)

# Load Data
dirModules <- "data/modules/"
dirData <- "data/input/"
dirBench <- "data/benchmark/"
max_term_size <- 200
files <- list.files(dirModules)
files <- files[!startsWith(files, "random")]

for (annot in c("kegg", "go_bp", "go_cc", "go_mf")) { #
  if (file.exists(paste0(dirBench, annot, max_term_size, ".rds"))) {
    results_df <- readRDS(paste0(dirBench, annot, max_term_size, ".rds"))
  } else {
    results_df <- data.frame()
  }

  results <- list()
  counter <- 1
  for (file in files) {
    print(file)
    modules <- readRDS(paste0(dirModules, file))
    file_name <- sub(pattern = ".rds", replacement = "", file)
    exist <- unique(results_df[results_df$data == file_name, ]$moduleSet)
    data <- readRDS(paste0(dirData, file))
    scp <- data$raw$scp
    ref <- data$raw$ref
    scplainer <- data$raw$scplainer
    omicsGMF <- data$raw$omicsGMF

    ## rownames(omicsGMF) include omicsGMF if necessary
    universe <- c(rownames(scp), rownames(ref), rownames(scplainer), rownames(omicsGMF),
                  rownames(data$original[[1]]$quant), rownames(data$original[[2]]$quant))
    universe <- unique(unlist(strsplit(universe, ";")))

    # Load KEGG/GO data
    if (annot == "kegg") {
      if (startsWith(file, "woo")) {
        extid2pathid <- clusterProfiler::download_KEGG("mmu", keyType = "uniprot")
      } else {
        extid2pathid <- clusterProfiler::download_KEGG("hsa", keyType = "uniprot")
      }
      annot_data <- extid2pathid$KEGGPATHID2EXTID
      annot_data <- annot_data[order(annot_data$from), ]
      rownames(annot_data) <- NULL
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

      ## Remove too large pathways/terms
      annot_sizes <- table(df$from)
      keep <- names(annot_sizes)[annot_sizes < max_term_size]
      df <- df[df$from %in% keep, ]

      df <- subset(df, to %in% universe)
      annot_data <- df[order(df$from), ]

      from_counts <- table(annot_data$from)
      keep_from <- names(from_counts[from_counts > 1])
      annot_data <- subset(annot_data, from %in% keep_from)
      rownames(annot_data) <- NULL
    }

    pps <- c("ref", "original", "scplainer_mis", "scplainer", "omicsGMFmis", "omicsGMF")
    for (pre_process in pps) {
      sub_modules <- modules[startsWith(names(modules), pre_process)]
      modules <- modules[!startsWith(names(modules), pre_process)]
      gc()

      # Process by cell type groups within pre_process
      module_names <- names(sub_modules)
      y <- as.vector(sapply(module_names, function(x) {sub(pre_process, "", x)}))
      cell_types <- unique(sapply(strsplit(y, "_"), function(x) {
        if (length(x) >= 2) x[2]
      }))

      for (cell_type in cell_types) {
        ## Load previously computed
        randomDir <- paste0(dirModules, "random_", annot, max_term_size, "/")
        random_file <- paste0(randomDir, pre_process, "_", cell_type, "_", file)
        random_modules <- readRDS(random_file)

        cell_pattern <- paste0(pre_process, "_", cell_type, "_")
        cell_modules <- sub_modules[startsWith(names(sub_modules), cell_pattern)]

        if (length(cell_modules) == 0) next
        save_flag <- FALSE
        for (n in 1:length(cell_modules)) {
          name <- names(cell_modules)[n]
          if(name %in% exist) next
          exist <- c(exist, name)
          real_modules <- cell_modules[[name]]
          rand_modules <- random_modules[[name]]
          if (length(real_modules$modules) == 0) next
          if (any(unlist(lapply(real_modules$modules, is.null)))) next
          save_flag <- TRUE
          # ---- PARALLEL BHI COMPUTATION ----
          bhis_rand <- unlist(bplapply(rand_modules,
              FUN = function(x) {
                tryCatch(
                  bhi(x, annot_data),
                  error = function(e) NA_real_
                )
              }, BPPARAM = param
            ), use.names = FALSE)
          if (length(unique(bhis_rand)) == 1) {
            shapiro_rand <- list(p.value = NA)
            shapiro_rand_filt <- list(p.value = NA)
            bhis_rand_filt <- NA

          } else {
            shapiro_rand <- shapiro.test(bhis_rand)
            bhis_rand_filt <- bhis_rand[bhis_rand != 0]
            bhis_rand_filt <- log(bhis_rand_filt)
            if (length(unique(bhis_rand_filt)) < 3) {
              shapiro_rand_filt <- list(p.value = NA)
              bhis_rand_filt <- NA
            } else {
              shapiro_rand_filt <- shapiro.test(bhis_rand_filt)
            }
          }

          bhi_annot <- bhi(real_modules$modules, annot_data)

          emp_p <- sum(bhis_rand >= bhi_annot)/length(bhis_rand)

          # Append results
          results[[counter]] <- data.frame(
            data = file_name,
            moduleSet = name,
            bhi = bhi_annot,
            shapiro = shapiro_rand$p.value,
            shapiro_log = shapiro_rand_filt$p.value,
            shapiro_log_n = length(bhis_rand_filt),
            z = (bhi_annot - mean(bhis_rand))/sd(bhis_rand),
            z_log = (log(bhi_annot) - mean(bhis_rand_filt))/sd(bhis_rand_filt),
            emp_p = emp_p
          )
          counter <- counter + 1
          cat(annot, " ", file, " ", name, "\n")
        }
        if (save_flag) {
          results_df <- rbind(results_df, do.call(rbind, results))
          results_df <- results_df %>% distinct(data, moduleSet, .keep_all = TRUE)
          saveRDS(results_df, paste0(dirBench, annot, max_term_size, ".rds"))
        }
      }
    }
  }
}

