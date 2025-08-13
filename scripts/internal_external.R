
##
##
##


# Packages

library("scpdata")
library("impute")
library("QFeatures")
library("tidyverse")
library("parallel")
library("clusterSim")
library("reshape2")
library("ggplot2")
source("scripts/functions.R")
set.seed(123)

# Load Data 

### specht2019v3()

## One of them is scplainer corrected and other comBat corrected (published).
## Seperate macrophages and monocytes and calculate correlations, and also
## minimally impute scplainer corrected data matrix.
### ------------------------------------------------------------------------ ###

scp <- specht2019v3()
scp <- scp[["proteins"]]
scplainer <- readRDS("~/localdata/SCP/scplainer/specht2021_corrected.rds")

comBat_macro <- assay(scp[, scp$SampleType == "Macrophage"])
comBat_mono <- assay(scp[, scp$SampleType == "Monocyte"])

comBat_cor_macro <- comp_cor(comBat_macro)
comBat_cor_mono <- comp_cor(comBat_mono)

scplainer_macro <- scplainer[, scplainer$SampleType == "Macrophage"]
scplainer_mono <- scplainer[, scplainer$SampleType == "Monocyte"]

## Correlation matrices without imputation
scpl_cor_macro <- comp_cor(assay(scplainer_macro), pNA = 0.76)
scpl_cor_mono <- comp_cor(assay(scplainer_mono), pNA = 0.74)

scpl_macro <- scplainer_macro[rownames(scpl_cor_macro), ]
scpl_mono <- scplainer_mono[rownames(scpl_cor_mono), ]

## Impute knn
scpl_imp_macro <- assay(impute(scpl_macro, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_imp_mono <- assay(impute(scpl_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

datasets <- list()
datasets[["specht"]] <- list(raw = list(scp = scp, scplainer = scplainer),
                             comBat = list(macro = list(cor = comBat_cor_macro, quant = comBat_macro),
                                           mono = list(cor = comBat_cor_mono, quant = comBat_mono)),
                             scplainer = list(macro = list(cor = scpl_cor_macro, quant = scpl_imp_macro),
                                              mono = list(cor = scpl_cor_mono, quant = scpl_imp_mono)))

### ------------------------------------------------------------------------ ###

### leduc2022_pSCoPE()

### ------------------------------------------------------------------------ ###
# # Published Dataset with comBat batch correction
scp <- leduc2022_pSCoPE()
scp <- scp[["proteins_processed"]]
comBat_mela <- assay(scp[, scp$SampleType == "Melanoma"])
comBat_mono <- assay(scp[, scp$SampleType == "Monocyte"])
comBat_cor_mela <- comp_cor(comBat_mela)
comBat_cor_mono <- comp_cor(comBat_mono)

## scplainer corrected data
scplainer <- readRDS("~/localdata/SCP/scplainer/leduc2022_pSCoPE_corrected.rds")
scpl_mela <- scplainer[, scplainer$SampleType == "Melanoma"]
scpl_mono <- scplainer[, scplainer$SampleType == "Monocyte"]

## Correlation matrices without imputation
scpl_cor_mela <- comp_cor(assay(scpl_mela), pNA = 0.67)
scpl_cor_mono <- comp_cor(assay(scpl_mono), pNA = 0.67)

## Make features equal
scpl_mela <- scpl_mela[rownames(scpl_cor_mela), ]
scpl_mono <- scpl_mono[rownames(scpl_cor_mono), ]

## Impute knn (sample-wise)
scpl_imp_mela <- assay(impute(scpl_mela, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_imp_mono <- assay(impute(scpl_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

datasets[["leduc"]] <- list(raw = list(scp = scp, scplainer = scplainer),
                            comBat = list(mela = list(cor = comBat_cor_mela, quant = comBat_mela),
                                          mono = list(cor = comBat_cor_mono, quant = comBat_mono)),
                            scplainer = list(mela = list(cor = scpl_cor_mela, quant = scpl_imp_mela),
                                             mono = list(cor = scpl_cor_mono, quant = scpl_imp_mono)))

### ------------------------------------------------------------------------ ###

# Calculate internal & external metrics for set of modules and their randoms

### ------------------------------------------------------------------------ ###

# Helper function for Davies Bouldin Index
prot2clust <- function(res) {
  unlist(lapply(names(res), function(id) {
      setNames(rep(as.integer(id), length(res[[id]])), res[[id]])
    }))
}

cores <- detectCores() - 1
n_rand <- 200 # Number of randomizations

# Define clustering methods and their parameters
min_cluster_sizes <- seq(5, 50, 5)
clustering_methods <- list(
  hierarchical = list(
    func = hierarchical,
    params = list(minCSize = min_cluster_sizes),
    input_type = "correlation"
  ),
  slavov = list(
    func = slavov,
    params = list(minCSize = min_cluster_sizes),
    input_type = "diffcoex"
  ),
  wgcna = list(
    func = wgcna,
    params = list(minCSize = min_cluster_sizes,
                  type = c("unsigned", "signed")),
    input_type = "correlation"
  ),
  diffcoex = list(
    func = diffcoex,
    params = list(minCSize = min_cluster_sizes),
    input_type = "diffcoex"
  ),
  som = list(
    func = som,
    params = list(minCSize = min_cluster_sizes,
                  grid_size = seq(6, 8)),
    input_type = "expression"
  ),
  ica_clust = list(
    func = ica_clust,
    params = list(minCSize = min_cluster_sizes,
                  var_thr = seq(0.5, 0.8, 0.1)),
    input_type = "expression"
  )
)

for (data_name in c("specht", "leduc")) {
  data <- datasets[[data_name]]
  scp <- data[["raw"]]$scp
  scplainer <- data[["raw"]]$scplainer
  data[["raw"]] <- NULL
  universe <- rownames(scp)

  ## Prepare GO_DATA
  GO_DATA <- readRDS("data/GO_DATA.rds")
  EXTID2PATHID <- GO_DATA$EXTID2PATHID
  EXTID2PATHID <- EXTID2PATHID[universe]
  terms <- unique(unlist(EXTID2PATHID))
  GO2ONT <- GO_DATA$GO2ONT[terms]
  PATHID2EXTID <- GO_DATA$PATHID2EXTID[terms]
  PATHID2EXTID <- lapply(PATHID2EXTID, function(x) {x[x %in% universe]})
  PATHID2NAME <- GO_DATA$PATHID2NAME[terms]
  GO_DATA$EXTID2PATHID <- EXTID2PATHID
  GO_DATA$GO2ONT <- GO2ONT
  GO_DATA$PATHID2EXTID <- PATHID2EXTID
  GO_DATA$PATHID2NAME <- PATHID2NAME

  ## KEGG
  extid2pathid <- clusterProfiler::download_KEGG("hsa", keyType = "uniprot")
  go_data <- extid2pathid$KEGGPATHID2EXTID
  go_data <- go_data[order(go_data$from), ]
  rownames(go_data) <- NULL

  for (batch in names(data)) {
    for (cell_type in names(data[[batch]])) {
      quant_mat <- data[[batch]][[cell_type]]$quant
      cor_mat <- data[[batch]][[cell_type]]$cor

      ## Distances for internal metrics
      Dist_cor <- 1 - cor_mat
      Dist_exp <- dist(quant_mat, method = "euclidean")
      Dist_diff <- dist(assay(scp), method = "euclidean")
       
      # Define file path
      file_name <- paste0(batch, "_", data_name, "_", cell_type)
      file <- paste0(file_name, "_benchmark.rds")
      file_path <- paste0("data/internal_external/", file)
      
      # Save the updated dataframe
      results_df <- readRDS(file_path)
      current <- unique(results_df$method)
      
      results <- list()
      counter <- 1
      
      for (method_name in names(clustering_methods)) {
        
        if (method_name %in% current) next
        
        method <- clustering_methods[[method_name]]
        func <- method$func
        params <- method$params
        input_type <- method$input_type

        # Prepare input data based on method requirements
        input_data <- if (input_type == "correlation") cor_mat else quant_mat
        input_data <- if (method_name == "diffcoex") cor_mat else input_data
        input_data <- if (method_name == "slavov") assay(scp) else input_data
        
        if (method_name == "diffcoex") {
          cor_mat1 <- data[[batch]][[cell_type]]$cor
          other_c_type <- setdiff(names(data[[batch]]), cell_type)
          cor_mat2 <- data[[batch]][[other_c_type]]$cor
        }
        Dist <- if (input_type == "correlation") Dist_cor else Dist_exp
        Dist <- if (method_name == "diffcoex") Dist_cor else Dist
        Dist <- if (method_name == "slavov") Dist_diff else Dist
        

        # Generate all combinations of parameters for the current method
        param_grid <- expand.grid(params, stringsAsFactors = FALSE)

        # Loop over parameter combinations
        for (i in seq_len(nrow(param_grid))) {
          message(paste0(method_name, ": %", 100*i/nrow(param_grid)))
          current_params <- param_grid[i, , drop = FALSE]

          # Perform clustering and score
          if (method_name == "slavov") {
            clustering_result <- do.call(func,
                                         c(list(input_data, colData(scp)$SampleType), current_params))
          } else if (method_name == "diffcoex") {
            clustering_result <- do.call(func, c(list(cor_mat1, cor_mat2), current_params))
          } else {
            clustering_result <- do.call(func, c(list(input_data), current_params))
          }
          
          
          if (length(clustering_result) == 0) {next}

          # Random clustering
          proteins <- rownames(input_data)
          random_clusters_list <- replicate(n_rand, {
            remaining_proteins <- proteins
            lapply(clustering_result, function(cluster) {
              selected <- sample(remaining_proteins, length(cluster))
              remaining_proteins <- setdiff(remaining_proteins, selected)
              selected
            })}, simplify = FALSE)

          # Calculate scores for random clustering
          bhis_rand <- sapply(random_clusters_list, bhi, go_data, universe)

          # Davies-Bouldin Index (Internal)
          clusters <- rep(0, length(rownames(input_data)))
          names(clusters) <- rownames(input_data)
          clusters[names(prot2clust(clustering_result))] <- prot2clust(clustering_result)
          data_ <- input_data
          data_[is.na(data_)] <- 0
          Dist[is.na(Dist)] <- 0
          
          d <- index.DB(data_, clusters, Dist, centrotypes="centroids")$DB
          # DBs for random
          random_clusters_list <- lapply(random_clusters_list, prot2clust)
          DBs_rand <- unlist(mclapply(random_clusters_list, function(c) {
            clusters <- rep(0, length(rownames(input_data)))
            names(clusters) <- rownames(input_data)
            clusters[names(c)] <- c
            index.DB(data_, clusters, Dist, centrotypes="centroids")$DB
          }, mc.cores = cores))

          # Append results
          results[[counter]] <- data.frame(
            method = method_name,
            minCSize = ifelse("minCSize" %in% colnames(current_params), current_params$minCSize, NA),
            type = ifelse("type" %in% colnames(current_params), current_params$type, NA),
            var_thr = ifelse("var_thr" %in% colnames(current_params), current_params$var_thr, NA),
            grid_size = ifelse("grid_size" %in% colnames(current_params), current_params$grid_size, NA),
            n_clust = ifelse("n_clust" %in% colnames(current_params), current_params$n_clust, NA),
            bhi = bhi(clustering_result, go_data, universe),
            bhi_rand = bhis_rand,
            DB = d,
            DB_rand = DBs_rand
          )
          counter <- counter + 1
        }
        results_df <- rbind(results_df, do.call(rbind, results))
        # Define file path
        file_name <- paste0(batch, "_", data_name, "_", cell_type)
        file <- paste0(file_name, "_benchmark.rds")
        file_path <- paste0("data/internal_external/", file)

        # Save the updated dataframe
        saveRDS(results_df, file_path)
        cat(method_name, " completed.", "\n")
      }
    }
  }
}

### ------------------------------------------------------------------------ ###

# Score Distributions, Supplementary 2.1

### ------------------------------------------------------------------------ ###
files <- list.files("data/internal_external/")
for (file in files){
  res <- readRDS(paste0("data/internal_external/", file))
  res <- res[!is.na(res$minCSize), ]

  file <- sub("_benchmark\\.rds", "", file)
  fig_path <- paste0("figures/internal_external/", file, "_")
  ggsave(paste0(fig_path, "hierarchical.svg"),
         create_plot(res, "hierarchical", paste("Hierarchical on", file)), width=12, height=6)
  ggsave(paste0(fig_path, "wgcna.svg"),
         create_plot(res, "wgcna", paste("WGCNA on", file), facet_var = "type"), width=14, height=8)
  ggsave(paste0(fig_path, "som.svg"),
         create_plot(res, "som", paste("SOM on", file), facet_var = "grid_size"), width=16, height=8)
  ggsave(paste0(fig_path, "slavov.svg"),
         create_plot(res, "slavov", paste("Slavov on", file)), width=12, height=8)
  ggsave(paste0(fig_path, "ica_clust.svg"),
         create_plot(res, "ica_clust", paste("ICA_clust on", file), facet_var = "var_thr"), width=12, height=8)
  ggsave(paste0(fig_path, "diffcoex.svg"),
         create_plot(res, "diffcoex", paste("DIFFCOEX on", file)), width=12, height=8)

}

### ------------------------------------------------------------------------ ###

# Z-scores for module detection, Supplementary 2.2

### ------------------------------------------------------------------------ ###
for (file in files){
  res <- readRDS(paste0("data/internal_external/", file))
  res <- res[!is.na(res$minCSize), ]

  file <- sub("_benchmark\\.rds", "", file)
  fig_path <- paste0("figures/internal_external/", "BHI", file)

  p1 <- plot_z(res, "bhi", paste0(file, "\nBHI"), "BHI Z-score", c(-2, 15))
  ggsave(paste0(fig_path, "_z_score.svg"), p1)

  fig_path <- paste0("figures/internal_external/", "DBI", file)
  p2 <- plot_z(res, "DB", paste0(file, "\nDB"), "DB Z-score", c(-50, 10))
  ggsave(paste0(fig_path, "_z_score.svg"), p2)
}

### ------------------------------------------------------------------------ ###

# Figure 2

### ------------------------------------------------------------------------ ###

selected_method <- "hierarchical"
sub_res <- do.call(rbind, lapply(files, function(f) {
  res <- readRDS(paste0("data/internal_external/", f)) %>%
    filter(!is.na(minCSize), method == selected_method)
  res$file <- sub("_benchmark\\.rds", "", basename(f))
  res
}))

p1 <- figure2(sub_res, "bhi", toupper(selected_method), "BHI Z-score", c(-4, 15))
p2 <- figure2(sub_res, "DB", toupper(selected_method), "DBI Z-score", c(-45, 0))

ggsave("figures/internal_external/Fig2.svg", p1 / p2)

### ------------------------------------------------------------------------ ###
