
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
library("patchwork")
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
scplainer <- readRDS("data/specht2021_corrected.rds")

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
                             comBat = list(macro = list(cor = comBat_cor_macro, 
                                                        quant = comBat_macro),
                                           mono = list(cor = comBat_cor_mono, 
                                                       quant = comBat_mono)),
                             scplainer = list(macro = list(cor = scpl_cor_macro, 
                                                           quant = scpl_imp_macro),
                                              mono = list(cor = scpl_cor_mono, 
                                                          quant = scpl_imp_mono)))

### ------------------------------------------------------------------------ ###

### leduc2022_pSCoPE()

### ------------------------------------------------------------------------ ###

## Published Dataset with comBat batch correction
scp <- leduc2022_pSCoPE()
scp <- scp[["proteins_processed"]]
comBat_mela <- assay(scp[, scp$SampleType == "Melanoma"])
comBat_mono <- assay(scp[, scp$SampleType == "Monocyte"])
comBat_cor_mela <- comp_cor(comBat_mela)
comBat_cor_mono <- comp_cor(comBat_mono)

## scplainer corrected data
scplainer <- readRDS("data/leduc2022_pSCoPE_corrected.rds")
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
                            comBat = list(mela = list(cor = comBat_cor_mela, 
                                                      quant = comBat_mela),
                                          mono = list(cor = comBat_cor_mono, 
                                                      quant = comBat_mono)),
                            scplainer = list(mela = list(cor = scpl_cor_mela, 
                                                         quant = scpl_imp_mela),
                                             mono = list(cor = scpl_cor_mono, 
                                                         quant = scpl_imp_mono)))

### ------------------------------------------------------------------------ ###

# Identify modules and their interpretations

### ------------------------------------------------------------------------ ###
cores <- detectCores() - 1
for (data_name in c("specht", "leduc")) {
  data <- datasets[[data_name]]
  scp <- data[["raw"]]$scp
  scplainer <- data[["raw"]]$scplainer
  data[["raw"]] <- NULL
  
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
      input_type = "difexpression"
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
  
  ## Helper function
  enrich_combined <- function(module) {
    enrichGO2(module, GO_DATA, universe = universe, pvalueCutoff = 0.05)$ID
  }
  
  ## Prepare GO_DATA for ORA
  universe <- rownames(scp)
  GO_DATA <- readRDS(paste0("data/GO_DATA.rds"))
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
  
  ## Load existing results
  all_results <- readRDS(paste0("data/overlap_all_", data_name, ".rds"))
  for (batch in names(data)) {
    for (cell_type in names(data[[batch]])) {
      quant_mat <- data[[batch]][[cell_type]]$quant
      cor_mat <- data[[batch]][[cell_type]]$cor
      
      for (method_name in names(clustering_methods)) {
        ## Pass method if it already exists
        current <- unique(sub("_[0-9]+$", "", names(all_results)))
        if (paste0(batch, "_", cell_type, "_", method_name) %in% current) next
        
        method <- clustering_methods[[method_name]]
        func <- method$func
        params <- method$params
        input_type <- method$input_type
        
        input_data <- if (input_type == "correlation") cor_mat else quant_mat
        
        if (method_name == "slavov") {
          if (batch == "scplainer") {
            input_data <- scplainer
          } else {
            input_data <- scp
          }
        } else if (method_name == "diffcoex") {
          cor_mat1 <- data[[batch]][[cell_type]]$cor
          other_c_type <- setdiff(names(data[[batch]]), cell_type)
          cor_mat2 <- data[[batch]][[other_c_type]]$cor
        }
        
        # Generate all combinations of parameters for the current method
        param_grid <- expand.grid(params, stringsAsFactors = FALSE)
        
        # Loop over parameter combinations
        for (i in seq_len(nrow(param_grid))) {
          current_params <- param_grid[i, , drop = FALSE]
          
          ## Detect modules
          if (method_name == "slavov") {
            modules <- do.call(func, c(list(assay(input_data),
                                            colData(input_data)$SampleType),
                                       current_params))
          } else if (method_name == "diffcoex") {
            modules <- do.call(func, c(list(cor_mat1, cor_mat2), current_params))
          } else {
            modules <- do.call(func, c(list(input_data), current_params))
          }
          if (length(modules) == 0) {next}
          
          ## ORA
          interprets <- mclapply(modules, enrich_combined, mc.cores = cores)
          name <- paste(batch, cell_type, method_name, i, sep = "_")
          all_results[[name]] <- list(modules = modules, interprets = interprets)
        }
      }
    }
  }
  saveRDS(all_results, paste0("data/overlap_all_", data_name, ".rds"))
}

### ------------------------------------------------------------------------ ###

## Pre-processing Overlaps (scplainer vs comBat)
### Supplementary Figures 1.1
### ------------------------------------------------------------------------ ###

# Initialize rectangular matrices with NA
init_matrix <- function(rows, cols, default = NA) {
  matrix(default, nrow = length(rows), ncol = length(cols),
         dimnames = list(rows, cols))
}

data_names <- c("specht_macro_", "specht_mono_", "leduc_mela_", "leduc_mono_")
method_names <- c("hierarchical", "slavov", "wgcna", "diffcoex", "som", "ica_clust")
for (data in data_names) {
  if (startsWith(data, prefix = "specht")) {
    all_results <- readRDS("data/overlap_all_specht.rds")
  } else {
    all_results <- readRDS("data/overlap_all_leduc.rds")
  }
  
  c_type <- unlist(strsplit(data, "_"))[2]
  for (m in method_names) {
    b1 <- "comBat"
    b2 <- "scplainer"
    
    file_name <- paste0(data, m, "_", b1, "_", b2, ".svg")
    group1 <- paste0(b1, "_", c_type, "_", m)
    group2 <- paste0(b2, "_", c_type, "_", m)
    
    all_n <- names(all_results)
    sub_n <- all_n[grepl(group1, all_n) | grepl(group2, all_n)]
    sub_results <- all_results[sub_n]
    
    max_module <- init_matrix(sub_n, sub_n)
    mean_module <- init_matrix(sub_n, sub_n)
    median_module <- init_matrix(sub_n, sub_n)
    count_module <- init_matrix(sub_n, sub_n)
    
    max_inter <- init_matrix(sub_n, sub_n)
    mean_inter <- init_matrix(sub_n, sub_n)
    median_inter <- init_matrix(sub_n, sub_n)
    count_inter <- init_matrix(sub_n, sub_n)
    
    # Compute pairwise comparisons
    for (i in seq_along(sub_results)) {
      for (j in seq_along(sub_results)) {
        c1 <- names(sub_results)[i]
        c2 <- names(sub_results)[j]
        
        res1 <- sub_results[[i]]
        res2 <- sub_results[[j]]
        
        JIs_mod <- highest_jaccard(res1$modules, res2$modules)
        JIs_inters <- highest_jaccard(res1$interprets, res2$interprets)
        
        max_module[c1, c2] <- max(JIs_mod, na.rm = TRUE)
        if (is.infinite(max(JIs_mod, na.rm = TRUE))) max_module[c1, c2] <- NA
        mean_module[c1, c2] <- mean(JIs_mod, na.rm = TRUE)
        median_module[c1, c2] <- median(JIs_mod, na.rm = TRUE)
        count_module[c1, c2] <- sum(is.finite(JIs_mod))
        
        max_inter[c1, c2] <- max(JIs_inters, na.rm = TRUE)
        if (is.infinite(max(JIs_inters, na.rm = TRUE))) max_inter[c1, c2] <- NA
        mean_inter[c1, c2] <- mean(JIs_inters, na.rm = TRUE)
        median_inter[c1, c2] <- median(JIs_inters, na.rm = TRUE)
        count_inter[c1, c2] <- sum(is.finite(JIs_inters))
      }
    }
    
    # Generate the plots
    p1 <- plot_heatmap(max_module, "Max Jaccard Index", remove_x = TRUE)
    p2 <- plot_heatmap(mean_module, "Mean Jaccard Index", 
                       show_legend = TRUE, remove_x = TRUE)
    p3 <- plot_heatmap(median_module, "Median Jaccard Index")
    p4 <- plot_count_matrix(count_module, "Number of JI")
    
    p5 <- (p1 | p2) / (p3 | p4)
    
    root <- paste0(getwd(), "/figures/overlap_comparisons/batches/module_")
    ggsave(paste0(root, file_name), p5, width = length(sub_n)/2, 
           height = length(sub_n)/2)
    
    # Generate the plots
    p1 <- plot_heatmap(max_inter, "Max Jaccard Index", remove_x = TRUE)
    p2 <- plot_heatmap(mean_inter, "Mean Jaccard Index", show_legend = TRUE, 
                       remove_x = TRUE)
    p3 <- plot_heatmap(median_inter, "Median Jaccard Index")
    p4 <- plot_count_matrix(count_inter, "Number of JI")
    
    p5 <- (p1 | p2) / (p3 | p4)
    
    root <- paste0(getwd(), "/figures/overlap_comparisons/batches/interprets_")
    ggsave(paste0(root, file_name), p5, width = length(sub_n)/2, 
           height = length(sub_n)/2)
  }
}

### ------------------------------------------------------------------------ ###

## Module Detection Overlaps
### Supplementary Figures 1.2

### ------------------------------------------------------------------------ ###

# Initialize rectangular matrices with NA
init_matrix <- function(rows, cols, default = NA) {
  matrix(default, nrow = length(rows), ncol = length(cols),
         dimnames = list(rows, cols))
}

data_names <- c("specht_macro_", "specht_mono_", "leduc_mela_", "leduc_mono_")
method_names <- c("hierarchical", "slavov", "wgcna", "diffcoex", "som", "ica_clust")
pre_process <- c("comBat", "scplainer")
for (data in data_names) {
  if (startsWith(data, prefix = "specht")) {
    all_results <- readRDS("data/overlap_all_specht.rds")
  } else {
    all_results <- readRDS("data/overlap_all_leduc.rds")
  }
  c_type <- unlist(strsplit(data, "_"))[2]
  
  for (b in pre_process) {
    for (m1_i in seq(1, length(method_names))) {
      for (m2_i in seq(1, length(method_names))) {
        if (m1_i <= m2_i) next
        m1 <- method_names[m1_i]
        m2 <- method_names[m2_i]
        file_name <- paste0(data, b, "_", m1, "_", m2, ".svg")
        group1 <- paste0(b, "_", c_type, "_", m1)
        group2 <- paste0(b, "_", c_type, "_", m2)
        
        all_n <- names(all_results)
        sub_n <- all_n[grepl(group1, all_n) | grepl(group2, all_n)]
        sub_results <- all_results[sub_n]
        
        max_module <- init_matrix(sub_n, sub_n)
        mean_module <- init_matrix(sub_n, sub_n)
        median_module <- init_matrix(sub_n, sub_n)
        count_module <- init_matrix(sub_n, sub_n)
        
        max_inter <- init_matrix(sub_n, sub_n)
        mean_inter <- init_matrix(sub_n, sub_n)
        median_inter <- init_matrix(sub_n, sub_n)
        count_inter <- init_matrix(sub_n, sub_n)
        
        # Compute pairwise comparisons
        for (i in seq_along(sub_results)) {
          for (j in seq_along(sub_results)) {
            c1 <- names(sub_results)[i]
            c2 <- names(sub_results)[j]
            
            res1 <- sub_results[[i]]
            res2 <- sub_results[[j]]
            
            JIs_mod <- highest_jaccard(res1$modules, res2$modules)
            JIs_inters <- highest_jaccard(res1$interprets, res2$interprets)
            
            max_module[c1, c2] <- max(JIs_mod, na.rm = TRUE)
            if (is.infinite(max(JIs_mod, na.rm = TRUE))) max_module[c1, c2] <- NA
            mean_module[c1, c2] <- mean(JIs_mod, na.rm = TRUE)
            median_module[c1, c2] <- median(JIs_mod, na.rm = TRUE)
            count_module[c1, c2] <- sum(is.finite(JIs_mod))
            
            max_inter[c1, c2] <- max(JIs_inters, na.rm = TRUE)
            if (is.infinite(max(JIs_inters, na.rm = TRUE))) max_inter[c1, c2] <- NA
            mean_inter[c1, c2] <- mean(JIs_inters, na.rm = TRUE)
            median_inter[c1, c2] <- median(JIs_inters, na.rm = TRUE)
            count_inter[c1, c2] <- sum(is.finite(JIs_inters))
          }
        }
        
        # Generate the plots
        p1 <- plot_heatmap(max_module, "Max Jaccard Index", remove_x = TRUE, 
                           mod_comp = TRUE)
        p2 <- plot_heatmap(mean_module, "Mean Jaccard Index", 
                           show_legend = TRUE, remove_x = TRUE, mod_comp = TRUE)
        p3 <- plot_heatmap(median_module, "Median Jaccard Index", mod_comp = TRUE)
        p4 <- plot_count_matrix(count_module, "Number of JI", mod_comp = TRUE)
        
        p5 <- (p1 | p2) / (p3 | p4)
        
        root <- paste0(getwd(), "/figures/overlap_comparisons/methods/module_")
        ggsave(paste0(root, file_name), p5, width = length(sub_n)/2, 
               height = length(sub_n)/2)
        
        # Generate the plots
        p1 <- plot_heatmap(max_inter, "Max Jaccard Index", remove_x = TRUE, 
                           mod_comp = TRUE)
        p2 <- plot_heatmap(mean_inter, "Mean Jaccard Index", show_legend = TRUE, 
                           remove_x = TRUE, mod_comp = TRUE)
        p3 <- plot_heatmap(median_inter, "Median Jaccard Index", mod_comp = TRUE)
        p4 <- plot_count_matrix(count_inter, "Number of JI", mod_comp = TRUE)
        
        p5 <- (p1 | p2) / (p3 | p4)
        
        root <- paste0(getwd(), "/figures/overlap_comparisons/methods/interprets_")
        ggsave(paste0(root, file_name), p5, width = length(sub_n)/2, 
               height = length(sub_n)/2)
      }
    }
  }
}

### ------------------------------------------------------------------------ ###

## Figure 1a, 1b, 1c

### ------------------------------------------------------------------------ ###

all_results <- readRDS("data/overlap_all_specht.rds")

# Define comparisons as named pairs for optional plot labeling
comparisons <- list(
  c("comBat_macro_hierarchical_2", "scplainer_macro_hierarchical_2"),
  c("scplainer_macro_hierarchical_2", "scplainer_macro_som_2"),
  c("scplainer_macro_hierarchical_2", "scplainer_macro_hierarchical_4")
)

# Function to generate two plots (modules and interprets)
make_jaccard_plots <- function(name1, name2) {
  res1 <- all_results[[name1]]
  res2 <- all_results[[name2]]
  
  JIs_mod <- highest_jaccard(res1$modules, res2$modules)
  mod_plot <- ggplot(data.frame(Jaccard = JIs_mod), aes(x = Jaccard)) +
    geom_histogram(bins = 20, fill = "#fc8d62", color = "white", alpha = 0.85) +
    xlim(0, 1) +
    labs(title = "Module Protein Overlaps") +
    theme_minimal()
  
  JIs_inter <- highest_jaccard(res1$interprets, res2$interprets)
  inter_plot <- ggplot(data.frame(Jaccard = JIs_inter), aes(x = Jaccard)) +
    geom_histogram(bins = 20, fill = "#fc8d62", color = "white", alpha = 0.85) +
    xlim(0, 1) +
    labs(title = "Module Interpretation Overlaps") +
    theme_minimal()
  
  list(mod_plot, inter_plot)
}

# Generate all plots
all_plots <- lapply(comparisons, function(x) make_jaccard_plots(x[1], x[2]))

wrap_plots(flatten(all_plots), ncol = 2)

# Flatten list and assign plots
p1 <- all_plots[[1]][[1]]
p2 <- all_plots[[1]][[2]]
p3 <- all_plots[[2]][[1]]
p4 <- all_plots[[2]][[2]]
p5 <- all_plots[[3]][[1]]
p6 <- all_plots[[3]][[2]]

# Combine with patchwork layout
p7 <- (p1 | p2) / (p3 | p4) / (p5 | p6)
root <- paste0(getwd(), "/figures/overlap_comparisons/")
ggsave(paste0(root, "Fig1.svg"), p7, width = 7.5, height = 5)

### ------------------------------------------------------------------------ ###

