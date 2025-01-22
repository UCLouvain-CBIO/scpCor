## Required packages
library(scpdata)
library(WGCNA)
library(MEGENA)
library(preprocessCore)
library(flashClust)
library(kohonen)
library(magrittr)
library(dplyr)
library(dynamicTreeCut)
library(fastICA)
library(readr)
library(fdrtool)
library(QUBIC)

## WGCNA ##
wgcna <- function(cor_mat, sft_thr = NA_integer_, type = "unsigned", minCSize = 10) {
  
  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20) 
    sft <- pickSoftThreshold(cor_mat, powerVector = powers)
    sft_thr <- sft$powerEstimate
  }
  
  adjacency <- adjacency(cor_mat, power = sft_thr, type = type)
  TOM <- TOMsimilarity(adjacency, TOMType = type) # TOM calculation
  dissTOM <- 1 - TOM
  
  geneTree <- hclust(as.dist(dissTOM), method = "average")
  dynamicMods <- cutreeDynamic(geneTree, 
                               distM = dissTOM, 
                               minClusterSize = minCSize)
  
  clusters <- as.data.frame(dynamicMods)
  rownames(clusters) <- rownames(cor_mat)
  clusters <- split(rownames(clusters),
                    as.factor(clusters[, 1]), drop = TRUE)
  # clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}


## slavov ##
slavov <- function(cor_mat, minCSize = 10) {
  geneTree <- hclust(as.dist(1 - cor_mat), method = "average")
  dynamicMods <- cutreeDynamic(geneTree, minClusterSize = minCSize)
  clusters <- as.data.frame(dynamicMods)
  rownames(clusters) <- rownames(cor_mat)
  clusters <- split(rownames(clusters), as.factor(clusters[, 1]), drop = TRUE)
  # clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}


## MEGENA ##
megena <- function(mat, FDR.cutoff = 0.05, module.pval = 0.05, hub.pval = 0.05) {
  cor.perm <- 10 # number of perm. for calculating FDRs.
  hub.perm <- 100 # number of perm. for calculating connectivity significance.
  rho.out <- calculate.rho.signed(mat,
                                 n.perm = 10,
                                 FDR.cutoff = FDR.cutoff,
                                 estimator = "pearson",
                                 use.obs = "pairwise.complete.obs",
                                 direction = "absolute",
                                 rho.thresh = NULL, sort.el = TRUE)
  
  if (dim(rho.out$signif.ijw)[1] == 0) {
    return (list())
  }
  ##### calculate PFN
  el <- calculate.PFN(rho.out$signif.ijw,
                      doPar = TRUE,
                      num.cores = 2,
                      keep.track = FALSE)
  
  g <- graph_from_data_frame(el, directed = FALSE)
  ##### perform MCA clustering.
  MEGENA.output <- do.MEGENA(g,
                             mod.pval = module.pval,
                             hub.pval = hub.pval,
                             remove.unsig = TRUE,
                             min.size = 10,
                             max.size = vcount(g)/2,
                             doPar = TRUE,
                             num.cores = 5,
                             n.perm = 100,
                             save.output = FALSE)
  ## Output clusters
  res1 <- MEGENA.output$hub.output$scale.summary.clusters$S1
  res2 <- MEGENA.output$hub.output$scale.summary.clusters$S2
  return(c(res1, res2))
}

## DiffCoEx ##
diffcoex <- function(cor_mat1, cor_mat2, sft_thr = NA_integer_, minCSize = 10) {
  
  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20) 
    sft1 <- pickSoftThreshold(cor_mat1, powerVector = powers)
    sft2 <- pickSoftThreshold(cor_mat2, powerVector = powers)
    if (sft1$powerEstimate == sft2$powerEstimate) {
      sft_thr <- sft1$powerEstimate
    } else {
      sft_thr <- min(sft1$powerEstimate, sft2$powerEstimate)
    }
  }
  
  AdjMatC1 <- sign(cor_mat1)*(cor_mat1)^2
  AdjMatC2 <- sign(cor_mat2)*(cor_mat2)^2
  diag(AdjMatC1) <- 0
  diag(AdjMatC2) <- 0
  
  dissTOMC1C2 <- TOMdist((abs(AdjMatC1-AdjMatC2)/2)^(sft_thr/2))

  geneTreeC1C2 <- flashClust::flashClust(as.dist(dissTOMC1C2), method = "average")
  dynamicModsHybridC1C2 <- cutreeDynamic(dendro = geneTreeC1C2, 
                                         distM = dissTOMC1C2, 
                                         minClusterSize = minCSize)
  
  clusters <- as.data.frame(dynamicModsHybridC1C2)
  rownames(clusters) <- rownames(cor_mat1)
  clusters <- split(rownames(clusters),
                    as.factor(clusters[, 1]), drop = TRUE)
  # clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}

## SOM ##
som <- function(data, minCSize = 5) {
  
  tdata <- t(data)
  Datas <-  as.matrix(scale(data))
  
  ## supersom performs imputation.
  resultsom <- supersom(Datas, somgrid(10, 10, "hexagonal")) 
  
  som_module <- data.frame(feature = rownames(Datas), module = resultsom$unit.classif)
  som_data <- as.matrix(as.data.frame(resultsom$codes))
  
  ############ hclust w/ cutreeDynamic
  cor_dist <- 1 - cor(t(som_data))
  geneTree <- hclust(as.dist(cor_dist), "average")
  cluster_result <- cutreeDynamic(dendro = geneTree,
                                  distM = cor_dist,
                                  minClusterSize = minCSize)
  #############
  som_module$cluster <- NA
  for (i in 1:length(unique(cluster_result))){
    som_module[which(som_module[, 2] %in% which(cluster_result == i)), 3] <- i
  }
  
  clusters <- split(som_module$feature, as.factor(som_module$cluster), drop = TRUE)
  # clusters[["0"]] <- NULL # Remove garbage cluster
  
  return(clusters)
}

## ICA ##
ica_fdr <- function(datExpr, var_thr = 0.5, p_val_thr = 0.05) {
  
  # Singular Value Decomposition (SVD)
  svd_result <- svd(scale(datExpr))
  sing_vals <- svd_result$d
  var_exp <- sing_vals^2 / sum(sing_vals^2)
  cum_var <- cumsum(var_exp)
  
  # Determine number of components
  n_components <- which(cum_var >= 0.5)[1]
  
  res <- fastICA(datExpr, n_components, method = "R", verbose = TRUE)
  
  clusters <- data.frame()
  for (i in 1:ncol(res$S)){
    data <- res$S[, i]
    fdr <- fdrtool(data, statistic = 'normal', cutoff.method = "fndr", plot = FALSE)   
    gene <- names(fdr$pval[fdr$pval < p_val_thr])
    result <- data.frame(features = gene, module = i)
    clusters <- rbind(clusters, result)
  }
  
  clusters <- split(clusters[, 1], as.factor(clusters[, 2]), drop = TRUE)
  return (clusters)
}

## ICAClust ##
ica_clust <- function(datExpr, var_thr = 0.5, mojena = 3.75) {
  
  # Singular Value Decomposition (SVD)
  svd_result <- svd(scale(datExpr))
  sing_vals <- svd_result$d
  var_exp <- sing_vals^2 / sum(sing_vals^2)
  cum_var <- cumsum(var_exp)
  
  # Determine number of components
  n_components <- which(cum_var >= 0.5)[1]
  
  datExpr.ICA <- fastICA(datExpr, n.comp = n_components, method = "C", verbose = TRUE)
  
  hc.ICA <- stats::hclust(dist(datExpr.ICA$S), method = "ward.D", members = NULL)
  
  mojema <- mean(hc.ICA$height) + mojena*sd(hc.ICA$height)
  g <- length(hc.ICA$height[hc.ICA$height > mojema]) + 1
  
  clusters <- cutree(hc.ICA, k = g)
  
  clusters <- as.data.frame(clusters)
  rownames(clusters) <- rownames(datExpr)
  clusters <- split(rownames(clusters), as.factor(clusters[, 1]), drop = TRUE)
  return (clusters)
}

## QUBIC ##
qubic <- function(exp_mat, minCSize = 5, minSSize = 10) {
  # Perform Biclustering with QUBIC2
  res <- biclust(
    exp_mat,
    method = BCQU(),
    o = 20,  # Number of bi-clusters
    f = 0.2,   # Overlap
    k = minSSize, # minimum number of samples
  )
  clusters <- lapply(bicluster(exp_mat, res), rownames)
  clusters <- clusters[lapply(clusters, length) >= minCSize]
  return (clusters)
}

## CoGa ## 
# coga <- function() {
#   
#   
# }

################################################################################
## Test functions w/ missing 
scp <- readRDS(paste0("~/localdata/SCP/scplainer/specht2021_corrected.rds"))
exp_mat <- assay(scp)[, scp$SampleType == "Macrophage"]

cor_mat <- WGCNA::cor(t(exp_mat),
                      method = "pearson",
                      use = "pairwise.complete.obs")

exp_mat <- assay(scp)[, scp$SampleType == "Monocyte"]

cor_mat2 <- WGCNA::cor(t(exp_mat),
                       method = "pearson",
                       use = "pairwise.complete.obs")

# ## Non-differential methods
res_wgcna <- wgcna(cor_mat)
res_megena <- megena(exp_mat)
res_qubic <- qubic(exp_mat)

## Differential Methods
res_diffcoex <- diffcoex(cor_mat, cor_mat2)

################################################################################
## Test functions w/ non missing
scp <- specht2019v3()[["proteins"]]
exp_mat <- assay(scp)[, scp$SampleType == "Macrophage"]

cor_mat <- WGCNA::cor(t(exp_mat),
                      method = "pearson",
                      use = "pairwise.complete.obs")

exp_mat <- assay(scp)[, scp$SampleType == "Monocyte"]

cor_mat2 <- WGCNA::cor(t(exp_mat),
                       method = "pearson",
                       use = "pairwise.complete.obs")

################################################################################
## Non-differential methods
res_slavov <- slavov(cor_mat)
res_som <- som(exp_mat)
res_ica_fdr <- ica_fdr(exp_mat)
res_ica_clust <- ica_clust(exp_mat)


## Differential Methods

