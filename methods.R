## Required packages
library(scpdata)
library(WGCNA)
library(MEGENA)
library(preprocessCore)
library(flashClust)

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


## Simple Unsupervised Non-differential ##
simple <- function(cor_mat, minCSize = 10) {
  geneTree <- hclust(as.dist(1 - cor_mat), 
                     method = "average")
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
  
  message(rho.out)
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
  
  simTOMC1C2 <- TOMsimilarity((abs(AdjMatC1-AdjMatC2)/2)^(sft_thr/2))
  dissTOMC1C2 <- 1 - simTOMC1C2

  geneTreeC1C2 <- flashClust::flashClust(as.dist(dissTOMC1C2), method = "average")
  dynamicModsHybridC1C2 <- cutreeDynamic(dendro = geneTreeC1C2, 
                                         distM = dissTOMC1C2, 
                                         minClusterSize = minCSize)
  return (dynamicModsHybridC1C2)
}


## Test functions
scp <- specht2019v3()
exp_mat <- assay(scp[["proteins"]])[1:200, 1:200]

cor_mat <- WGCNA::cor(t(exp_mat), 
                      method = "pearson", 
                      use = "pairwise.complete.obs")

## Non-differential methods
simple(cor_mat)
wgcna(cor_mat)
megena(exp_mat)

## Differential Methods
exp_mat <- assay(scp[["proteins"]])[1:200, 
                          (ncol(scp[["proteins"]])-200):ncol(scp[["proteins"]])]

cor_mat2 <- WGCNA::cor(t(exp_mat), 
                       method = "pearson", 
                       use = "pairwise.complete.obs")

diffcoex(cor_mat, cor_mat2)
