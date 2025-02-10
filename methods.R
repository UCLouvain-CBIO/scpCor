## Required packages
packages <- c(
  "WGCNA", "MEGENA", "preprocessCore", "flashClust", "kohonen", 
  "magrittr", "dplyr", "dynamicTreeCut", "fastICA", "readr", 
  "fdrtool", "QUBIC", "SNFtool", "NMF", "cluster", 
  "clusterProfiler", "parallel", "scpdata"
)

# Load all packages
lapply(packages, library, character.only = TRUE)

## WGCNA ##
wgcna <- function(cor_mat, sft_thr = NA_integer_, type = "unsigned", minCSize = 5) {
  
  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20)
    sft <- suppressMessages(suppressWarnings(pickSoftThreshold(cor_mat,
                                                               powerVector = powers)))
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
  clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}

## slavov ##
slavov <- function(dataQuant, conds, method = "pearson", minCSize = 5) {
  u_conds <- unique(conds) ## Must be two
  if (length(u_conds) != 2) {
    stop("conds must contain exactly two unique conditions.")
  }
  
  # Filter features observed in less than 30 cells.
  ind1 <- rowSums(!is.na(dataQuant)) >= 30
  
  # Filter features observed in less than 3 cells per condition.
  ind2 <- rep(TRUE, nrow(dataQuant))
  for (c in unique(conds)) {
    ind2 <- (rowSums(!is.na(dataQuant[, conds == c])) >= 4) & ind2
  }
  
  ind3 <- ind1 & ind2
  dataQuant <- dataQuant[ind3, ]
  
  ## Calculate correlations
  r1 <- cor(t(dataQuant[, conds == u_conds[1]]),
            method = method,
            use = "pairwise.complete.obs")
  r2 <- cor(t(dataQuant[, conds == u_conds[2]]),
            method = method,
            use = "pairwise.complete.obs")
  Rd <- r2 - r1
  
  # Subset non-missing and take differences
  no_mis <- rowSums(is.na(Rd)) == 0
  Rd <- Rd[no_mis, no_mis]
  
  # Which features correlations change most
  mean_change <- rowMeans((Rd)^2)
  q <- quantile(mean_change, c(0.5))[[1]]
  most_change <- rownames(Rd)[mean_change > q]
  Rd <- Rd[most_change, most_change]
  
  # Hierarchical clustering
  tree <- hclust(dist(Rd), method = "average")
  cluster_result <- cutreeDynamic(tree, minClusterSize = minCSize)
  
  clusters <- split(rownames(Rd), cluster_result)
  clusters[["0"]] <- NULL # Remove garbage cluster (if necessary)
  
  return(clusters)
}

## MEGENA ##
megena <- function(dataQuant, n.perm = 10, FDR.cutoff = 0.05, estimator = "pearson",
                   direction = "absolute", do.hubAnalysis = TRUE,
                   mod.pval = 0.05,hub.pval = 0.05, remove.unsig = TRUE,
                   min.size = 5) {
  
  # Calculate signed correlation (rho) values with FDR correction
  rho.out <- calculate.rho.signed(
    dataQuant,
    n.perm = n.perm,
    FDR.cutoff = FDR.cutoff,
    estimator = estimator,
    use.obs = "pairwise.complete.obs",
    direction = direction,
    rho.thresh = NULL,
    sort.el = TRUE
  )
  
  # If no significant correlations are found, return an empty list
  if (dim(rho.out$signif.ijw)[1] == 0) {
    return(list())
  }
  
  # Calculate protein-protein interaction network (PFN)
  el <- calculate.PFN(
    rho.out$signif.ijw,
    doPar = TRUE,
    num.cores = 4,
    keep.track = FALSE
  )
  
  # Create a graph object from the protein-protein interaction data
  if (direction == "absolute") {
    g <- graph_from_data_frame(el, directed = FALSE)
  } else {
    g <- graph_from_data_frame(el, directed = TRUE)
  }
  
  # Perform MEGENA's multi-level clustering to identify modules and hubs
  MEGENA.output <- do.MEGENA(
    g,
    do.hubAnalysis = do.hubAnalysis,
    mod.pval = module.pval,
    hub.pval = hub.pval,
    remove.unsig = remove.unsig,
    min.size = min.size,
    max.size = vcount(g) / 2,
    doPar = TRUE,
    num.cores = 4,
    n.perm = n.perm,
    save.output = FALSE
  )
  
  # Return the identified clusters
  res1 <- MEGENA.output$hub.output$scale.summary.clusters$S1
  res2 <- MEGENA.output$hub.output$scale.summary.clusters$S2
  
  return(c(res1, res2))
}

## DiffCoEx ##
diffcoex <- function(corData1, corData2, sft_thr = NA_integer_, minCSize = 5) {
  
  if (is.na(sft_thr)) {
    # Evaluate possible soft-threshold powers
    powers <- c(1:20)
    sft1 <- pickSoftThreshold(corData1, powerVector = powers)
    sft2 <- pickSoftThreshold(corData2, powerVector = powers)
    if (sft1$powerEstimate == sft2$powerEstimate) {
      sft_thr <- sft1$powerEstimate
    } else {
      sft_thr <- min(sft1$powerEstimate, sft2$powerEstimate)
    }
  }
  
  AdjMatC1 <- sign(corData1)*(corData1)^2
  AdjMatC2 <- sign(corData2)*(corData2)^2
  diag(AdjMatC1) <- 0
  diag(AdjMatC2) <- 0
  
  dissTOMC1C2 <- TOMdist((abs(AdjMatC1-AdjMatC2)/2)^(sft_thr/2))
  
  geneTreeC1C2 <- flashClust::flashClust(as.dist(dissTOMC1C2), method = "average")
  dynamicModsHybridC1C2 <- cutreeDynamic(dendro = geneTreeC1C2,
                                         distM = dissTOMC1C2,
                                         minClusterSize = minCSize)
  clusters <- as.data.frame(dynamicModsHybridC1C2)
  rownames(clusters) <- rownames(corData1)
  clusters <- split(rownames(clusters),
                    as.factor(clusters[, 1]), drop = TRUE)
  clusters[["0"]] <- NULL # Remove garbage cluster
  return (clusters)
}

## SOM ##
som <- function(dataQuant, minCSize = 5) {
  # Transpose and scale the data for SOM processing
  dataQuant <- as.matrix(dataQuant)
  
  # Perform SOM with imputation using the supersom function
  resultsom <- supersom(dataQuant, somgrid(10, 10, "hexagonal"))
  
  # Create a dataframe for the SOM results
  som_module <- data.frame(feature = rownames(dataQuant),
                           module = resultsom$unit.classif)
  
  # Retrieve the SOM codes
  som_dataQuant <- as.matrix(as.data.frame(resultsom$codes))
  
  # Hierarchical clustering based on correlation distance
  cor_dist <- 1 - cor(t(som_dataQuant))  # Compute correlation distance
  geneTree <- hclust(as.dist(cor_dist), "average")  # Perform hierarchical clustering
  
  # Apply dynamic tree cutting to identify clusters
  cluster_result <- cutreeDynamic(dendro = geneTree,
                                  distM = cor_dist,
                                  minClusterSize = minCSize)
  
  # Assign clusters to the SOM module
  som_module$cluster <- NA
  for (i in 1:length(unique(cluster_result))) {
    som_module[which(som_module[, "module"] %in% which(cluster_result == i)), "cluster"] <- i
  }
  
  # Split features into clusters
  clusters <- split(som_module$feature, as.factor(som_module$cluster), drop = TRUE)
  
  # Optionally remove any empty clusters (not necessary if minCSize is enforced)
  clusters[["0"]] <- NULL  # Remove garbage clusters
  
  return(clusters)
}

## ICA ##
ica_fdr <- function(dataQuant, var_thr = 0.5, p_val_thr = 0.05) {
  
  # Singular Value Decomposition (SVD) to calculate variance explained
  svd_result <- svd(scale(dataQuant))
  sing_vals <- svd_result$d
  var_exp <- sing_vals^2 / sum(sing_vals^2)  # Variance explained by each singular value
  cum_var <- cumsum(var_exp)  # Cumulative variance explained
  
  # Determine the number of components based on the variance threshold
  n_components <- which(cum_var >= var_thr)[1]
  
  # Apply ICA to the data with the determined number of components
  res <- fastICA(dataQuant, n_components, method = "R", verbose = TRUE)
  
  # Initialize an empty data frame to store clusters
  clusters <- data.frame()
  
  # Loop over the independent components and calculate FDR for each
  for (i in 1:ncol(res$S)){
    data <- res$S[, i]  # Extract the independent component
    fdr <- fdrtool(data, statistic = 'normal', cutoff.method = "fndr", plot = FALSE)  # Perform FDR calculation
    significant_genes <- names(fdr$pval[fdr$pval < p_val_thr])  # Identify significant features (genes)
    
    # Store the significant genes and their corresponding module number
    result <- data.frame(features = significant_genes, module = i)
    clusters <- rbind(clusters, result)  # Append results
  }
  
  # Split the clusters by module and return them as a list
  clusters_split <- split(clusters[, 1], as.factor(clusters[, 2]), drop = TRUE)
  return(clusters_split)
}

## ICAClust ##
ica_clust <- function(dataQuant, var_thr = 0.5, minCSize = 5) {
  
  # Singular Value Decomposition (SVD) to calculate variance explained
  svd_result <- svd(scale(dataQuant))
  sing_vals <- svd_result$d
  var_exp <- sing_vals^2 / sum(sing_vals^2)  # Variance explained by each singular value
  cum_var <- cumsum(var_exp)  # Cumulative variance explained
  
  # Determine the number of components based on the variance threshold
  n_components <- which(cum_var >= var_thr)[1]
  
  # Perform Independent Component Analysis (ICA)
  dataQuant.ICA <- fastICA(dataQuant, n.comp = n_components, method = "C", verbose = TRUE)
  
  # Hierarchical clustering on ICA components
  hc.ICA <- stats::hclust(dist(dataQuant.ICA$S), method = "ward.D")
  
  # Apply the Mojena rule to determine the number of clusters
  # mojena_cutoff <- mean(hc.ICA$height) + mojena * sd(hc.ICA$height)
  # g <- length(hc.ICA$height[hc.ICA$height > mojena_cutoff]) + 1
  #
  # # Cut the dendrogram to form clusters
  # clusters <- cutree(hc.ICA, k = g)
  
  # Apply dynamic tree cutting to identify clusters
  dynamicMods <- suppressMessages(suppressWarnings(cutreeDynamic(dendro = hc.ICA,
                                                                 minClusterSize = minCSize)))
  
  # Convert clustering results to a data frame
  clusters <- as.data.frame(dynamicMods)
  rownames(clusters) <- rownames(dataQuant)
  
  # Split features into clusters
  clusters <- split(rownames(dataQuant), as.factor(clusters[, 1]), drop = TRUE)
  
  clusters[["0"]] <- NULL
  return(clusters)
}

## QUBIC ##
qubic <- function(dataQuant, minCSize = 5, minSSize = 10, overlap = 0.2,
                  n_biclust = 20) {
  
  # Perform bi-clustering with QUBIC method
  res <- biclust(
    dataQuant,
    method = BCQU(),
    o = n_biclust,      # Number of bi-clusters to generate
    f = overlap, # Overlap between clusters
    k = minSSize # Minimum number of samples per cluster
  )
  
  # Extract feature names (rows) for each cluster and filter based on minCSize
  clusters <- lapply(bicluster(dataQuant, res), rownames)
  clusters <- clusters[lapply(clusters, length) >= minCSize]
  
  # Return the filtered clusters
  return(clusters)
}

## NMF Clustering
nmf_clust <- function(dataQuant, n_clust) {
  tdata <- t(dataQuant)
  Data_rank <- apply(tdata, 2, rank)
  Data_rank <- scale(Data_rank, scale = TRUE, center = FALSE)
  
  cluster_number=10
  
  res <- nmf(Data_rank, cluster_number)
  
  cluster_result <- NULL
  for (i in 1:ncol(coef(res))){
    cluster_result <- c(cluster_result, which.max(coef(res)[,i]))
  }
  
  res <- split(rownames(dataQuant), cluster_result)
  
  return (res)
}

## Spectral Clustering
spectral_clust <- function(dataQuant, n_clust, type = 3, minCSize = 5) {
  Distaa <-  (dist2(as.matrix(dataQuant), as.matrix(dataQuant)))^(1/2)
  W1 <- affinityMatrix(Distaa, 20, 0.5)
  
  # spectralClustering
  cluster_result <- spectralClustering(affinity = W1, K = n_clust, type = type)
  
  # Create the named list where keys are cluster names and values are protein IDs
  res <- split(rownames(W1), cluster_result)
  
  res <- res[lapply(res, length) > minCSize]
  names(res) <- 1:length(res)
  
  return (res)
}

## Agglomerative Clustering
agglomerative <- function(corData, minCSize = 5, method = "complete"){
  
  hc <- agnes(corData, method = method)
  
  cluster_result <- cutreeDynamic(as.hclust(hc), minClusterSize = minCSize)
  
  clusters <- split(rownames(corData), cluster_result)
  
  clusters[["0"]] <- NULL # Remove garbage cluster
  
  return(clusters)
}

## Hierarchical Clustering
hierarchical <- function(corData, minCSize = 5, method = "complete") {
  # Perform hierarchical clustering on the distance matrix (1 - correlation)
  geneTree <- hclust(as.dist(1 - corData), method = method)
  
  # Apply dynamic tree cutting to identify clusters
  dynamicMods <- suppressMessages(suppressWarnings(cutreeDynamic(dendro = geneTree,
                                                                 minClusterSize = minCSize)))
  
  # Convert clustering results to a data frame
  clusters <- as.data.frame(dynamicMods)
  rownames(clusters) <- rownames(corData)
  
  # Split features into clusters
  clusters <- split(rownames(clusters), as.factor(clusters[, 1]), drop = TRUE)
  
  clusters[["0"]] <- NULL # Remove garbage cluster
  
  return(clusters)
}

## Biological scores for list of modules
score_modules <- function(modules, universe = NULL) {
  if (is.null(universe)) universe <- unique(unlist(modules))
  universe <- as.character(universe)
  
  enrich_combined <- function(prots) {
    kegg <- enrichKEGG(gene = prots, organism = "hsa",
                       keyType = "uniprot", universe = universe)
    
    if (length(kegg$ID) > 0 & sum(kegg$p.adjust < 0.05) > 0) {
      adj_pvals <- kegg$p.adjust
      sig <- adj_pvals < 0.05
      n_terms <- sum(sig)
      
      sum_log_pvals <- if (n_terms) sum(-log2(adj_pvals[sig])) else 0
      gene_ids <- if (n_terms) kegg$geneID[sig] else character()
      
      unique_genes <- if (length(gene_ids)) unique(unlist(strsplit(gene_ids, "/"))) else character()
      ar_score <- if (length(unique_genes)) length(unique_genes)/length(prots) else 0
      
      return (list(n_terms = n_terms, sum_log_pvals = sum_log_pvals,
                   has_terms = n_terms > 0, ar_score = ar_score))
    } else {
      return (list(n_terms = 0L, sum_log_pvals = 0,
                   has_terms = FALSE, ar_score = 0))
    }
    
  }
  
  results <- mclapply(modules, enrich_combined, mc.cores = detectCores())
  n_enriched_clust <- sum(sapply(results, function(x) x$has_terms))
  n_enriched_terms <- sum(sapply(results, function(x) x$n_terms))
  sum_pvals <- sum(sapply(results, function(x) x$sum_log_pvals))
  
  kpes <- if (n_enriched_terms) (n_enriched_clust/n_enriched_terms) * sum_pvals else 0
  ar <- sum(sapply(results, function(x) x$ar_score))
  
  list(kpes = kpes, ar = ar)
}

## Complete Correlation Matrix
comp_cor <- function(dataQuant, method = "pearson") {
  if (any(is.na(dataQuant))){
    to_keep <- rowSums(is.na(dataQuant))/ncol(dataQuant) < 0.8
    dataQuant <- dataQuant[to_keep, ]
    for (i in seq(1, nrow(dataQuant) - 2)) {
      cor_mat <- cor(t(dataQuant), method = method, use = "pairwise.complete.obs")
      if (!any(is.na(cor_mat))){
        return (cor_mat)
      }
      to_remove <- which.max(rowSums(is.na(dataQuant))/ncol(dataQuant))
      dataQuant <- dataQuant[-to_remove, ]
    }
  } else {
    return (cor(t(dataQuant), method = method, use = "pairwise.complete.obs"))
  }
  return (NULL)
}

## CoGa ## 
# coga <- function() {
#   
#   
# }

################################################################################
## Test functions
scp <- readRDS(paste0("~/localdata/SCP/scplainer/specht2021_corrected.rds"))

exp_mat <- assay(scp)[, scp$SampleType == "Macrophage"]
cor_mat <- comp_cor(exp_mat)

exp_mat2 <- assay(scp)[, scp$SampleType == "Monocyte"]
cor_mat2 <- comp_cor(exp_mat)

common <- intersect(rownames(cor_mat), rownames(cor_mat2))

cor_mat <- cor_mat[common, common]
cor_mat2 <- cor_mat2[common, common]
exp_mat <- exp_mat[common, ]
exp_mat2 <- exp_mat2[common, ]

# ## Non-differential methods
res_wgcna <- wgcna(cor_mat)
res_hierarchical <- hierarchical(cor_mat)
res_agglomerative <- agglomerative(cor_mat)
# res_megena <- megena(exp_mat) # Too slow
res_qubic <- qubic(exp_mat)
res_nmf_clust <- nmf_clust(exp_mat)

## Differential Methods
res_diffcoex <- diffcoex(cor_mat, cor_mat2)
res_slavov <- slavov(dataQuant = assay(scp), scp$SampleType)

## Imputation Required methods
exp_mat[is.na(exp_mat)] <- 0
res_som <- som(exp_mat)
res_ica_fdr <- ica_fdr(exp_mat)
res_ica_clust <- ica_clust(exp_mat)
res_spectral_clust <- spectral_clust(exp_mat, n_clust = 10)
