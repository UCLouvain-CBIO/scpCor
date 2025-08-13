library("dynamicTreeCut")
library("kohonen")
library("WGCNA")
library("flashClust")
library("clValid")
library("DOSE") ## For enrichGO2
library("fastICA")
library("ggplot2")


####---- Module Detection Functions ----####

## These functions used to detect modules:

hierarchical <- function(corData, minCSize = 5, method = "average") {
  # Perform hierarchical clustering on the distance matrix (1 - correlation)
  geneTree <- hclust(as.dist(1 - corData), method = method)
  
  # Apply dynamic tree cutting to identify modules
  dynamicMods <- cutreeDynamic(dendro = geneTree, minClusterSize = minCSize)
  
  # Convert clustering results to a data frame
  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(corData)
  
  # Split features into modules
  modules <- split(rownames(modules), as.factor(modules[, 1]), drop = TRUE)
  
  # Remove garbage cluster (if necessary)
  modules[["0"]] <- NULL
  
  return(modules)
}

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
  
  modules <- split(rownames(Rd), cluster_result)
  
  modules[["0"]] <- NULL # Remove garbage cluster (if necessary)
  
  return(modules)
  
}

som <- function(dataQuant, minCSize = 5, grid_size = 5) {
  dataQuant <- as.matrix(dataQuant)
  
  # Perform SOM using the supersom function
  resultsom <- supersom(dataQuant, somgrid(grid_size, grid_size, "hexagonal"))
  
  # Create a dataframe for the SOM results
  som_module <- data.frame(feature = rownames(resultsom$data[[1]]),
                           module = resultsom$unit.classif)
  
  ## Drop small modules below minCSize
  keep <- names(table(som_module$module)[table(som_module$module) >= minCSize])
  som_module <- som_module[som_module$module %in% as.numeric(keep), ]
  
  # Split features into modules
  modules <- split(som_module$feature, as.factor(som_module$module), drop = TRUE)
  
  return(modules)
}

wgcna <- function(cor_mat, sft_thr = NA_integer_, type = "unsigned", 
                  minCSize = 5) {
  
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
  
  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(cor_mat)
  modules <- split(rownames(modules), as.factor(modules[, 1]), drop = TRUE)
  modules[["0"]] <- NULL # Remove garbage cluster
  return (modules)
}

diffcoex <- function(corData1, corData2, sft_thr = NA_integer_, minCSize = 5) {
  
  shared <- intersect(rownames(corData1), rownames(corData2))
  
  if (length(shared) == 0) {
    return (NULL)
  }
  corData1 <- corData1[shared, shared]
  corData2 <- corData2[shared, shared]
  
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
  
  # Apply dynamic tree cutting to identify modules
  dynamicMods <- cutreeDynamic(dendro = hc.ICA, minClusterSize = minCSize)
  
  # Convert clustering results to a data frame
  modules <- as.data.frame(dynamicMods)
  rownames(modules) <- rownames(dataQuant)
  
  # Split features into modules
  modules <- split(rownames(dataQuant), as.factor(modules[, 1]), drop = TRUE)
  
  modules[["0"]] <- NULL
  return(modules)
}

## This function calculate external metric Biological Homogeneity Index:

bhi <- function(modules, go_data, universe = NULL) {
  # Define the universe of genes
  if (is.null(universe)) universe <- unique(unlist(modules))
  universe <- as.character(universe)
  
  data_filtered <- subset(go_data, to %in% universe)
  
  # Create a binary annotation matrix (genes x pathways)
  annot <- as.matrix(table(data_filtered$to, data_filtered$from) > 0)
  
  # Assign cluster memberships
  memberships <- unlist(lapply(names(modules), function(cluster_id) {
    setNames(rep(as.integer(cluster_id), length(modules[[cluster_id]])),
             modules[[cluster_id]])
  }))
  
  # Extend annotations to include genes not annotated.
  to_add <- names(memberships)[!(names(memberships) %in% rownames(annot))]
  mat <- matrix(FALSE,
                nrow = length(to_add),
                ncol = length(colnames(annot)),
                dimnames = list(to_add, colnames(annot)))
  annot <- rbind(annot, mat)
  
  # Add non-clustered genes (assign to cluster 0)
  non_clustered <- setdiff(rownames(annot), names(memberships))
  memberships <- c(memberships, setNames(rep(0, length(non_clustered)), non_clustered))
  
  # Ensure memberships are ordered to match the annotation matrix
  memberships <- memberships[match(rownames(annot), names(memberships))]
  
  return (tryCatch({BHI(memberships, annot)}, error = function(e) {return(0)}))
}

## Custom Plotting Functions

plot_heatmap <- function(mat, title, option = "B", vals = FALSE, 
                         show_legend = FALSE, remove_x = FALSE, 
                         mod_comp = FALSE) {
  if (mod_comp) {
    short_names <- sub(".*_([^_]+_[^_]+)$", "\\1", rownames(mat))
    dimnames(mat) <- list(short_names, short_names)
  } else {
    short_names <- sub("^([^_]+).*_(\\d+)$", "\\1_\\2", rownames(mat))
    dimnames(mat) <- list(short_names, short_names)
  }
  
  mat_long <- melt(mat, na.rm = TRUE)
  p <- ggplot(mat_long, aes(x = Var2, y = Var1, fill = value)) +
    geom_tile(color = "white") +
    scale_color_manual(values = c("TRUE" = "black", "FALSE" = "white"), guide = "none") +
    scale_fill_viridis_c(na.value = "grey90", option = option, limits = c(0, 1)) +
    labs(x = NULL, y = NULL, title = title, fill = "Jaccard") +
    theme_minimal() +
    theme(axis.text.x = if (remove_x) element_blank() else element_text(angle = 45, hjust = 1),
          axis.text.y = element_text())
  if (vals) {
    p <- p + geom_text(aes(label = round(value, 2), color = value > 0.4), size = 3) 
  }
  
  if (!show_legend) {
    p <- p + guides(fill = "none")
  }
  
  return (p)
}

plot_count_matrix <- function(mat, title, mod_comp = FALSE) {
  if (mod_comp) {
    short_names <- sub(".*_([^_]+_[^_]+)$", "\\1", rownames(mat))
    dimnames(mat) <- list(short_names, short_names)
  } else {
    short_names <- sub("^([^_]+).*_(\\d+)$", "\\1_\\2", rownames(mat))
    dimnames(mat) <- list(short_names, short_names)
  }
  
  mat_long <- melt(mat, na.rm = TRUE)
  ggplot(mat_long, aes(x = Var2, y = Var1)) +
    geom_tile(fill = "white", color = "grey70") +
    geom_text(aes(label = value), size = 2) +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), 
          axis.text.y = element_text(),
          panel.grid = element_blank())
}

create_plot <- function(data, method, title, facet_var = NULL) {
  mets <- c("bhi", "DB")
  res <- list()
  data <- data[data$method == method, ]
  
  for (y_var in mets) {
    y_rand_var <- paste0(y_var, "_rand")
    
    # Only show legend for DB plot (right side)
    show_legend <- ifelse(y_var == "DB", "right", "none")
    
    p <- ggplot(data, aes(x = factor(minCSize))) +
      geom_violin(aes(y = .data[[y_rand_var]], fill = "Random Distribution"), 
                  alpha = 0.5, show.legend = (y_var == "DB")) +
      geom_point(aes(y = .data[[y_var]], color = "Observed Value"), 
                 size = 2, show.legend = (y_var == "DB")) +
      scale_fill_manual(values = c("Random Distribution" = "red")) +
      scale_color_manual(values = c("Observed Value" = "green")) +
      theme_minimal() +
      labs(title = ifelse(y_var == "bhi", title, ""),
           x = "minCSize", 
           y = y_var) +
      theme(plot.title = element_text(hjust = 0.5),
            legend.position = show_legend,
            legend.title = element_blank())
    
    if (!is.null(facet_var)) {
      p <- p + facet_wrap(as.formula(paste("~", facet_var)), labeller = label_value)
    }
    res[[y_var]] <- p
  }
  
  # Combine plots side by side
  gridExtra::grid.arrange(grobs = res, ncol = 2)
}

plot_z <- function(data, col, title, y_label, y_lim) {
  col_rand <- paste0(col, "_rand")
  
  res_sub <- data %>%
    filter(get(col) != 0, get(col_rand) != 0) %>%
    filter(!is.na(get(col)), !is.na(get(col_rand))) %>%
    group_by(method, minCSize, type, grid_size, var_thr) %>%
    mutate(
      # Check if all values are equal
      all_equal = (length(unique(get(col_rand))) == 1),
      
      # Conditional normality p-value
      p_value = ifelse(all_equal, 1, shapiro.test(get(col_rand))$p.value),
      
      # Calculate z-score if normal, else NA
      z_score = ifelse(!all_equal & p_value > 0.1,
        (get(col) - mean(get(col_rand))) / sd(get(col_rand)), NA)
    ) %>% 
    ungroup() %>%
    dplyr::select(method, minCSize, type, grid_size, var_thr, z_score) %>%
    distinct()
  
  ggplot(res_sub, aes(x = method, y = z_score)) +
    geom_boxplot() +
    labs(title = title,
         x = "Methods",
         y = y_label) +
    coord_cartesian(ylim = y_lim) +
    theme_minimal()
}

figure2 <- function(data, col, title, y_label, y_lim) {
  col_rand <- paste0(col, "_rand")
  res_sub <- data %>%
    filter(get(col) != 0, get(col_rand) != 0) %>%
    filter(!is.na(get(col)), !is.na(get(col_rand))) %>%
    group_by(method, minCSize, type, grid_size, file) %>%
    mutate(
      # Check if all values are equal
      all_equal = (length(unique(get(col_rand))) == 1),
      
      # Conditional normality p-value
      p_value = ifelse(all_equal, 1, shapiro.test(get(col_rand))$p.value),
      
      # Calculate z-score if normal, else NA
      z_score = ifelse(!all_equal & p_value > 0.1,
                       (get(col) - mean(get(col_rand))) / sd(get(col_rand)), NA)
    ) %>% 
    ungroup() %>%
    dplyr::select(method, minCSize, type, grid_size, file, z_score) %>%
    distinct() %>%
    mutate(data_type = sub("^(comBat|scplainer)_", "", file),
           pre_process = sub("_(.*)$", "", file))
  
  ggplot(res_sub, aes(x = data_type, fill = pre_process, y = z_score)) +
    geom_boxplot() +
    labs(title = title,
         x = "",
         y = y_label) +
    coord_cartesian(ylim = y_lim) +
    theme_minimal()
}

## Jaccard Index Functions

jaccard <- function(a, b) {
  union <- length(a) + length(b) - length(intersect(a, b))
  return ((length(intersect(a, b)))/union)
}

highest_jaccard <- function(modules1, modules2) {
  if (length(modules1) == 0 | length(modules2) == 0) return (NA)
  
  num_rows <- length(modules1)*length(modules2)
  df_match <- data.frame(
    modules1 = numeric(num_rows),
    modules2 = numeric(num_rows),
    JI = numeric(num_rows))
  
  k <- 1
  for (i in 1:length(modules1)) {
    c1 <- modules1[[i]]
    for (j in 1:length(modules2)){
      c2 <- modules2[[j]]
      df_match[k, "modules1"] <- i
      df_match[k, "modules2"] <- j
      df_match[k, "JI"] <- jaccard(c1, c2)
      k <- k + 1
    }
  }
  
  df_match <- df_match[rev(order(df_match$JI)), ]
  rownames(df_match) <- NULL
  df_match <- df_match[!duplicated(df_match$modules1), ]
  if (length(modules1) > length(modules2)) {
    JIs <- df_match$JI
    JIs <- JIs[!is.na(JIs)]
    return (JIs[1:length(modules2)])
  } else {
    return (df_match$JI)
  }
}

## Calculate complete correlation matrix

comp_cor <- function(dataQuant, method = "pearson", pNA = 0.8) {
  if (any(is.na(dataQuant))){
    to_keep <- rowSums(is.na(dataQuant))/ncol(dataQuant) < pNA
    dataQuant <- dataQuant[to_keep, ]
    for (i in seq(1, nrow(dataQuant) - 2)) {
      cor_mat <- cor(t(dataQuant), method = method, use = "pairwise.complete.obs")
      if (!any(is.na(cor_mat))){
        message(paste("i =", i))
        return (cor_mat)
      }
      to_remove <- which.max(rowSums(is.na(dataQuant))/ncol(dataQuant))
      dataQuant <- dataQuant[-to_remove, ]
    }
  } else {
    message("No iterative removal")
    return (cor(t(dataQuant), method = method, use = "pairwise.complete.obs"))
  }
  return (NULL)
}


## Enrichment using GO_DATA objects 

enrichGO2 <- function (gene, GO_DATA, ont = "ALL", pvalueCutoff = 0.05,
                       pAdjustMethod = "BH", universe, qvalueCutoff = 0.2, minGSSize = 10,
                       maxGSSize = 500, readable = FALSE, pool = FALSE) {
  ont %>% toupper
  ont <- match.arg(ont, c("BP", "MF", "CC", "ALL"))
  # GO_DATA <- get_GO_data(OrgDb, ont, keyType)
  if (missing(universe))
    universe <- NULL
  if (ont == "ALL" && !pool) {
    lres <- lapply(c("BP", "CC", "MF"), function(ont) suppressMessages(enrichGO2(gene = gene,
                                                                                 GO_DATA = GO_DATA,
                                                                                 ont = ont,
                                                                                 pvalueCutoff = pvalueCutoff,
                                                                                 pAdjustMethod = pAdjustMethod,
                                                                                 universe = universe)))
    lres <- lres[!vapply(lres, is.null, logical(1))]
    if (length(lres) == 0)
      return(NULL)
    df <- do.call("rbind", lapply(lres, as.data.frame))
    geneSets <- lres[[1]]@geneSets
    if (length(lres) > 1) {
      for (i in 2:length(lres)) {
        geneSets <- append(geneSets, lres[[i]]@geneSets)
      }
    }
    res <- lres[[1]]
    res@result <- df
    res@geneSets <- geneSets
  }
  else {
    ## Subset GO_DATA by ont type
    GO_DATA_ <- as.environment(as.list(GO_DATA, all.names=TRUE)) ## Deep copy
    ont <- GO_DATA_$GO2ONT == ont
    terms <- names(ont[ont])
    
    GO_DATA_$EXTID2PATHID <- lapply(GO_DATA_$EXTID2PATHID, function(x) x[x %in% terms])
    GO_DATA_$PATHID2EXTID <- GO_DATA_$PATHID2EXTID[names(GO_DATA_$PATHID2EXTID) %in% terms]
    GO_DATA_$PATHID2NAME <- GO_DATA_$PATHID2NAME[names(GO_DATA_$PATHID2NAME) %in% terms]
    
    res <- enricher_internal(gene, pvalueCutoff = pvalueCutoff,
                             pAdjustMethod = pAdjustMethod, universe = universe,
                             qvalueCutoff = qvalueCutoff, minGSSize = minGSSize,
                             maxGSSize = maxGSSize, USER_DATA = GO_DATA_)
    if (is.null(res))
      return(res)
  }
  # if (keyType == "SYMBOL") {
  #   res@readable <- TRUE
  # }
  # res@keytype <- keyType
  # res@organism <- get_organism(OrgDb)
  # if (readable) {
  #   res <- setReadable(res, OrgDb)
  # }
  # res@ontology <- ont
  # if (ont == "ALL") {
  #   res <- add_GO_Ontology(res, GO_DATA)
  # }
  return(res)
}

## HELPER FUNCTIONS

enricher_internal <- function(gene,
                              pvalueCutoff,
                              pAdjustMethod="BH",
                              universe = NULL,
                              minGSSize=10,
                              maxGSSize=500,
                              qvalueCutoff=0.2,
                              USER_DATA){
  
  ## query external ID to Term ID
  gene <- as.character(unique(gene))
  qExtID2TermID <- EXTID2TERMID(gene, USER_DATA)
  qTermID <- unlist(qExtID2TermID)
  if (is.null(qTermID)) {
    message("--> No gene can be mapped....")
    
    p2e <- get("PATHID2EXTID", envir=USER_DATA)
    sg <- unlist(p2e[1:10])
    sg <- sample(sg, min(length(sg), 6))
    message("--> Expected input gene ID: ", paste0(sg, collapse=','))
    
    message("--> return NULL...")
    return(NULL)
  }
  
  ## Term ID -- query external ID association list.
  qExtID2TermID.df <- data.frame(extID=rep(names(qExtID2TermID),
                                           times=lapply(qExtID2TermID, length)),
                                 termID=qTermID)
  qExtID2TermID.df <- unique(qExtID2TermID.df)
  
  qTermID2ExtID <- with(qExtID2TermID.df,
                        split(as.character(extID), as.character(termID)))
  
  extID <- ALLEXTID(USER_DATA)
  if (missing(universe))
    universe <- NULL
  if(!is.null(universe)) {
    if (is.character(universe)) {
      extID <- intersect(extID, universe)
    } else {
      ## https://github.com/YuLab-SMU/clusterProfiler/issues/217
      message("`universe` is not in character and will be ignored...")
    }
  }
  
  qTermID2ExtID <- lapply(qTermID2ExtID, intersect, extID)
  
  ## Term ID annotate query external ID
  qTermID <- unique(names(qTermID2ExtID))
  
  
  termID2ExtID <- TERMID2EXTID(qTermID, USER_DATA)
  termID2ExtID <- lapply(termID2ExtID, intersect, extID)
  
  geneSets <- termID2ExtID
  
  idx <- get_geneSet_index(termID2ExtID, minGSSize, maxGSSize)
  
  if (sum(idx) == 0) {
    msg <- paste("No gene set have size >", minGSSize, "...")
    message(msg)
    message("--> return NULL...")
    return (NULL)
  }
  
  termID2ExtID <- termID2ExtID[idx]
  qTermID2ExtID <- qTermID2ExtID[idx]
  qTermID <- unique(names(qTermID2ExtID))
  
  ## prepare parameter for hypergeometric test
  k <- sapply(qTermID2ExtID, length)
  k <- k[qTermID]
  M <- sapply(termID2ExtID, length)
  M <- M[qTermID]
  
  N <- rep(length(extID), length(M))
  ## n <- rep(length(gene), length(M)) ## those genes that have no annotation should drop.
  n <- rep(length(qExtID2TermID), length(M))
  args.df <- data.frame(numWdrawn=k-1, ## White balls drawn
                        numW=M,        ## White balls
                        numB=N-M,      ## Black balls
                        numDrawn=n)    ## balls drawn
  
  
  ## calcute pvalues based on hypergeometric model
  pvalues <- apply(args.df, 1, function(n)
    phyper(n[1], n[2], n[3], n[4], lower.tail=FALSE)
  )
  
  ## gene ratio and background ratio
  GeneRatio <- apply(data.frame(a=k, b=n), 1, function(x)
    paste(x[1], "/", x[2], sep="", collapse="")
  )
  BgRatio <- apply(data.frame(a=M, b=N), 1, function(x)
    paste(x[1], "/", x[2], sep="", collapse="")
  )
  
  
  Over <- data.frame(ID = as.character(qTermID),
                     GeneRatio = GeneRatio,
                     BgRatio = BgRatio,
                     pvalue = pvalues,
                     stringsAsFactors = FALSE)
  
  p.adj <- p.adjust(Over$pvalue, method=pAdjustMethod)
  qobj <- tryCatch(qvalue(p=Over$pvalue, lambda=0.05, pi0.method="bootstrap"), error=function(e) NULL)
  
  if (class(qobj) == "qvalue") {
    qvalues <- qobj$qvalues
  } else {
    qvalues <- NA
  }
  
  geneID <- sapply(qTermID2ExtID, function(i) paste(i, collapse="/"))
  geneID <- geneID[qTermID]
  Over <- data.frame(Over,
                     p.adjust = p.adj,
                     qvalue = qvalues,
                     geneID = geneID,
                     Count = k,
                     stringsAsFactors = FALSE)
  
  Description <- TERM2NAME(qTermID, USER_DATA)
  
  if (length(qTermID) != length(Description)) {
    idx <- qTermID %in% names(Description)
    Over <- Over[idx,]
  }
  Over$Description <- Description
  nc <- ncol(Over)
  Over <- Over[, c(1,nc, 2:(nc-1))]
  
  
  Over <- Over[order(pvalues),]
  
  
  Over$ID <- as.character(Over$ID)
  Over$Description <- as.character(Over$Description)
  
  row.names(Over) <- as.character(Over$ID)
  
  x <- new("enrichResult",
           result         = Over,
           pvalueCutoff   = pvalueCutoff,
           pAdjustMethod  = pAdjustMethod,
           qvalueCutoff   = qvalueCutoff,
           gene           = as.character(gene),
           universe       = extID,
           geneSets       = geneSets,
           organism       = "UNKNOWN",
           keytype        = "UNKNOWN",
           ontology       = "UNKNOWN",
           readable       = FALSE
  )
  return (x)
}


get_enriched <- function(object) {
  
  Over <- object@result
  
  pvalueCutoff <- object@pvalueCutoff
  if (length(pvalueCutoff) != 0) {
    ## if groupGO result, numeric(0)
    Over <- Over[ Over$pvalue <= pvalueCutoff, ]
    Over <- Over[ Over$p.adjust <= pvalueCutoff, ]
  }
  
  qvalueCutoff <- object@qvalueCutoff
  if (length(qvalueCutoff) != 0) {
    if (! any(is.na(Over$qvalue))) {
      if (length(qvalueCutoff) > 0)
        Over <- Over[ Over$qvalue <= qvalueCutoff, ]
    }
  }
  
  object@result <- Over
  return(object)
}


EXTID2TERMID <- function(gene, USER_DATA) {
  EXTID2PATHID <- get("EXTID2PATHID", envir = USER_DATA)
  
  qExtID2Path <- EXTID2PATHID[gene]
  len <- sapply(qExtID2Path, length)
  notZero.idx <- len != 0
  qExtID2Path <- qExtID2Path[notZero.idx]
  
  return(qExtID2Path)
}

ALLEXTID <- function(USER_DATA) {
  PATHID2EXTID <- get("PATHID2EXTID", envir = USER_DATA)
  res <- unique(unlist(PATHID2EXTID))
  return(res)
}


TERMID2EXTID <- function(term, USER_DATA) {
  PATHID2EXTID <- get("PATHID2EXTID", envir = USER_DATA)
  res <- PATHID2EXTID[term]
  return(res)
}

TERM2NAME <- function(term, USER_DATA) {
  PATHID2NAME <- get("PATHID2NAME", envir = USER_DATA)
  #if (is.null(PATHID2NAME) || is.na(PATHID2NAME)) {
  if (is.null(PATHID2NAME) || all(is.na(PATHID2NAME))) {
    return(as.character(term))
  }
  return(PATHID2NAME[term])
}

get_geneSet_index <- function(geneSets, minGSSize, maxGSSize) {
  if (is.na(minGSSize) || is.null(minGSSize))
    minGSSize <- 1
  if (is.na(maxGSSize) || is.null(maxGSSize))
    maxGSSize <- Inf #.Machine$integer.max
  
  ## index of geneSets in used.
  ## logical
  geneSet_size <- sapply(geneSets, length)
  idx <-  minGSSize <= geneSet_size & geneSet_size <= maxGSSize
  return(idx)
}

