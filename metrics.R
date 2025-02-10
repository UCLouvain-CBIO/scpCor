
library("clusterSim")
library("scpdata")
library("clusterProfiler")
library("parallel")


## Data
scp <- specht2019v3()
exp_mat <- assay(scp[["proteins"]])[1:200, 1:200]

cor_mat <- WGCNA::cor(t(exp_mat), 
                      method = "pearson", 
                      use = "pairwise.complete.obs")
## Cluster
c <- pam(cor_mat, 5)$clustering

## Internal (e.g. Silhouette)
index.S(exp_mat, c)

## External (e.g. Adjusted Rand Index)
comparing.Partitions(c, c, type = "crand")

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

modules <- list(
  '1' = rownames(exp_mat)[1:10],
  '2' = rownames(exp_mat)[11:20],
  '3' = rownames(exp_mat)[21:30],
  '4' = rownames(exp_mat)[31:40]
)
score_modules(modules, rownames(assay(scp[["proteins"]])))

