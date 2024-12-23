
library("clusterSim")
library("scpdata")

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

