# Validation/Comparison Approaches for Correlation-based Analysis

## 1) Indices
*Dunn Index (D)*

High intra-cluster similarity and low inter-cluster similarity.

*Beta Index (B)*

Divide the within-cluster variation to the total variation.

*Jaccard Index (JI)*

Overlap between sets.

*silhouette coefficient*

Measure of how similar an observation is to its own cluster compared to other 
clusters, and it takes values from −1 to 1. A value of 1 indicates that the 
clusters are far from each other and clearly distinguished, a value of 0 
indicates that the distance  between clusters is non-significant, and a value 
of −1 indicates that the clusters may be incorrectly assigned.

*Calinski-Harabasz index*

The ratio of the between-cluster dispersion mean to the within-cluster 
dispersion, and a higher Calinski-Harabaz index indicates better clustering.

*Davies-Bouldin index*

The ratio of the sum of the mean sample distance (i.e., intracluster sample 
distance) of each cluster to the distance between the centroids of the two 
clusters (i.e., intercluster sample distance); given two clusters, the smaller 
the value is, the better.

*adjusted mutual information (AMI)*

Measures the similarity between two clustering results while accounting for 
chance. The AMI score adjusts for random agreements between clusters, with 
values close to 1 indicating strong similarity between clusters and values 
near 0 indicating similarity that is likely due to chance.

*adjusted Rand index (ARI)*

Evaluates the similarity between two clustering assignments by comparing 
pairs of data points and determining if they fall within the same cluster 
in both assignments. The ARI is adjusted for chance, with scores close to 
1 indicating high similarity, 0 indicating random clustering, and negative 
scores suggesting dissimilar clustering.

## 2) Biological Relevance

*KEGG Pathway Enrichment Score (KPES)*

(Number of enriched clusters / Number of significant terms) * Sum(−log2(p-value))

*Annotation Ratio (AR)*

Sum of enriched genes ratio in all clusters. 
E.g. Cluster1 5/10 proteins found to be enriched Cluster2 5/10 --> AR = 1 :)

*Disease Onthology*

Terms associated with cluster proteins and underlying nature of data 
(e.g. Ovarian Cancer dataset). 
Table of these terms(y axis) vs methods (x-axis), look CorGO for details

*PPI Enrichment*

Look at average node degree upon creating a network from cluster proteins 
using PPI databases.

*Module Eigen-genes*

Compare performance by examining correlations between module eigengenes (MEs). 
When an ME from one method's module correlates with an ME from another method's 
module, can be interpreted as a similarity. We can also consider enriched terms. 

*adjusted biological homogeneity index (ABHI)*

Measures the biological coherence of clusters by evaluating the extent of 
functional or pathway homogeneity within each cluster. The ABHI score adjusts 
for cluster size and complexity, with higher values indicating more biologically 
homogeneous clusters, which suggests functional coherence.

