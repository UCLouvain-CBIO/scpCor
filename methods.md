# Current Correlation-based Analysis Approaches


## 1) Unsupervised Non-differential

### [WGCNA](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-9-559)

The correlation matrix is power transformed, and an adjacency matrix is 
constructed to achieve network scale-free topology. Then, a topological overlap
matrix (TOM) from the adjacency matrix is constructed. The TOM shows how each 
pair of features relates to all other features (indirect relations). 
Clustering is performed on TOM rather than correlation matrix (1 - TOM). 
The number of clusters is determined with the cutreeDynamic. We obtain large 
modules and some features that are not assigned to any cluster (gray module).

[CEMiTool](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-018-2053-1)

It is a more streamlined, fast, and automated version of WGCNA. 
Added features like gene filtering, automated parameter selection, and 
integrated downstream analysis (enrichment analysis, and interactome).

### [CPM](https://pubs.acs.org/doi/10.1021/acs.jpcb.3c00014)

Correlation matrix is ordered using an unweighted pair group method with
arithmetic means clustering. Then, identify protein groups that have over
80% of their protein pairs with a correlation coefficient of >= 0.3. Modules
are small but highly correlated. Many proteins are not assigned to any cluster.
Implementation is in Python and results are reproduced. 

### [MEGENA](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004574)

MEGENA consists of four major steps: 1) Fast Planar Filtered Network 
construction (FPFNC), early termination, and prior quality control; 
2) Multiscale Clustering Analysis (MCA) by introducing compactness 
of modular structures characterized by a resolution parameter; 
3) Multiscale Hub Analysis (MHA) to identify highly connected hubs 
of each cluster at each scale and 4) Cluster-Trait Association Analysis 
(CTA). Details are difficult to understand. The method is available in R but
it is slow.

### Simple Clustering (K-means, Hierarchical Clustering)
#### [Example](https://pubs.acs.org/doi/10.1021/acs.jproteome.4c00277)

Compute the correlation matrix and cluster features hierarchically
using (1 - cor) as a distance measure. Then, the cutreeDynamic function to
determine the number of clusters by only specifying minClusterSize.
The simplest approach to find correlated feature modules.


## 2) Supervised Non-differential

### [CorGO](https://link.springer.com/article/10.1007/s12539-021-00424-9)

A Pearson correlation matrix and a Gene Ontology (GO)-based semantic 
similarity matrix were calculated. The GO-based semantic similarity (SS), 
similar to the Jaccard index, measures the overlap of GO terms between 
pairs of features, producing values in the range [0, 1].
R package GOSemSim for obtaining GO semantic similarities.

The integrated similarity(Int) matrix is computed using the formula:
a * Cor + (1 − a) * SS, where, 0.5 <= `a` <= 0.95

Then, they calculate a similarity score to filter noisy features:
Score = 1, if Int > l
Score = 0, otherwise,  where, 0.6 <= `l` <= 0.9

Remove features having sum of scores less than a threshold `t`.

The parameter `a`, `l` and `t` are optimized through a data-driven approach, 
by searching for the optimal values within a defined range (Dunn Index).
Then, features with highest sum of similarity scores set as cluster centers.
Method is not available!!!


## 3) Unsupervised Differential

### [DiffCorr](https://www.sciencedirect.com/science/article/pii/S0378111912014497?via%3Dihub)

Find differentially correlated groups of features (modules)
by fastgreedy.community(), graph-based clustering:
https://github.com/afukushima/afukushima.github.io/blob/master/diffcorrbook/section2to3.R

Identify pairwise differential correlations and provide statistical significance.

To test whether the 2 correlation coefficients were significantly different.
Transform correlation coefficients for each of the 2 conditions, rA and rB,
into ZA and ZB, respectively.

ZA = (1/2) * log((1 + rA) / (1 - rA))
ZB = (1/2) * log((1 + rB) / (1 - rB))

Differences between the two correlations can be tested using the following:

Z = (ZA - ZB) / sqrt(1/(nA-3) + 1/(nB-3)), nA and nB represent the sample size.

For each pair of features, they have a Z-score. Z-scores have Gaussian
distribution under the null hypothesis that the population correlations
are equal. Then, they calculated the local false-discovery rate (FDR).

### [CoXpress](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-7-509)

Features are grouped into modules based on their correlations, w/ 
hclust(1 − cor) + cutree function. For every module of size n, resampling is 
performed m times by randomly selecting n features. Thus, a distribution of 
t statistics is created, of size m, from randomly assigned groups of size n. 
The observed correlations are compared to these random distributions. If 
the correlation of the observed module is random in one condition but not random 
in another, the module is considered differentially correlated. This can be 
done starting from the different conditions (different starter modules).

This is a simplest way of doing unsupervised differential correlation 
analysis.


## 4) Supervised Differential

### [KEDDY](https://academic.oup.com/bioinformatics/article/35/4/619/5067856?login=true)

Method available: https://www.sysbiolab.org/keddy

It compares sets of genes between conditions using known PPIs (like BIOGRID).
Then, it checks for whether there is a differential correlation/dependency change.
Method is complicated and implemented in Java, source files are corrupted :(

### [CoGA](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0135831)

Changes in co-expression network properties through Graph Spectra rather than 
differential co-expression. By taking gene sets and a quantitative matrix with 
sample labels as input, it identifies differentially regulated gene sets, 
although it does not extend known gene sets (modules). Permutation tests to 
calculate p-values for each gene set. Available as R-package.

### [COSINE](https://academic.oup.com/bioinformatics/article/27/9/1290/243375)

A network-based method utilizing reference PPIs, differential expression, and
differential correlation. The aim is to identify condition-specific sub-networks.

The ‘COSINE’ package was removed from the CRAN repository in 2022.


## 5) Other (Semi-supervised, bi-clustering, decomposition)

### [QUBIC2](https://academic.oup.com/bioinformatics/article/36/4/1143/5567116)

First, each gene's expression pattern is modeled as a mixture of Gaussian
distributions. To account for low/NA expression counts, the previous model was 
modified as "left-censored". Then, an Expectation-Maximization algorithm refines 
the parameters of the distributions, assigning each gene's expression to the most
likely distribution. Then, expression values are discretized for each gene, which
are further transformed into binary rows. "1" indicates that a gene is active
under certain conditions, and "0" indicates inactivity. Using these binary rows,
a matrix is created where each gene's activity across different conditions is
represented as 1s and 0s. Genes with similar patterns of 1s are grouped.
The algorithm identifies pairs of genes (seeds) that often show activity.
Starting from these seeds, the algorithm builds initial "Cores," which are
clusters of genes active under specific conditions. A score called the
Kullback-Leibler divergence score is used to select the best gene condition
pairs for forming these clusters by maximizing the 1s within the group and
reducing 0s. The algorithm then expands these core clusters, creating a "Dual"
cluster that further refines the grouping. Finally, a statistical method is
applied to each bi-cluster to calculate a p-value.

Source codes and related scripts: https://github.com/OSU-BMBL/QUBIC2

### [oCEM](https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-021-08072-5)

Uses Independent Component Analysis (ICA) or independent principal component 
analysis (IPCA) to identify overlapping co-expressed gene modules. Instead of
considering all samples for correlation calculation (n = 100), we can calculate 
correlation in reduced samples by their expression profile difference.
They developed an R function, optimizeCOM(), to determine the ideal number of 
principal components for ICA or IPCA using random permutations. This function 
assists in choosing between methods and optimizes the number of components 
for better biological insight. Available as R-package. 

### [KISL](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2023.1151962/full)

Compute distance correlation between all pairs rather than Pearson. Factor 
analysis is performed for the supervised approach. It is not clear from the 
paper how they incorporate prior biological knowledge. This is a 
non-differential approach similar to WGCNA. 

Source codes and related scripts: https://github.com/Mowonhoo/KISL.git. 


