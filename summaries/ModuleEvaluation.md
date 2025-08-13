
Proteins are the key molecules in executing biological functions, and they 
cooperate as part of protein complexes or biological pathways. Correlation in 
their abundance suggests functional interdependence, offering insights into 
biological functions. Therefore, identifying biologically meaningful protein 
groups (modules) is a critical step in understanding cellular processes. 

While many module detection methods exist, they were developed for bulk or 
transcriptomic data and rely on the assumption that gene expression levels can 
identify functionally related protein groups. Single-cell proteomics (SCP) 
quantifies protein levels at single-cell resolution, eliminating this assumption 
and offering a more accurate view of functional protein relationships. Moreover, 
SCP preserves cellular heterogeneity, enabling the discovery of dynamic and 
context-specific protein modules that are often masked in bulk measurements. 

Despite these advantages, existing module detection methods may not be well 
suited for SCP data, which presents unique challenges such as strong 
batch-effects and high number of missing values. Depending on how we address 
these, we can obtain different modules and consequently different conclusions 
for the same data. Moreover, module detection methods also differ by various 
features, for instance, whether they allow (or not) overlapping modules, or to 
what extent they use differential correlation analysis. Parameter choices 
further amplify the variability of the identified modules, often leading to 
arbitrary decisions. Therefore, robust evaluation strategies are essential to 
distinguish true biological signals from methodological biases in SCP module 
detection.

First, we demonstrated that different pre-processing strategies, module 
detection methods, and parameter settings can lead to different protein modules 
and, consequently, variation in biological interpretations. Then, we explored 
ways to evaluate different module sets by considering internal/external metrics 
and their limitations. 

# METHODS
**Datasets**
We analyzed two publicly available single-cell proteomics (SCP) datasets 
originally published by Specht et al.[ref] and Leduc et al.[ref], which include 
different cell types: macrophages and monocytes in the Specht dataset, and 
melanoma cells and monocytes in the Leduc dataset. For each dataset, we 
considered two different pre-processing versions. The first version is the 
original publications, where missing values were imputed using k-nearest 
neighbor (KNN) imputation and batch effects were corrected using ComBat[ref]. 
These datasets were obtained from the scpdata package[ref] in R/Bioconductor. 
The second version, reprocessed by Christophe et al.[ref], applied minimal 
processing and used scplainer for batch correction, which avoids imputation. 
For the scplainer-processed datasets, where certain methods could not handle 
missing values, we filtered out proteins with the highest proportion of missing 
data until a complete correlation matrix (proteins by proteins) could be 
computed. The filtered proteins were also removed from the quantitative matrix 
(proteins by cells), and the remaining missing values were imputed using 
sample-wise KNN (minimal imputation).

**Module Detection**
Methods
We applied a variety of module detection methods to capture a spectrum of 
strategies. These included Hierarchical Clustering[ref], Slavov's Differential 
Correlation Analysis[ref], Weighted Gene Co-expression Network Analysis 
(WGCNA)[ref], Differential Coexpression (DiffCoEx)[ref], Self-Organizing Maps 
(SOM)[ref], and Independent Component Analysis-based clustering (ICAclust)[ref]. 
Together, these methods cover unsupervised clustering, decomposition-, network- 
and learning-based techniques, as well as differential correlation.

Parameters
To assess the impact of parameter choices on module detection and the robustness 
of biological interpretation, we conducted a grid search. Minimum module size 
(applied across all methods) values ranged from 5 to 50 in increments of 5. 
Grid dimension (specific to SOM) tested configurations included (6,6), (7,7), 
and (8,8). Network type (specific to WGCNA) evaluated both signed and unsigned 
network constructions. For ICAclust, variance thresholds of 0.5, 0.6, 0.7, and 
0.8 were assessed.

Design
The two datasets with 2 different cell types, two pre-processing versions, six 
module detection methods, and multiple parameter settings, we conducted a 
comprehensive analysis of module identification. All possible module sets were 
960 (2 × 2 × 2 x (10 + 10 + 10 + 20 + 30 + 40)) (Abstract Figure)

**Overlap Analysis of Module Sets**
We calculated Jaccard Index (JI) to measure overlap for identified module sets. 
Each set, derived from a combination of analysis choices, consists of multiple 
protein modules.

Si = {P1,...,Px}1,...,{Py,...,Pz}M
Sj = {P1,...,Pa}1,...,{Pb,...,Pc}N

For any pair of module sets Si and Sj we computed the JI for all module pairs. 
For each module in Si, we retained only its highest Jaccard similarity to any 
module in Sj, yielding a one-way similarity profile. When comparing sets of 
unequal size, we selected the top N highest values (where N is the smaller 
number of modules) to ensure comparability. This process was repeated in both 
directions (i.e., Si to Sj and  Sj to Si). 
The same approach was applied to compare over-represented Gene Ontology (GO) 
terms associated with the modules. GO enrichment analysis was conducted using 
the R package clusterProfiler[Ref], with an adjusted p-value threshold of 0.05. 
In this case, the JI was calculated based on the overlap of enriched GO terms 
rather than module proteins. From these overlaps, we obtain distribution of JI 
for each pair of module sets. We then summarized these distributions by their 
maximum, mean, median, and number of JI values as heatmaps and tables.

**Internal & External Metrics**
Internal metrics measure the similarity of proteins to their module members 
(cohesion) and dissimilarity to other module members (separation). A well-formed 
set of modules is expected to have high cohesion and high separation. We 
calculated Davies–Bouldin Index (DBI) as an example of internal metrics, for 
the module sets generated for the overlap analysis. External metrics evaluate 
the biological validity of the set of modules by comparing them to known 
biological annotations. We computed the Biological Homogeneity Index (BHI) 
which measures the proportion of module members sharing the same annotations. 
It provides insights into how well the identified modules align with current 
biological knowledge. 

We used `index.DB()` function from `clusterSim` package[ref] to calculate the 
Davies–Bouldin Index (DBI). Lower DBI scores indicate more compact and 
well-separated modules, which are considered of higher quality. We calculated 
DBI scores for all module sets and compared them against scores from their 
corresponding random module sets to derive Z-score. A negative Z-score 
(relative to the random baseline) suggests the real modules are more compact or 
more distinct than expected by chance, while positive Z-scores indicate lower 
compactness and separation.

We used `BHI()` function from `clValid` package[ref] to calculate the Biological 
Homogeneity Index (BHI). The BHI takes value between 0 and 1, with larger 
values corresponding to more biologically homogeneous clusters. We retrieved 
annotations from KEGG database[ref]. As with DBI, we calculated BHI scores for 
real module sets and for matched random module sets to generate Z-scores. Higher 
BHI values (and positive Z-scores) indicate greater biological relevance and 
consistency within modules.

# RESULTS
## 1) Overlap of Module Proteins & Interpretations
Out of a possible 960 module sets, we obtained 920, as certain combinations of 
module detection methods and parameter settings did not yield any modules. To 
assess variability in module sets, we focused on three main sources: 
(i) different pre-processing strategies, (ii) different module detection 
methods, and (iii) different parameter settings within the same method. For 
each pairwise comparison of module sets, we evaluated the degree of overlap to 
quantify similarity by JI distributions. A low mean and median indicate that 
most modules differ between module sets, whereas the maximum value represents 
the highest overlap, highlighting the most similar or consensus modules across 
two module sets.

(i) Batch-Correction and Imputation
To evaluate the impact of data pre-processing on module sets, we compared 
module sets generated using the same module detection method and identical 
parameter settings, but applied to different pre-processed versions of the same 
dataset. One version was pre-processed using KNN imputation followed by ComBat 
batch correction, while the other underwent minimal processing and batch 
correction using scplainer without any imputation. In the Macrophage cells of 
Specht dataset, we compared module sets from hierarchical clustering with a 
minimum module size of 10 for both pre-processing versions. The JI distributions 
for module proteins were strongly left-skewed (Fig1a, left), indicating poor 
agreement between the resulting module set proteins. While some differences are 
expected, particularly due to scplainer’s feature filtering, but the low overlap 
extends beyond module proteins to interpretations (Fig1a, right). Notably, only 
two modules showed moderate overlap (e.g., JI > 0.5), while the majority have 
minimal similarity. The low mean and median JI values confirmed that most 
modules were non-overlapping across the two pre-processing strategies (FigS1.1). 

(ii) Module Detection Methods
To evaluate variability due to module detection methods, we compared module sets 
detected by different module detection methods while keeping the dataset 
pre-processing the same. Using the Specht dataset pre-processed by scplainer 
approach and minimum module size of 10, JI distribution for module proteins and 
interpretations was strongly left‑skewed for hierarchical clustering and 
slavov's differential correlation (Figure 1b). Comparisons revealed substantial 
differences in both protein modules and interpretations across all module 
detection methods (FigS1.2).

(iii) Parameter Sensitivity Within Methods
To evaluate the effect of parameter settings within a single module detection 
method, we applied hierarchical clustering to the scplainer-processed Specht 
macrophages using two different minimum module sizes: 10 and 15. The resulting 
JI distributions for both proteins and interpretations were right-skewed 
(Figures 1c), indicating increased similarity. This similarity was consistent 
for all methods (FigS1.1&S1.2). However, more extreme parameter changes led to 
lower mean and median JI values (FigS1.1&S1.2). While parameter tuning does 
affect module set outcomes, its impact is less pronounced than that of 
pre-processing strategy or detection method.

Together, these three layers of overlap analysis highlight how different sources
of variation, such as pre-processing, module detection, and parameter choice, 
can each independently or jointly influence the resulting modules and their 
biological interpretations. 

## 2) Current Module Set Evaluation Frameworks 
Given the variation introduced by pre-processing, module detection methods, and 
parameter settings, a critical follow-up question is: how should we evaluate and 
compare different module sets? Current evaluation strategies typically rely on 
internal consistency and external validation metrics. These are commonly used 
to guide parameter tuning and to benchmark the performance of different module 
detection methods, respectively. 

To assess the quality of the identified module sets, we computed Z-scores for 
both the Biological Homogeneity Index (BHI) and the Davies-Bouldin Index (DBI) 
across all 920 real module sets and their 200 matched random counterparts 
(FigS2.1). These Z-scores quantify how much better the real module sets perform 
relative to random expectation. The results were visualized using box plots, 
where each box represents the distribution of Z-scores for a specific module 
detection method across its parameter settings under fixed pre-processing 
conditions.

Based on BHI, SOM generally performs better than other methods, indicating 
higher biological coherence in its detected modules (FigS2.2). In Leduc melanoma 
and Specht monocyte datasets, WGCNA outperforms SOM. 

When we consider DBI, SOM still performs well across methods, but Slavov's 
method shows the best performance when applied to scplainer-processed data. In 
comBat pre-processed data hierarchical clustering and SOM performs better than 
others. In datasets pre-processed with ComBat, hierarchical clustering and SOM 
perform better than the other module detection methods.

When comparing SOM across different pre-processing strategies, scplainer 
pre-processing resulted in higher BHI Z-scores compared to ComBat (Fig2a). 
This suggests that modules identified after scplainer correction are more 
enriched for functionally related proteins based on known biological 
annotations. In contrast, ComBat pre-processing often produced lower DBI 
Z-scores, indicating that the resulting modules tend to be more internally 
consistent and better separated from one another (Fig2b). These trends were 
generally consistent across different module detection methods, with the 
exception of the Leduc melanoma dataset, where WGCNA produced higher BHI 
Z-scores under ComBat pre-processing compared to scplainer (Figs2.2).

Another exception is the Slavov differential correlation method which achieved 
favorable DBI scores under scplainer pre-processing. This method's sensitivity 
to correlation changes may align well with scplainer's correction approach, 
which preserves subtle variance across cells. However, methods like SOM showed 
poor DBI performance under scplainer. These methods may be more vulnerable to 
sparsity or noise that scplainer does not smooth, resulting in less compact 
clusters even if their biological relevance (BHI) remains high. WGCNA and 
DiffCoEx, however, failed to produce biologically relevant module sets for most 
parameter configurations, often yielding only a few modules with a large number 
of proteins. These network-based methods may therefore be poorly suited for 
single-cell proteomics datasets.

These findings underscore an important trade-off: biological coherence (BHI) 
and clustering quality (DBI) do not always align. A method may produce 
biologically meaningful modules (high BHI) that are poorly clustered (high DBI). 
Conversely, a method like hierarchical clustering under ComBat may yield 
well-clustered modules (low DBI) that are less biologically coherent (lower BHI). 

# 3) DISCUSSION

Z-scores calculated from internal and external metrics has important limitations 
when comparing across different module sets because each z-score is standardized 
within its own null distribution, comparing Z-scores across different module 
sets (e.g., produced by different methods) can be misleading. One module set may 
score better because its corresponding random sets had lower baseline 
performance, not because it is biologically superior. Another limitation of 
these metrics are they are not applicable to module sets with overlapping 
modules. Finally, none of the internal and external approaches evaluate modules 
individually, but they evaluate the set of modules whether the given set is 
maximizing the score or not. There is a possibility that different parameter 
combinations or methods could yield different but still biologically relevant 
modules. Relying solely on one method or parameter combination may lead us to 
ignore a few truly interesting modules among many. 

## Individual Module Evaluation (Still working on this part!)
A common step after detecting protein modules is to perform ORA for every 
module to interpret their biological meaning. However, we observed that some 
modules were deemed biologically meaningful even when derived from randomly 
shuffled data in certain studies. Randomly formed modules can appear significant 
in ORA by chance especially for small sized modules, underscoring the risk of 
false-positive interpretations (Figure 3). To address this limitation, we 
propose two robust alternative approaches for evaluating individual modules.

## a) ORA across GO versions
As GO databases are regularly updated to reflect new scientific discoveries, 
modules that capture true biological relationships should maintain or even 
improve their enrichment significance for relevant terms over time. We can 
leverage the evolving biological knowledge to evaluate modules in a more robust 
way. 

ORA can be performed on modules using multiple historical versions of GO Terms. 
Modules consistently associated with specific GO terms, especially those showing 
increasing significance across versions, are more likely to reflect biologically 
meaningful groupings. Conversely, modules whose enrichment vanishes with newer 
annotations may reflect artifact associations. This strategy would provide an 
indirect but valuable form of evaluation, highlighting modules that remain 
relevant as our understanding of biology evolves.

## b) Network connectedness
In this approach, proteins from each module are mapped onto a known interaction 
network. If the proteins form a tightly connected sub-network, this suggests the 
module may reflect real biological relationships. To assess significance, the 
observed connectivity is compared to that of random modules with similar 
topological properties such as degree distributions.

