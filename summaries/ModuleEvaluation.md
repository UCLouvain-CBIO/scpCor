
Proteins are the key molecules in executing biological functions, and they 
cooperate as part of protein complexes or biological pathways. Correlation in 
their abundance suggests functional interdependence, offering insights into 
biological functions. Thus, identifying biologically meaningful protein groups 
(modules) is a critical step in understanding cellular processes. 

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
features, for instance, whether they incorporate (or not) prior biological 
knowledge, whether they allow (or not) overlapping modules, or to what extent 
they use differential correlation analysis. Parameter choices further amplify 
the variability of the identified modules, often leading to arbitrary decisions. 

Therefore, robust evaluation strategies are essential to distinguish true 
biological signals from methodological biases in SCP module detection. In this 
work, we evaluated existing module evaluation strategies and introduce new 
approaches for more reliable assessment of protein modules in single-cell 
proteomics data.


Module Evaluation Strategies
1) Internal Metrics
(e.g., Silhouette Coefficient, Davies–Bouldin Index)
These metrics assess the quality of the module set based on the dataset alone.
They measure the similarity of proteins to their module members (cohesion) and
dissimilarity to other module members (separation). A well-formed set of 
modules is expected to have high cohesion and high separation.

While internal metrics are practical and seem objective for assessing
clustering quality, they should not be used alone to evaluate modules.
High internal scores may arise from non-biological reasons, such as batch
effects, data sparsity, or confounding variables, rather than reflecting
biological relationships.

2) External Metrics
(e.g., Biological Homogeneity Index, KEGG Pathway Enrichment Score)
These metrics evaluate the biological validity of the set of modules by comparing
them to known biological annotations. For example, the Biological Homogeneity
Index measures the proportion of module members sharing the same annotations.
They provide insights into how well the identified modules align with current
biological knowledge.

External metrics provide a direct link to biology. However, they come with 
significant limitations. Randomly generated modules may also be associated with 
biological annotations, giving the illusion of biological relevance where none 
exists. Therefore, overrepresentation can be misleading without proper controls. 
A common approach to address this issue is the use of null models, where 
observed enrichment scores are compared to those derived from randomly generated 
module sets with similar structures. Yet, null model comparisons have their own 
limitations: they only indicate whether the observed results are better than 
random baselines and may not be used to evaluate different module sets.

None of the internal and external approaches evaluate modules individually, but 
they evaluate the set of modules whether the given set is maximizing the score 
or not. There is also a possibility that different parameter combinations or 
methods could yield different but still biologically relevant modules. Relying 
solely on one method or parameter combination may lead us to ignore a few truly 
interesting modules among many.

3) Network-Based Evaluation
Network-based strategy involves using protein-protein interaction (PPI) networks 
to evaluate modules separately. In this approach, proteins from each module are 
mapped onto a known interaction network. If the proteins form a tightly 
connected sub-network, this suggests the module may reflect real biological 
relationships. To assess significance, the observed connectivity is compared to 
that of random modules with similar topological properties.

4) Changes in Annotations
Another approach to module evaluation leverages the evolving of biological 
knowledge, particularly gene ontology (GO) annotations. As GO databases are 
regularly updated to reflect new scientific discoveries, modules that capture 
true biological relationships should maintain or even improve their enrichment 
significance for relevant terms over time.

Enrichment analysis (e.g., overrepresentation analysis, ORA) can be performed 
on modules using multiple historical versions of GO. Modules consistently 
associated with specific GO terms—especially those showing increasing 
significance across versions—are more likely to reflect biologically meaningful 
groupings. Conversely, modules whose enrichment vanishes with newer annotations 
may reflect artifact associations. This strategy would provide an indirect but 
valuable form of longitudinal validation, highlighting modules that remain 
relevant as our understanding of biology evolves.

Data Simulations
Another common approach is simulated datasets where an artificially data are 
generated to resemble biological data with predefined module structures. 
Methods are then tested on these datasets to evaluate how well they recover the 
expected modules. The goal here is not to evaluate modules but to compare the 
performance of different methods under controlled settings. Simulations are 
useful for benchmarking and testing for robustness, but they are not suitable 
for real-world validation. Artificially mimicked module structures may not be 
observed in the real world. Thus, conclusions drawn from simulation studies 
become limited.
