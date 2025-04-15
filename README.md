# 2025_Review_DifCor_SCP

## Overview

This project aims to systematically evaluate differential correlation analysis 
methods for single-cell proteomics data.


We will categorize methods based on key characteristics, such as their 
supervision level (e.g., supervised vs. unsupervised), differential 
capabilities, and methodological approach (e.g., network-based, hierarchical, 
or decomposition methods).


Our focus will be on methods that are currently implemented and accessible. 
Each method will be encapsulated in a function that takes data, conditions, 
and relevant parameters as input. For methods not directly available in R, 
we will use their native interfaces or call them through other implemented 
languages.


All datasets will undergo standardized processing, including minimal 
preprocessing and batch correction via scplainer. Features with high missing 
values will be filtered out, and limited imputation will be performed only at 
the correlation matrix if necessary.


Where applicable, non-differential methods will be adapted to allow differential 
analysis, enabling comparisons across methods at the differential level.


Each method will be evaluated across various parameter configurations to 
determine optimal settings. We will then proceed with the best-performing 
parameter combinations.


We will consider multiple similarity metrics, including Pearson, Spearman, and 
Kendall correlations.


Finally , results will be valuated using diverse validation strategies, such as 
published benchmark results, validity indices (e.g., silhouette score), 
over-representation analysis, case studies, and synthetic ground truth data.


![Picture1](https://github.com/user-attachments/assets/21e608e7-307c-42ec-853b-3ae04ad877d5)

