
1) TOMdist is just the 1 - TOMsimilarity.

2) WGCNA::cor() is faster implementation of cor().
- It is faster if method is "pearson" and use "all.obs" or "pairwise.complete.obs". 
Otherwise, it is just stats::cor().
- Allow multiple threads, and input weights matrix.
- They call C implementation --> cor1Fast_call



