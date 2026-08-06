# Packages
library("roxygen2")
roxygenise()
library("scpCor")
library("scpdata")
library("scp")
library("impute")
library("QFeatures")
library("tidyverse")
set.seed(123)

## Load data from scpdata package
scp <- specht2019v3()

################### 1) Version without any batch-correction ###################
## This version serves as a negative control

## Aggregate peptides to proteins.
ref <- aggregateFeaturesOverAssays(scp,
                                   i = "peptides",
                                   fcol = "protein",
                                   name = "ref",
                                   fun = colMedians,
                                   na.rm = TRUE)
ref <- getWithColData(ref, "ref")

ref_macro <- ref[, ref$SampleType == "Macrophage"]
ref_mono <- ref[, ref$SampleType == "Monocyte"]

## Complete correlation matrices by filtering most missing proteins
ref_macro_cor_pear <- compCor(assay(ref_macro), method = "pearson", pNA = 0.73)
ref_mono_cor_pear <- compCor(assay(ref_mono), method = "pearson", pNA = 0.75)
ref_macro_cor_spear <- compCor(assay(ref_macro), method = "spearman", pNA = 0.73)
ref_mono_cor_spear <- compCor(assay(ref_mono), method = "spearman", pNA = 0.75)

## Remove filtered proteins in previous step from quantitative matrix
ref2_macro <- ref_macro[rownames(ref_macro_cor_pear), ]
ref2_mono <- ref_mono[rownames(ref_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_macro_imp <- assay(impute(ref2_macro, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_mono_imp <- assay(impute(ref2_mono, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- scp[["proteins"]]
comBat_macro <- assay(scp[, scp$SampleType == "Macrophage"])
comBat_mono <- assay(scp[, scp$SampleType == "Monocyte"])

comBat_macro_cor_pear <- compCor(comBat_macro, method = "pearson")
comBat_mono_cor_pear <- compCor(comBat_mono, method = "pearson")
comBat_macro_cor_spear <- compCor(comBat_macro, method = "spearman")
comBat_mono_cor_spear <- compCor(comBat_mono, method = "spearman")

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/specht2021_corrected.rds")
scplainer_macro <- scplainer[, scplainer$SampleType == "Macrophage"]
scplainer_mono <- scplainer[, scplainer$SampleType == "Monocyte"]

## Correlation matrices with missing values
scplmis_macro_cor_pear <- cor(t(assay(scplainer_macro)),
                          method = "pearson", use = "pairwise.complete.obs")
scplmis_mono_cor_pear <- cor(t(assay(scplainer_mono)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_macro_cor_spear <- cor(t(assay(scplainer_macro)),
                           method = "spearman", use = "pairwise.complete.obs")
scplmis_mono_cor_spear <- cor(t(assay(scplainer_mono)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_macro_cor_pear <- compCor(assay(scplainer_macro), "pearson", pNA = 0.76)
scpl_mono_cor_pear <- compCor(assay(scplainer_mono), "pearson", pNA = 0.74)
scpl_macro_cor_spear <- compCor(assay(scplainer_macro), "spearman", pNA = 0.76)
scpl_mono_cor_spear <- compCor(assay(scplainer_mono), "spearman", pNA = 0.74)

## Remove filtered proteins in previous step from quantitative matrix
scpl_macro <- scplainer_macro[rownames(scpl_macro_cor_pear), ]
scpl_mono <- scplainer_mono[rownames(scpl_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_macro_imp <- assay(impute(scpl_macro, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_mono_imp <- assay(impute(scpl_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/specht2021_corrected.rds")
omicsGMF_macro <- omicsGMF[, omicsGMF$SampleType == "Macrophage"]
omicsGMF_mono <- omicsGMF[, omicsGMF$SampleType == "Monocyte"]

## Correlation matrices with missing values
omicsmis_macro_cor_pear <- cor(t(assay(omicsGMF_macro)),
                          method = "pearson", use = "pairwise.complete.obs")
omicsmis_mono_cor_pear <- cor(t(assay(omicsGMF_mono)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_macro_cor_spear <- cor(t(assay(omicsGMF_macro)),
                           method = "spearman", use = "pairwise.complete.obs")
omicsmis_mono_cor_spear <- cor(t(assay(omicsGMF_mono)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_macro_cor_pear <- compCor(assay(omicsGMF_macro), "pearson", pNA = 0.744)
omics_mono_cor_pear <- compCor(assay(omicsGMF_mono), "pearson", pNA = 0.735)
omics_macro_cor_spear <- compCor(assay(omicsGMF_macro), "spearman", pNA = 0.744)
omics_mono_cor_spear <- compCor(assay(omicsGMF_mono), "spearman", pNA = 0.735)

## Remove filtered proteins in previous step from quantitative matrix
omics_macro <- omicsGMF_macro[rownames(omics_macro_cor_pear), ]
omics_mono <- omicsGMF_mono[rownames(omics_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_macro_imp <- assay(impute(omics_macro, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_mono_imp <- assay(impute(omics_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(macro = list(cor_p = ref_macro_cor_pear,
                         cor_s = ref_macro_cor_spear,
                         quant = ref_macro_imp),
            mono = list(cor_p = ref_mono_cor_pear,
                        cor_s = ref_mono_cor_spear,
                        quant = ref_mono_imp))

original <- list(macro = list(cor_p = comBat_macro_cor_pear,
                              cor_s = comBat_macro_cor_spear,
                              quant = comBat_macro),
                 mono = list(cor_p = comBat_mono_cor_pear,
                             cor_s = comBat_mono_cor_spear,
                             quant = comBat_mono))

scplainer <- list(macro = list(cor_p = scpl_macro_cor_pear,
                               cor_s = scpl_macro_cor_spear,
                               quant = scpl_macro_imp),
                  mono = list(cor_p = scpl_mono_cor_pear,
                              cor_s = scpl_mono_cor_spear,
                              quant = scpl_mono_imp))
scplainer_mis <- list(macro = list(cor_p = scplmis_macro_cor_pear,
                                   cor_s = scplmis_macro_cor_spear,
                                   quant = assay(scplainer_macro)),
                      mono = list(cor_p = scplmis_mono_cor_pear,
                                  cor_s = scplmis_mono_cor_spear,
                                  quant = assay(scplainer_mono)))

omicsGMF <- list(macro = list(cor_p = omics_macro_cor_pear,
                              cor_s = omics_macro_cor_spear,
                              quant = omics_macro_imp),
                 mono = list(cor_p = omics_mono_cor_pear,
                             cor_s = omics_mono_cor_spear,
                             quant = omics_mono_imp))
omicsGMFmis <- list(macro = list(cor_p = omicsmis_macro_cor_pear,
                                 cor_s = omicsmis_macro_cor_spear,
                                 quant = assay(omicsGMF_macro)),
                    mono = list(cor_p = omicsmis_mono_cor_pear,
                                cor_s = omicsmis_mono_cor_spear,
                                quant = assay(omicsGMF_mono)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/specht2021.rds", compress = "xz")

