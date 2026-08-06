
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
scp <- leduc2022_pSCoPE()

################### 1) Version without any batch-correction ###################
## This version serves as a negative control

## Aggregate peptides to proteins.
ref <- aggregateFeaturesOverAssays(scp,
                                   i = "peptides",
                                   fcol = "Leading.razor.protein.id",
                                   name = "ref",
                                   fun = colMedians,
                                   na.rm = TRUE)
ref <- getWithColData(ref, "ref")

ref_mela <- ref[, ref$SampleType == "Melanoma"]
ref_mono <- ref[, ref$SampleType == "Monocyte"]

## Complete correlation matrices by filtering most missing proteins
ref_mela_cor_pear <- compCor(assay(ref_mela), "pearson", pNA = 0.64)
ref_mono_cor_pear <- compCor(assay(ref_mono), "pearson", pNA = 0.66)
ref_mela_cor_spear <- compCor(assay(ref_mela), "spearman", pNA = 0.64)
ref_mono_cor_spear <- compCor(assay(ref_mono), "spearman", pNA = 0.66)

## Remove filtered proteins in previous step from quantitative matrix
ref2_mela <- ref_mela[rownames(ref_mela_cor_pear), ]
ref2_mono <- ref_mono[rownames(ref_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_mela_imp <- assay(impute(ref2_mela, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_mono_imp <- assay(impute(ref2_mono, MARGIN = 2, method = "knn",
                             k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- scp[["proteins_processed"]]
comBat_mela <- assay(scp[, scp$SampleType == "Melanoma"])
comBat_mono <- assay(scp[, scp$SampleType == "Monocyte"])

comBat_mela_cor_pear <- compCor(comBat_mela, "pearson")
comBat_mono_cor_pear <- compCor(comBat_mono, "pearson")
comBat_mela_cor_spear <- compCor(comBat_mela, "spearman")
comBat_mono_cor_spear <- compCor(comBat_mono, "spearman")

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/leduc2022_pSCoPE_corrected.rds")
scplainer_mela <- scplainer[, scplainer$SampleType == "Melanoma"]
scplainer_mono <- scplainer[, scplainer$SampleType == "Monocyte"]

## Correlation matrices with missing values
scplmis_mela_cor_pear <- cor(t(assay(scplainer_mela)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_mono_cor_pear <- cor(t(assay(scplainer_mono)),
                         method = "pearson", use = "pairwise.complete.obs")
scplmis_mela_cor_spear <- cor(t(assay(scplainer_mela)),
                          method = "spearman", use = "pairwise.complete.obs")
scplmis_mono_cor_spear <- cor(t(assay(scplainer_mono)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_mela_cor_pear <- compCor(assay(scplainer_mela), "pearson", pNA = 0.67)
scpl_mono_cor_pear <- compCor(assay(scplainer_mono), "pearson", pNA = 0.67)
scpl_mela_cor_spear <- compCor(assay(scplainer_mela), "spearman", pNA = 0.67)
scpl_mono_cor_spear <- compCor(assay(scplainer_mono), "spearman", pNA = 0.67)

## Remove filtered proteins in previous step from quantitative matrix
scpl_mela <- scplainer_mela[rownames(scpl_mela_cor_pear), ]
scpl_mono <- scplainer_mono[rownames(scpl_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_mela_imp <- assay(impute(scpl_mela, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_mono_imp <- assay(impute(scpl_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/leduc2022_pSCoPE_corrected.rds")
omicsGMF_mela <- omicsGMF[, omicsGMF$SampleType == "Melanoma"]
omicsGMF_mono <- omicsGMF[, omicsGMF$SampleType == "Monocyte"]

## Correlation matrices with missing values
omicsmis_mela_cor_pear <- cor(t(assay(omicsGMF_mela)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_mono_cor_pear <- cor(t(assay(omicsGMF_mono)),
                         method = "pearson", use = "pairwise.complete.obs")
omicsmis_mela_cor_spear <- cor(t(assay(omicsGMF_mela)),
                          method = "spearman", use = "pairwise.complete.obs")
omicsmis_mono_cor_spear <- cor(t(assay(omicsGMF_mono)),
                          method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_mela_cor_pear <- compCor(assay(omicsGMF_mela), "pearson", pNA = 0.642)
omics_mono_cor_pear <- compCor(assay(omicsGMF_mono), "pearson", pNA = 0.645)
omics_mela_cor_spear <- compCor(assay(omicsGMF_mela), "spearman", pNA = 0.642)
omics_mono_cor_spear <- compCor(assay(omicsGMF_mono), "spearman", pNA = 0.645)

## Remove filtered proteins in previous step from quantitative matrix
omics_mela <- omicsGMF_mela[rownames(omics_mela_cor_pear), ]
omics_mono <- omicsGMF_mono[rownames(omics_mono_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_mela_imp <- assay(impute(omics_mela, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_mono_imp <- assay(impute(omics_mono, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(mela = list(cor_p = ref_mela_cor_pear,
                        cor_s = ref_mela_cor_spear,
                        quant = ref_mela_imp),
            mono = list(cor_p = ref_mono_cor_pear,
                        cor_s = ref_mono_cor_spear,
                        quant = ref_mono_imp))
original <-  list(mela = list(cor_p = comBat_mela_cor_pear,
                              cor_s = comBat_mela_cor_spear,
                              quant = comBat_mela),
                  mono = list(cor_p = comBat_mono_cor_pear,
                              cor_s = comBat_mono_cor_spear,
                              quant = comBat_mono))

scplainer <- list(mela = list(cor_p = scpl_mela_cor_pear,
                              cor_s = scpl_mela_cor_spear,
                              quant = scpl_mela_imp),
                  mono = list(cor_p = scpl_mono_cor_pear,
                              cor_s = scpl_mono_cor_spear,
                              quant = scpl_mono_imp))
scplainer_mis <- list(mela = list(cor_p = scplmis_mela_cor_pear,
                                  cor_s = scplmis_mela_cor_spear,
                                  quant = assay(scplainer_mela)),
                      mono = list(cor_p = scplmis_mono_cor_pear,
                                  cor_s = scplmis_mono_cor_spear,
                                  quant = assay(scplainer_mono)))

omicsGMF <- list(mela = list(cor_p = omics_mela_cor_pear,
                             cor_s = omics_mela_cor_spear,
                             quant = omics_mela_imp),
                 mono = list(cor_p = omics_mono_cor_pear,
                             cor_s = omics_mono_cor_spear,
                             quant = omics_mono_imp))
omicsGMFmis <- list(mela = list(cor_p = omicsmis_mela_cor_pear,
                                cor_s = omicsmis_mela_cor_spear,
                                quant = assay(omicsGMF_mela)),
                    mono = list(cor_p = omicsmis_mono_cor_pear,
                                cor_s = omicsmis_mono_cor_spear,
                                quant = assay(omicsGMF_mono)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/leduc2022.rds", compress = "xz")

