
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
scp <- woo2022_macrophage()

################### 1) Version without any batch-correction ###################
## This version serves as a negative control

## Aggregate peptides to proteins.
ref <- aggregateFeaturesOverAssays(scp,
                                   i = "peptides_LFQ",
                                   fcol = "Leading.razor.protein",
                                   name = "ref",
                                   fun = colMedians,
                                   na.rm = TRUE)
ref <- getWithColData(ref, "ref")
ref <- zeroIsNA(ref)
ref <- logTransform(ref)

ref <- ref[, ref$Treatment != "LPS24"]
ref$SampleType <- ref$Treatment

ref_control <- ref[, ref$Treatment == "CON"]
ref_LPS48 <- ref[, ref$Treatment == "LPS48"]

## Complete correlation matrices by filtering most missing proteins
ref_control_cor_pear <- compCor(assay(ref_control), "pearson", pNA = 0.69)
ref_LPS48_cor_pear <- compCor(assay(ref_LPS48), "pearson", pNA = 0.66)
ref_control_cor_spear <- compCor(assay(ref_control), "spearman", pNA = 0.69)
ref_LPS48_cor_spear <- compCor(assay(ref_LPS48), "spearman", pNA = 0.66)

## Remove filtered proteins in previous step from quantitative matrix
ref2_control <- ref_control[rownames(ref_control_cor_pear), ]
ref2_LPS48 <- ref_LPS48[rownames(ref_LPS48_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
ref_control_imp <- assay(impute(ref2_control, MARGIN = 2, method = "knn",
                                k = 15, rowmax = 1, colmax = 1, maxp = Inf))
ref_LPS48_imp <- assay(impute(ref2_LPS48, MARGIN = 2, method = "knn",
                              k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 2) Original pre-processing ##########################
scp <- getWithColData(scp, "proteins_LFQ")
assay(scp)[assay(scp) == 0] <- 1
scp <- logTransform(scp)

scp <- scp[, scp$Treatment == "CON" | scp$Treatment == "LPS48"]
scp$SampleType <- scp$Treatment

con <- scp$Treatment == "CON"
lps48 <- scp$Treatment == "LPS48"
keep <- !(grepl("CON", rownames(scp)) | grepl("REV", rownames(scp)))
scp <- scp[keep, ]

comBat_control <- assay(scp[, con])
comBat_LPS48 <- assay(scp[, lps48])

comBat_control_cor_pear <- compCor(comBat_control, "pearson", pNA = 0.71)
comBat_LPS48_cor_pear <- compCor(comBat_LPS48, "pearson", pNA = 0.66)
comBat_control_cor_spear <- compCor(comBat_control, "spearman", pNA = 0.71)
comBat_LPS48_cor_spear <- compCor(comBat_LPS48, "spearman", pNA = 0.66)

########################## 3) scplainer corrected data #########################
scplainer <- readRDS("data/scplainer/woo2022_macrophage_corrected.rds")
scplainer <- scplainer[, scplainer$Treatment == "CON" | scplainer$Treatment == "LPS48"]
scplainer$SampleType <- scplainer$Treatment
scplainer_control <- scplainer[, scplainer$Treatment == "CON"]
scplainer_LPS48 <- scplainer[, scplainer$Treatment == "LPS48"]

## Correlation matrices with missing values
scplmis_control_cor_pear <- cor(t(assay(scplainer_control)),
                            method =  "pearson", use = "pairwise.complete.obs")
scplmis_LPS48_cor_pear <- cor(t(assay(scplainer_LPS48)),
                          method = "pearson", use = "pairwise.complete.obs")
scplmis_control_cor_spear <- cor(t(assay(scplainer_control)),
                             method = "spearman", use = "pairwise.complete.obs")
scplmis_LPS48_cor_spear <- cor(t(assay(scplainer_LPS48)),
                           method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
scpl_control_cor_pear <- compCor(assay(scplainer_control), "pearson", pNA = 0.69)
scpl_LPS48_cor_pear <- compCor(assay(scplainer_LPS48), "pearson", pNA = 0.69)
scpl_control_cor_spear <- compCor(assay(scplainer_control), "spearman", pNA = 0.69)
scpl_LPS48_cor_spear <- compCor(assay(scplainer_LPS48), "spearman", pNA = 0.69)

## Remove filtered proteins in previous step from quantitative matrix
scpl_control <- scplainer_control[rownames(scpl_control_cor_pear), ]
scpl_LPS48 <- scplainer_LPS48[rownames(scpl_LPS48_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
scpl_control_imp <- assay(impute(scpl_control, MARGIN = 2, method = "knn",
                                 k = 15, rowmax = 1, colmax = 1, maxp = Inf))
scpl_LPS48_imp <- assay(impute(scpl_LPS48, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))

########################## 4) omicsGMF corrected data #########################
omicsGMF <- readRDS("data/omicsGMF/woo2022_macrophage_corrected.rds")
omicsGMF$SampleType <- omicsGMF$Treatment
con <- omicsGMF$SampleType == "CON"
lps48 <- omicsGMF$SampleType == "LPS48"
keep <- !(grepl("CON", rownames(omicsGMF)) | grepl("REV", rownames(omicsGMF)))
omicsGMF <- omicsGMF[keep, con | lps48]

omicsGMF_control <- omicsGMF[, omicsGMF$SampleType == "CON"]
omicsGMF_LPS48 <- omicsGMF[, omicsGMF$SampleType == "LPS48"]

## Correlation matrices with missing values
omicsmis_control_cor_pear <- cor(t(assay(omicsGMF_control)),
                            method = "pearson", use = "pairwise.complete.obs")
omicsmis_LPS48_cor_pear <- cor(t(assay(omicsGMF_LPS48)),
                          method = "pearson", use = "pairwise.complete.obs")
omicsmis_control_cor_spear <- cor(t(assay(omicsGMF_control)),
                             method = "spearman", use = "pairwise.complete.obs")
omicsmis_LPS48_cor_spear <- cor(t(assay(omicsGMF_LPS48)),
                           method = "spearman", use = "pairwise.complete.obs")

## Complete correlation matrices by filtering most missing proteins
omics_control_cor_pear <- compCor(assay(omicsGMF_control), "pearson", pNA = 0.682)
omics_LPS48_cor_pear <- compCor(assay(omicsGMF_LPS48), "pearson", pNA = 0.646)
omics_control_cor_spear <- compCor(assay(omicsGMF_control), "spearman", pNA = 0.682)
omics_LPS48_cor_spear <- compCor(assay(omicsGMF_LPS48), "spearman", pNA = 0.646)

## Remove filtered proteins in previous step from quantitative matrix
omics_control <- omicsGMF_control[rownames(omics_control_cor_pear), ]
omics_LPS48 <- omicsGMF_LPS48[rownames(omics_LPS48_cor_pear), ]

## Impute knn (sample-wise), for methods that cannot handle missing values
omics_control_imp <- assay(impute(omics_control, MARGIN = 2, method = "knn",
                                 k = 15, rowmax = 1, colmax = 1, maxp = Inf))
omics_LPS48_imp <- assay(impute(omics_LPS48, MARGIN = 2, method = "knn",
                               k = 15, rowmax = 1, colmax = 1, maxp = Inf))

## Combine all pre-processing versions into one list object.
raw <- list(ref = ref, scp = scp, scplainer = scplainer, omicsGMF = omicsGMF)

ref <- list(control = list(cor_p = ref_control_cor_pear,
                           cor_s = ref_control_cor_spear,
                           quant = ref_control_imp),
            LPS48 = list(cor_p = ref_LPS48_cor_pear,
                         cor_s = ref_LPS48_cor_spear,
                         quant = ref_LPS48_imp))

original <- list(control = list(cor_p = comBat_control_cor_pear,
                                cor_s = comBat_control_cor_spear,
                                quant = comBat_control),
                 LPS48 = list(cor_p = comBat_LPS48_cor_pear,
                              cor_s = comBat_LPS48_cor_spear,
                              quant = comBat_LPS48))

scplainer <- list(control = list(cor_p = scpl_control_cor_pear,
                                 cor_s = scpl_control_cor_spear,
                                 quant = scpl_control_imp),
                  LPS48 = list(cor_p = scpl_LPS48_cor_pear,
                               cor_s = scpl_LPS48_cor_spear,
                               quant = scpl_LPS48_imp))
scplainer_mis <- list(control = list(cor_p = scplmis_control_cor_pear,
                                     cor_s = scplmis_control_cor_spear,
                                     quant = assay(scplainer_control)),
                      LPS48 = list(cor_p = scplmis_LPS48_cor_pear,
                                   cor_s = scplmis_LPS48_cor_spear,
                                   quant = assay(scplainer_LPS48)))

omicsGMF <- list(control = list(cor_p = omics_control_cor_pear,
                                cor_s = omics_control_cor_spear,
                                quant = omics_control_imp),
                 LPS48 = list(cor_p = omics_LPS48_cor_pear,
                              cor_s = omics_LPS48_cor_spear,
                              quant = omics_LPS48_imp))
omicsGMFmis <- list(control = list(cor_p = omicsmis_control_cor_pear,
                                   cor_s = omicsmis_control_cor_spear,
                                   quant = assay(omicsGMF_control)),
                    LPS48 = list(cor_p = omicsmis_LPS48_cor_pear,
                                 cor_s = omicsmis_LPS48_cor_spear,
                                 quant = assay(omicsGMF_LPS48)))

data <- list(raw = raw, ref = ref, original = original, scplainer = scplainer,
             scplainer_mis = scplainer_mis, omicsGMF = omicsGMF,
             omicsGMFmis = omicsGMFmis)

saveRDS(data, "data/input/woo2022.rds", compress = "xz")

