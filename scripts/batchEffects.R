
#!/usr/bin/env Rscript

# Packages
library("roxygen2")
roxygenise()
library("scp")
library("scpdata")
library("mclust")
library("tidyverse")
library("ggplot2")
library("ggpubr")

# Helper Functions

## Calculates correlation difference between overall correlation and within
## batch correlations for a pair of proteins
calc_con <- function(p1, p2, assay_data, batch_data, method = "pearson") {
  if (p1 == p2) return(NA)
  x <- assay_data[p1, ]
  y <- assay_data[p2, ]
  combined_cor <- cor(x, y, method = method, use = "pairwise.complete.obs")

  diff <- 0
  N <- 0
  B <- 0
  for (b in unique(batch_data)) {
    n <- sum(!is.na(x[batch_data == b]) & !is.na(y[batch_data == b]))
    if (n > 3) {
      batch_cor <- cor(x[batch_data == b], y[batch_data == b],
                       method = method, use = "pairwise.complete.obs")
      diff <- diff + n*abs(batch_cor - combined_cor)
      N <- N + n
      B <- B + 1
    }
  }
  if (B <= 1) return(NA)
  return(diff/N)
}

## Checks whether two proteins jointly seperate sample along the same lines
## as a known batch variable. Batch effect detection metric for a pair of
## proteins
calc_split <- function(p1, p2, assay_data, batch_data) {
  if (p1 == p2) return(NA)
  x <- assay_data[p1, ]
  y <- assay_data[p2, ]
  no_mis <- !is.na(x) & !is.na(y)
  x <- x[no_mis]
  y <- y[no_mis]
  batch_data <- batch_data[no_mis]
  if (length(unique(batch_data)) == 1) return(NA)
  if (length(unique(batch_data)) >= length(x)) return(NA)
  kmeans_result <- kmeans(cbind(x, y), centers = length(unique(batch_data)))
  return (adjustedRandIndex(batch_data, kmeans_result$cluster))
}

## Custom scatter plot that plots also correlation coefficients on plot.
scatter_plot <- function(x, y, bc, names = NULL, position = "none") {
  plot_df <- DataFrame(x = x, y = y, Batch = bc)
  plot_df <- plot_df[!(is.na(plot_df$x) | is.na(plot_df$y)), ]
  g1 <- ggplot(plot_df,
               aes(x = x, y = y, colour = Batch)) +
    geom_point() +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    geom_smooth(method = "lm", se = FALSE, aes(group = Batch), linetype = "dashed") +
    stat_cor(aes(color = Batch, label = after_stat(r.label)), method = "pearson",
             label.x.npc = "left", show.legend = FALSE, size = 3) +
    stat_cor(aes(label = after_stat(r.label)), method = "pearson", color = "black",
             label.x.npc = "center", show.legend = FALSE, size = 3.5) +
    labs(x = names[1],y = names[2], title = names[3])+
  theme(legend.position = position) +
    theme_minimal()
  g1
}

# Load Data
## scplainer batch corrected data
dataDir <- "~/scpCor/data/scplainer/"
prot_br <- readRDS(paste0(dataDir, "specht2021_corrected.rds"))

## Uncorrected data
scp <- specht2019v3()
scp <- aggregateFeaturesOverAssays(scp,
                                   i = "peptides",
                                   fcol = "protein",
                                   name = "proteins_processed",
                                   fun = colMedians,
                                   na.rm = TRUE)
prot_unc <- getWithColData(scp, "proteins_processed")

prot_br <- prot_br[, prot_br$SampleType == "Macrophage"]
prot_unc <- prot_unc[, prot_unc$SampleType == "Macrophage"]

# All pairwise correlations
## Keep only shared proteins and cells
shared_prots <- intersect(rownames(prot_br), rownames(prot_unc))
shared_cells <- intersect(colnames(prot_br), colnames(prot_unc))

prot_br <- prot_br[shared_prots, shared_cells]
prot_unc <- prot_unc[shared_prots, shared_cells]

assay_br <- assay(prot_br) ## scplainer batch corrected data
batch <- colData(prot_br)$lcbatch ## Batch information
assay_unc <- assay(prot_unc) ## Uncorrected data

## Calculate correlations and number of overlapping observations.
cor_br <- cor(t(assay(prot_br)), method = "pearson",
              use = "pairwise.complete.obs")
n_br <- crossprod(!is.na(t(assay(prot_br))))

cor_unc <- cor(t(assay(prot_unc)), method = "pearson",
               use = "pairwise.complete.obs")
n_unc <- crossprod(!is.na(t(assay(prot_unc))))

## Calculate metrics to determine pairs of proteins that are correlated due to
## batch effects.
# ind <- which(upper.tri(cor_br - cor_unc) , arr.ind = TRUE )
# long <- data.frame(Var1 = colnames(cor_br - cor_unc)[ind[, 2]] ,
#                Var2 = rownames(cor_br - cor_unc)[ind[, 1]] ,
#                cor_br = cor_br[ind],
#                cor_unc = cor_unc[ind],
#                n_br = n_br[ind],
#                n_unc = n_unc[ind])
# ## Calculate the Simpson's Paradox
# metrics <- long |>
#   mutate(ARI_br = pmap_dbl(list(Var1, Var2), calc_split, assay_br, batch),
#          CON_br = pmap_dbl(list(Var1, Var2), calc_con, assay_br, batch),
#          ARI_unc = pmap_dbl(list(Var1, Var2), calc_split, assay_unc, batch),
#          CON_unc = pmap_dbl(list(Var1, Var2), calc_con, assay_unc, batch)
#          )
# saveRDS(metrics, "data/metrics.rds")
metrics <- readRDS("data/metrics.rds")
complete_metrics <- na.omit(metrics)

## Pairs that are most affected by Simpsons Paradox
ind <- which(complete_metrics$ARI_unc >= 0 &
               complete_metrics$CON_unc >= 0 &
               complete_metrics$n_unc > 20 &
               complete_metrics$n_br > 20, arr.ind = TRUE)
top_hits <- complete_metrics[ind, ]

## Pair with batch effects masked genuine correlation
which(top_hits$Var2 == "P00390" & top_hits$Var1 == "P11142")
pair <- 18696 ## A Pair with 3 batches, (most include only 2)
x_unc <- assay_unc[top_hits$Var1[pair], ]
y_unc <- assay_unc[top_hits$Var2[pair], ]
p1 <- scatter_plot(x_unc, y_unc, batch,
                   names = c(top_hits$Var1[pair], top_hits$Var2[pair],
                             "uncorrected"))

x_br <- assay_br[top_hits$Var1[pair], ]
y_br <- assay_br[top_hits$Var2[pair], ]
p2 <- scatter_plot(x_br, y_br, batch,
                   names = c(top_hits$Var1[pair], top_hits$Var2[pair],
                             "scplainer corrected"),
                   position = "right")

## Pair with batch effects lead to correlation
which(top_hits$Var2 == "P46777" & top_hits$Var1 == "Q99878")
pair <- 331327 ## A Pair with 3 batches, (most include only 2)
x_unc <- assay_unc[top_hits$Var1[pair], ]
y_unc <- assay_unc[top_hits$Var2[pair], ]
p3 <- scatter_plot(x_unc, y_unc, batch,
                   names = c(top_hits$Var1[pair], top_hits$Var2[pair],
                             "uncorrected"))

x_br <- assay_br[top_hits$Var1[pair], ]
y_br <- assay_br[top_hits$Var2[pair], ]
p4 <- scatter_plot(x_br, y_br, batch,
                   names = c(top_hits$Var1[pair], top_hits$Var2[pair],
                             "scplainer corrected"),
                   position = "right")

# ggsave(
#   filename = "figures/BE_pairwise_tp.jpeg",
#   plot = p1 + p2,
#   width = 3000, height = 1200, units = "px")
# ggsave(
#   filename = "figures/BE_pairwise_tp.svg",
#   plot = p1 + p2,
#   width = 3000, height = 1200, units = "px")

# ggsave(
#   filename = "figures/BE_pairwise_fp.jpeg",
#   plot = p3 + p4,
#   width = 3000, height = 1200, units = "px")
# ggsave(
#   filename = "figures/BE_pairwise_fp.svg",
#   plot = p3 + p4,
#   width = 3000, height = 1200, units = "px")

# Technical correlations end up in modules.
## Detect Protein Modules
mod_br <- hierarchical(compCor(assay(prot_br), pNA = 0.75), minCSize = 10)
mod_unc <- hierarchical(compCor(assay(prot_unc), pNA = 0.765), minCSize = 10)

## Select module that contains batch effect driven correlations.
tech_prots <- unique(top_hits$Var1, top_hits$Var2)
mod_ind <- which.max(sapply(mod_unc, function(x) { mean(x %in% tech_prots)}))
plot_prot <- mod_unc[[mod_ind]] ## extract module proteins

## Subset correlation matrix for module proteins
tech_cor <- cor_unc[plot_prot, plot_prot]
corrected_cor <- cor_br[plot_prot, plot_prot]
tech_cor[upper.tri(tech_cor)] <- corrected_cor[upper.tri(corrected_cor)]
diag(tech_cor) <- NA

## Plot heatmap of correlations --> upper triangle scplainer corrected, lower
## triangle uncorrected.
plot_df <- as.data.frame(as.table(tech_cor))
colnames(plot_df) <- c("Prot1", "Prot2", "Cor")

g <- ggplot(plot_df, aes(x = Prot1, y = Prot2, fill = Cor)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       name = "Pearson Cor.") +
  labs(title = "Upper Triangle corrected | Lower Triangle Uncorrected") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank())

ggsave(
  filename = "figures/BE_module.jpeg",
  plot = g,
  width = 2000, height = 1800, units = "px")
# ggsave(
#   filename = "figures/BE_module.svg",
#   plot = g,
#   width = 2000, height = 1800, units = "px")

