
## Load required packages
library("parallel")
library("purrr")
library("tidyverse")
library("ggplot2")
library("GO.db")
library("scales")
library("igraph")
library("patchwork")

## Load required data

## Load best ranked module sets for all dataset, cell types and annotations.
best_mods <- readRDS("data/bestMods.rds")

## ORA over all GO versions, pre-computed for all best ranked module sets.
versions <- sub(".rds", "", list.files("data/go_versions/")) # 2017 - 2024
all_results <- readRDS("data/go_versions.rds")

## Get the universe
all_benchmark <- readRDS("data/all_benchmark.rds")
universes <- all_benchmark$universes

## Term sizes of GO terms
GO_DATA <- readRDS("data/go_versions/GO_DATA_2024_04_18.rds")
term_sizes <- sapply(GO_DATA$PATHID2EXTID, length)
small_terms <- names(term_sizes[term_sizes <= 200])

## Case Study

### Leduc et al., (2022) pre-processed by scplainer and modules detected by
### spectral clustering in Melanoma cells.

### ORA results for all modules in GO Biological Process.

## Subset ORA across go versions only for one module set.
goVersions_mela <- all_results$leduc2022_mela_go_bp200_Z_score

## Keep only go versions from 2017 to 2024.
goVersions_mela[!(names(goVersions_mela) %in% versions)] <- NULL

## Get tha actual module proteins.
modules_mela <- best_mods$leduc2022_mela_go_bp200_Z_score[[1]]$modules

## Combine ORA results across versions into a dataframe.
combined_go_mela <- imap_dfr(goVersions_mela, function(go, version) {
  go$module <- sub("\\..*", "", rownames(go))
  go$version <- version
  return(go)
})
sorted_versions <- sort(unique(combined_go_mela$version))
combined_go_mela$version_num <- match(combined_go_mela$version, sorted_versions)

## GO ID to name mapping
id2name <- AnnotationDbi::Term(unique(combined_go_mela$ID))
combined_go_mela$Description <- as.vector(id2name[combined_go_mela$ID])

## Keep only small terms, filter broad GO terms
combined_go_mela <- combined_go_mela[combined_go_mela$ID %in% small_terms, ]

## Include category (CC, BP, MF)
id2ont <- AnnotationDbi::Ontology(unique(combined_go_mela$ID))
combined_go_mela$Category <- as.vector(id2ont[combined_go_mela$ID])

## Remove missing entries
combined_go_mela <- combined_go_mela[complete.cases(combined_go_mela), ]
rownames(combined_go_mela) <- NULL

## Significant ORA based on the last version (version 78)
lastORA_mela <- combined_go_mela |>
  filter(version_num == 78, p.adjust <= 0.01)

## Cluster terms by group occurrences
term_module <- lastORA_mela |>
  dplyr::select(Description, module) |>
  mutate(present = 1) |>
  pivot_wider(names_from = module,
              values_from = present,
              values_fill = 0) |>
  column_to_rownames("Description")

# Hierarchical clustering
hc <- hclust(dist(term_module, method = "binary"), method = "average")

# New Description order
term_order <- rownames(term_module)[hc$order]
lastORA_mela$Description <- factor(lastORA_mela$Description, levels = term_order)


## Plot only for Biological Process and Top 20 by p.adj
p1 <- ggplot(lastORA_mela |> dplyr::filter(Category == "BP" ) |>
               slice_min(order_by = p.adjust, n = 35),
             aes(x = as.factor(module), y = Description,
                 size = Count, color = p.adjust)) +
  geom_point() +
  scale_x_discrete(drop = TRUE) +
  scale_color_gradient(low = "red", high = "blue") +
  theme_bw() +
  labs(title = "GO Biological Process",
       x = "Modules") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## GO Enrichment Across GO Versions

### Selected an example module (module 3) and extracted significantly enriched
### terms in last GO version (2024). Then, plotted the change of significance
### across different GO versions.

## Select a module (3) and annotation category (Biological Process) and
## significant terms in last version.
df_plot <- combined_go_mela |> filter(module == 3,
                                      Category == "BP",
                                      Description %in% term_order) |>
  mutate(log10_padj = -log10(p.adjust),
         Significant = ifelse(p.adjust <= 0.01,
                              "Significant",
                              "Not significant"))

## Years
yrs <- str_extract(sorted_versions, "\\d{4}")
year_breaks <- match(unique(yrs), yrs)

p2 <- ggplot(df_plot, aes(x = version_num, y = Description)) +
  geom_point(aes(size = log10_padj, color = Significant)) +
  scale_color_manual(values = c(
    "Significant" = "firebrick",
    "Not significant" = "blue"
  )) +
  scale_size_continuous(name = expression(-log[10]("adj. p-value")),
                        range = c(0.5, 2.5),
                        guide = "none") +
  scale_x_continuous(breaks = year_breaks, labels = unique(yrs)) +
  labs(x = "GO release", y = NULL,
       title = "Module 3",
       color = "") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "right"
  )

## Check the evidence code proportions for module-terms across go versions.

## Raw annotation files which were long tabular data combined into one csv file.
## Unnecessary columns dropped to use memory more efficiently.
all_raw <- read.csv("data/go_versions/go/combined.csv")

## Evidence codes curated manually from GO website.
evidence_order <- c(
  "EXP", "IDA", "IPI", "IMP", "IGI", "IEP",
  "HTP", "HDA", "HMP", "HGI", "HEP",
  "IBA", "IBD", "IKR", "IRD",
  "ISS", "ISO", "ISA", "ISM", "IGC", "RCA",
  "TAS", "NAS",
  "IC", "IEA",
  "ND")
ev_desc <- c(rep("Direct Experimental", 6),
             rep("High-Throughput", 5),
             rep("Phylogenetic", 4),
             rep("Computational", 6),
             "Traceable Author", "Non-Traceable Author",
             "Curator Inferred", "Electronic",
             "No data")
names(ev_desc) <- evidence_order

ev_cols <- setNames(viridis_pal()(length(unique(ev_desc))), unique(ev_desc))

## Select module proteins
proteins <- modules_mela[[3]] ## Module 3 protein IDs

### A term that is significant in every release. However, evidence codes mostly
### became direct experimental evidence.

## Extract term ID and module proteins
term <- unique(df_plot[df_plot$Description == "rRNA processing", ]$ID)

## Subset the data to keep only module 3 proteins and term
sub_raw <- all_raw |> filter(ID == term, protein %in% proteins)

## Map evidence codes to evidence descriptions
sub_raw$evidence <- ev_desc[sub_raw$evidence]

## Apply evidence order
sub_raw$evidence <- factor(
  sub_raw$evidence,
  levels = unique(ev_desc),
  ordered = TRUE)

p3 <- ggplot(sub_raw, aes(x = version_num, fill = evidence)) +
  geom_bar(position = "fill", width = 1) +
  scale_fill_manual(values = ev_cols) +
  scale_y_continuous(labels = percent_format()) +
  scale_x_continuous(breaks = year_breaks, labels = unique(yrs)) +
  labs(x = "GO release", y = NULL,
       title = "Module 3: rRNA processing",
       fill = "Evidence code") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "right"
  )

### A term that increases significance in recent versions but evidence comes
### from non experimental source.

## Extract term ID and module proteins
term <- unique(df_plot[df_plot$Description == "cytoplasmic translation", ]$ID)

## Subset the data to keep only module 3 proteins and term
sub_raw <- all_raw |> filter(ID == term, protein %in% proteins)

## Map evidence codes to evidence descriptions
sub_raw$evidence <- ev_desc[sub_raw$evidence]

## Apply evidence order
sub_raw$evidence <- factor(
  sub_raw$evidence,
  levels = unique(ev_desc),
  ordered = TRUE)

p4 <- ggplot(sub_raw, aes(x = version_num, fill = evidence)) +
  geom_bar(position = "fill", width = 1, show.legend = TRUE) +
  scale_fill_manual(values = ev_cols) +
  scale_y_continuous(labels = percent_format()) +
  scale_x_continuous(breaks = year_breaks, labels = unique(yrs)) +
  labs(x = "GO release", y = NULL,
       title = "Module 3: cytoplasmic translation",
       fill = "Evidence code") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "right"
  )

### "rRNA processing" interpretation can be biologically more meaningful for
### module 3 since it is significant consistently in different go versions and
### proportion of experimental evidence increases over time.

### "cytoplasmic translation" term gets higher enrichment significance. However,
### increase in evidence mostly attributed to non-experimental sources.

## Protein-Protein Interaction Network validation

### As an orthogonal alternative to over representation analysis, we can map the
### module proteins on PPI networks and evaluate the proximity of module
### proteins relative to randomly selected proteins from network having same
### degree distribution.

## Prepare bioplex reference graph
bioplex <- read.delim("data/PPI/BioPlex_293T_Network_10K_Dec_2019.tsv")
bioplex <- bioplex[c("UniprotA", "UniprotB")]
g_bioplex <- graph_from_data_frame(bioplex, directed = FALSE)
vertices_bioplex <- as.character(unique(c(bioplex[[1]], bioplex[[2]])))

## Prepare string reference graph
string <- read.delim("data/PPI/9606.protein.links.v12.0.txt", sep = " ")
string <- string[string$combined_score >= 700, ] # High-confidence edges
string <- string[c("protein1", "protein2")]

aliases <- read.delim("data/PPI/9606.protein.aliases.v12.0.txt")
aliases <- aliases[aliases$source == "UniProt_AC", ]

# Map to protein IDs
replace_protein_ids <- function(protein_column, alias_df) {
  protein_column <- as.character(protein_column)
  match_indices <- match(protein_column, alias_df$X.string_protein_id)
  alias_values <- alias_df$alias[match_indices]
  return(ifelse(!is.na(alias_values), alias_values, protein_column))
}

# Apply replacement to both columns
string$protein1 <- replace_protein_ids(string$protein1, aliases)
string$protein2 <- replace_protein_ids(string$protein2, aliases)

g_string <- graph_from_data_frame(string, directed = FALSE)
vertices_string <- as.character(unique(c(string[[1]], string[[2]])))

string_degrees <- degree(g_string)
bioplex_degrees <- degree(g_bioplex)

### Helper functions

## calculate mean shortest paths for normally distributed connectedness
shortest_bioplex <- function(module){
  module_in_graph <- module[module %in% V(g_bioplex)$name]
  pairs <- combn(module_in_graph, 2, simplify = FALSE)
  if (length(pairs) > 1000) { ## shortest.paths takes time, so randomly 2k pairs
    pairs <- pairs[sample(seq(pairs), 1000)]
  }
  # Compute shortest path lengths for each pair
  distances <- sapply(pairs, function(pair) {
    sp <- suppressWarnings(shortest.paths(g_bioplex, v = pair[1], to = pair[2]))
    return(sp[1, 1])
  })
  finite_distances <- distances[is.finite(distances)]
  mean(finite_distances)
}
shortest_string <- function(module){
  module_in_graph <- module[module %in% V(g_string)$name]
  pairs <- combn(module_in_graph, 2, simplify = FALSE)
  if (length(pairs) > 1000) { ## shortest.paths takes time, so randomly 2k pairs
    pairs <- pairs[sample(seq(pairs), 1000)]
  }
  # Compute shortest path lengths for each pair
  distances <- sapply(pairs, function(pair) {
    sp <- suppressWarnings(shortest.paths(g_string, v = pair[1], to = pair[2]))
    return(sp[1, 1])
  })
  finite_distances <- distances[is.finite(distances)]
  mean(finite_distances)
}

sample_bio_rand <- function(mod) {
  rand_mod <- c()
  for (d in mod) {
    sub <- bioplex_degrees[bioplex_degrees == d]
    rand_mod <- c(rand_mod, sample(names(sub), 1))
  }
  rand_mod
}
sample_str_rand <- function(degrees) {
  rand_mod <- c()
  for (d in degrees) {
    sub <- string_degrees[string_degrees == d]
    rand_mod <- c(rand_mod, sample(names(sub), 1))
  }
  rand_mod
}

###

### Mean shortest path algorithm is slow and takes time to do for modules
### alongside many random modules. Uncomment to perform all the steps.
# results <- data.frame()
# mod_sizes <- lapply(modules_mela, length)
#
# ## Bioplex
# mods_bio <- lapply(modules_mela, function(mod) {mod[mod %in% vertices_bioplex]})
# degr_bio <- lapply(mods_bio, function(mod) {bioplex_degrees[mod]})
#
# cores <- detectCores() - 1
# res_bioplex <- mclapply(mods_bio, shortest_bioplex, mc.cores = cores)
# for (i in names(mods_bio)) {
#   mod <- degr_bio[[i]]
#   rand_bio <- vector("list", length = 200)
#   rand_bio <- lapply(rand_bio, function(x) {mod})
#   rand_bio <- mclapply(rand_bio, sample_bio_rand, mc.cores = cores)
#   rand_bio <- mclapply(rand_bio, shortest_bioplex, mc.cores = cores)
#
#   results <- rbind(results, data.frame(module = i,
#                                        size = mod_sizes[[i]],
#                                        mean_shortest = res_bioplex[[i]],
#                                        mean_shortest_rand = unlist(rand_bio),
#                                        reference = "bioplex"))
#   print(i)
# }
#
# # String
# mod_sizes <- lapply(modules_mela, length)
# mods_str <- lapply(modules_mela, function(mod) {mod[mod %in% vertices_string]})
# degr_str <- lapply(mods_str, function(mod) {string_degrees[mod]})
#
# res_string <- mclapply(mods_str, shortest_string, mc.cores = cores)
# for (i in names(mods_str)) {
#   mod <- degr_str[[i]]
#   rand_str <- vector("list", length = 200)
#   rand_str <- lapply(rand_str, function(x) {mod})
#   rand_str <- mclapply(rand_str, sample_str_rand, mc.cores = cores)
#   rand_str <- mclapply(rand_str, shortest_string, mc.cores = cores)
#
#   results <- rbind(results, data.frame(module = i,
#                                        size = mod_sizes[[i]],
#                                        mean_shortest = res_string[[i]],
#                                        mean_shortest_rand = unlist(rand_str),
#                                        reference = "string"))
# }
# saveRDS(results, "data/PPI.rds")

## Which modules are significant by network-based validation

## Load pre-computed
ppi_raw <- readRDS("data/PPI.rds")

ppi <- ppi_raw |>
  mutate(isLonger = mean_shortest >= mean_shortest_rand) |>
  group_by(module, reference) |>
  mutate(p_val = (sum(isLonger) + 1) / (n() + 1),
         Significant = ifelse(p_val <= 0.05,
                              "Significant",
                              "Not significant")) |>
  dplyr::select(module, reference, mean_shortest, p_val, Significant) |>
  distinct() |>
  ungroup()
ppi

p5 <- ggplot(ppi_raw, aes(x = module, y = mean_shortest_rand)) +
  geom_boxplot(outlier.shape = NA, fill = "grey", color = "black") +
  geom_point(data = ppi, aes(y = mean_shortest, color = Significant),
             shape = 18, size = 4) +
  facet_wrap(~ reference, scales = "free_y",
             labeller = as_labeller(c(bioplex = "Bioplex 3.0",
                                      string = "String v12.0"))) +
  scale_color_manual(values = c(
    "Significant" = "firebrick",
    "Not significant" = "blue"
  )) +
  labs(x = "Modules", y = "Mean shortest path", color = "") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )


## Module 3 is the only module whose members are significantly closer than
## expected by chance in both networks.

## Plot Figure 5
ev_shown <- intersect(unique(ev_desc),
                      unique(c(as.character(p3$data$evidence),
                               as.character(p4$data$evidence))))

year_axis <- theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

pA <- p1 + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
pB <- p2 + year_axis
pC <- p3 + scale_fill_manual(values = ev_cols, limits = ev_shown) +
  year_axis + theme(legend.position = "none")
pC <- free(pC)
pD <- p4 + scale_fill_manual(values = ev_cols, limits = ev_shown) + year_axis
pD <- free(pD)
pE <- free(p5)

fig5 <- pA + pB + pC + pD + pE +
  plot_layout(design = "
              AB
              CD
              EE
              ",
              widths = c(1, 1.25),
              heights = c(1.6, 0.8, 0.9)) +
  plot_annotation(tag_levels = "A", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 16, face = "bold"))
fig5

ggsave("figures/Figure5.jpeg", fig5,
       width = 15, height = 14, units = "in", dpi = 300)


