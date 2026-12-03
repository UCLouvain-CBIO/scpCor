
#!/usr/bin/env Rscript

# Packages
library("ggplot2")
library("tidyverse")
library("patchwork")
library("org.Hs.eg.db")
library("org.Mm.eg.db")

annot_size_thr <- 200
padj_thr <- 0.05
all_benchmark <- readRDS("data/all_benchmark.rds")

all_results <- all_benchmark$benchmark
universes <- all_benchmark$universes
best_mods <- all_benchmark$best_mods

## Load KEGG and GO annotations
kegg <- readRDS(paste0("data/KEGG_DATA.rds"))
go <- readRDS(paste0("data/GO_DATA.rds"))

kegg_m <- readRDS(paste0("data/KEGG_DATA_mouse.rds"))
go_m <- readRDS(paste0("data/GO_DATA_mouse.rds"))

## Rename cell type names
all_results$cell_type <- sub("mono", "Monocyte", all_results$cell_type)
all_results$cell_type <- sub("macro", "Macrophage", all_results$cell_type)
all_results$cell_type <- sub("day0", "Control", all_results$cell_type)
all_results$cell_type <- sub("day9", "TGFB", all_results$cell_type)
all_results$cell_type <- sub("cdPos", "CD 38+", all_results$cell_type)
all_results$cell_type <- sub("control", "Control", all_results$cell_type)
all_results$cell_type <- sub("mela", "Melanoma", all_results$cell_type)

## Enrichments of best module sets
idx <- seq(1, nrow(all_results))
all_res <- list()
for (id in idx) {
  modules <- best_mods[[id]][[1]]$modules
  dataset <- all_results[id, ]$dataset
  enrich_list <- lapply(1:length(modules), function(i) {
    module <- modules[[i]]
    org <- if (dataset == "woo2022") "mmu" else "hsa"
    data_base <- all_results$annotation[id]
    if (data_base == "kegg200") { ## KEGG reject to many requests, internal call
      if (org == "hsa") {
        res <- clusterProfiler::enricher(module,
                    TERM2GENE = stack(kegg$PATHID2EXTID)[, c("ind", "values")],
                    TERM2NAME = data.frame(term = names(kegg$PATHID2NAME),
                                           name = unname(kegg$PATHID2NAME)),
                    pvalueCutoff = padj_thr,
                    universe = universes[[dataset]],
                    maxGSSize = annot_size_thr)
      } else {
        res <- clusterProfiler::enricher(module,
                    TERM2GENE = stack(kegg_m$PATHID2EXTID)[, c("ind", "values")],
                    TERM2NAME = data.frame(term = names(kegg_m$PATHID2NAME),
                                           name = unname(kegg_m$PATHID2NAME)),
                    pvalueCutoff = padj_thr,
                    universe = universes[[dataset]],
                    maxGSSize = annot_size_thr)
      }

    } else if(data_base != "kegg200") {
      if (data_base == "go_cc200") my_ont <- "CC"
      if (data_base == "go_mf200") my_ont <- "MF"
      if (data_base == "go_bp200") my_ont <- "BP"

      if (org == "mmu") org <- org.Mm.eg.db else org <- org.Hs.eg.db
      res <- clusterProfiler::enrichGO(module,
                                OrgDb = org,
                                keyType = "UNIPROT",
                                ont = my_ont,
                                pvalueCutoff = padj_thr,
                                universe = universes[[dataset]],
                                maxGSSize = annot_size_thr)
    }
    if(!is.null(res) && nrow(as.data.frame(res)) > 0) {
      x <- as.data.frame(res)
      x$Module <- i
      x
    } else {
      NULL
    }
  })
  x <- dplyr::bind_rows(enrich_list)
  rownames(x) <- NULL
  # Force Module to contain ALL module levels
  x$Module <- factor(x$Module, levels = seq_along(modules))
  all_res[[id]] <- x
}

## Term/pathway sizes
kegg_size <- unlist(lapply(kegg$PATHID2EXTID, length))
go_size <- unlist(lapply(go$PATHID2EXTID, length))

to_remove <- names(kegg_size[kegg_size >= annot_size_thr])
to_remove <- c(to_remove, names(go_size[go_size >= annot_size_thr]))
term_names <- c(kegg$PATHID2NAME, go$PATHID2NAME[names(go_size)])

## Large Terms/pathways to be removed
to_remove <- as.vector(term_names[to_remove])

parameters <- list(
    hierarchical = c("corr.: ", "minCSize: "),
    slavov = c("corr.: ", "minCSize: "),
    wgcna = c("minCSize: ", "network-type: "),
    diffcoex = c("minCSize: "),
    som = c("minCSize: ", "grid size: "),
    ICAclust = c("minCSize: ", "variance thr.: "),
    agglomerative = c("corr.: ", "minCSize: "),
    spectralClust = c("minCSize: ", "number of clusters: "),
    PWNCut = c("number of clusters: ", "overlap thr.: "))

## Show only top 3 enriched terms per module
make_enrich_plot <- function(id, show_title = TRUE) {
  if (is.null(all_res[[id]]) || length(all_res[[id]]) == 0) {
    return(ggplot() + theme_void())
  }
  res <- all_res[[id]]
  res <- res[!(res$Description %in% to_remove), ]
  y <- if (nrow(res) > 0) {
    res %>%
      dplyr::group_by(Module) %>%
      dplyr::slice_min(p.adjust, n = 3) %>%
      dplyr::ungroup()
  } else {
    tibble()
  }
  l <- all_results[id, ]
  l$dataset <- sub("derks2021", "Derks et al. (2023)", l$dataset)
  l$dataset <- sub("khan2023", "Khan et al. (2025)", l$dataset)
  l$dataset <- sub("krull2024", "Krull et al. (2024)", l$dataset)
  l$dataset <- sub("leduc2022", "Leduc et al. (2022)", l$dataset)
  l$dataset <- sub("schoof2021", "Schoof et al. (2021)", l$dataset)
  l$dataset <- sub("specht2021", "Specht et al. (2021)", l$dataset)
  l$dataset <- sub("woo2022", "Woo et al. (2022)", l$dataset)

  best_by <- l$metric
  data_label <- paste(c(l$dataset, l$cell_type), collapse = ", ")
  data_base <- all_results$annotation[id]
  params <- parameters[[l$top_method]]
  parameter_l <- paste(sapply(seq_along(params), function(pi) {
    val <- unlist(strsplit(l$best_parameter, "_"))[pi]
    paste0(params[pi], val)
  }), collapse = " / ")
  module_label <- paste0(paste(c(l$top_preprocess, l$top_method),
                               collapse = " / "),
                         "\n", parameter_l)
  my_title <- if (show_title) {
    switch(data_base,
           kegg200  = paste0("KEGG Enrichment Across Modules\n", data_label),
           go_cc200 = paste0("GO Cellular Compartment Enrichment Across Modules\n", data_label),
           go_mf200 = paste0("GO Molecular Function Enrichment Across Modules\n", data_label),
           go_bp200 = paste0("GO Biological Process Enrichment Across Modules\n", data_label))
  } else {
    ""
  }
  y_axis <- switch(data_base,
                   kegg200 = "KEGG Pathways",
                   go_cc200 = "GO Cellular Compartment Terms",
                   go_mf200 = "GO Molecular Function Terms",
                   go_bp200 = "GO Biological Process Terms")

  subtitle <- paste0(module_label, "\nthe best module set by ", best_by)
  if (nrow(y) == 0) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No significant enrichment found",
               size = 5, hjust = 0.5) +
      theme_void() +
      ggtitle(my_title, subtitle = subtitle)
  } else {
    ggplot(y, aes(x = as.factor(Module), y = Description,
                  size = Count, color = p.adjust)) +
      geom_point() +
      scale_x_discrete(drop = TRUE) +
      scale_color_gradient(low = "red", high = "blue") +
      theme_bw() +
      ylab(y_axis) + xlab("Modules") +
      ggtitle(my_title, subtitle = subtitle) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
}

blank_plot <- ggplot() + theme_void()
## Group by dataset + cell_type + annotation and save one file per group
pairs <- all_results %>%
  distinct(dataset, cell_type, annotation) %>%
  arrange(annotation, dataset, cell_type)

for (pi in 1:nrow(pairs)) {
  ds  <- pairs$dataset[pi]
  ct  <- pairs$cell_type[pi]
  ann <- pairs$annotation[pi]
  ids <- which(all_results$dataset == ds &
                 all_results$cell_type == ct &
                 all_results$annotation == ann)
  id_bhi    <- ids[all_results$metric[ids] == "BHI"]
  id_zscore <- ids[all_results$metric[ids] == "Z_score"]
  p_bhi <- if (length(id_bhi) > 0 && !is.null(all_res[[id_bhi]])) {
    make_enrich_plot(id_bhi, show_title = TRUE)
  } else {
    blank_plot
  }
  p_zscore <- if (length(id_zscore) > 0 && !is.null(all_res[[id_zscore]])) {
    make_enrich_plot(id_zscore, show_title = FALSE)
  } else {
    blank_plot
  }

  ## Safe file saving
  if (ct == "Monocyte") ct <- "mono"
  if (ct == "Macrophage") ct <- "macro"
  if (ct == "Control") ct <- "day0"
  if (ct == "TGFB") ct <- "day9"
  if (ct == "CD 38+") ct <- "cdPos"
  if (ct == "Control") ct <- "control"
  if (ct == "Melanoma") ct <- "mela"

  save_label <- paste(c(ds, ct), collapse = "_")
  save_label <- switch(ann,
                       kegg200 = paste0("bestKEGG/", save_label),
                       go_cc200 = paste0("bestGOCC/", save_label),
                       go_mf200 = paste0("bestGOMF/", save_label),
                       go_bp200 = paste0("bestGOBP/", save_label)
  )
  # ggsave(filename = paste0("figures/", save_label, ".svg"),
  #        plot = p_bhi + p_zscore, width = 4200, height = 2000, units = "px")
  ggsave(filename = paste0("figures/", save_label, ".jpeg"),
         plot = p_bhi + p_zscore, width = 4200, height = 2000, units = "px")
}

