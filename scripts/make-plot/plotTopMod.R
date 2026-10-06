
#!/usr/bin/env Rscript

# Packages
library("ggplot2")
library("patchwork")
library("scp")

annot_size_thr <- 200
all_benchmark <- readRDS("data/all_benchmark.rds")
best_mods <- all_benchmark$best_mods ## Best module sets

## Data names
data_names <- c("derks2021_mela", "derks2021_U937", "khan2023_day0",
                "khan2023_day9", "krull2024_control", "krull2024_IFNy",
                "leduc2022_mela", "leduc2022_mono", "schoof2021_cdPos",
                "schoof2021_LSC", "woo2022_control", "woo2022_LPS48",
                "specht2021_macro", "specht2021_mono")
## Annotations
KEGG_h <- readRDS("data/KEGG_DATA.rds")
GO_h <- readRDS("data/GO_DATA.rds")
KEGG_m <- readRDS("data/KEGG_DATA_mouse.rds")
GO_m <- readRDS("data/GO_DATA_mouse.rds")

## ID to Description map
id_to_name <- c(KEGG_h$PATHID2NAME, GO_h$PATHID2NAME,
                KEGG_m$PATHID2NAME, GO_m$PATHID2NAME)

## Remove broad terms
kegg_size <- unlist(lapply(KEGG_h$PATHID2EXTID, length))
go_size <- unlist(lapply(GO_h$PATHID2EXTID, length))
to_keep <- names(kegg_size[kegg_size < annot_size_thr])
to_keep <- unique(c(to_keep, names(go_size[go_size < annot_size_thr])))

## generate data by enriched term list
data_terms <- lapply(data_names, function(d_name) {
  mod_names <- names(best_mods)[grepl(d_name, names(best_mods))]
  terms <- unlist(lapply(best_mods[mod_names], function(x) {
    c(unlist(x[[1]]$interprets_kegg), unlist(x[[1]]$interprets_go))
    }))
  terms <- terms[terms %in% to_keep]
})
names(data_terms) <- data_names
all_counts <- table(unlist(data_terms))

data_terms_freq <- lapply(data_terms, table) ## Freq of terms by dataset
counts <- table(unlist(lapply(data_terms_freq, names))) ## Term freq per data

## Shared terms, terms that detected in majority of datasets
shared_terms <- names(counts[counts >= 8])
shared_counts <- all_counts[names(all_counts) %in% shared_terms]

names(shared_counts) <- id_to_name[names(shared_counts)]
shared_freq <- tail(shared_counts[order(shared_counts)], 16)

## Unique Terms
unique_terms <- names(counts[counts < 8])
data_terms_unique <- lapply(data_terms_freq, function(x) {
  x <- x[names(x) %in% unique_terms]})

data_desc_unique <- lapply(data_terms_unique, function(x) {
  names(x) <- id_to_name[names(x)]
  x
  })

all_freqs <- data_desc_unique
all_freqs$shared <- shared_freq

plot_list <- list()
for (data_name in c("shared", data_names)) {
  term_freq <- all_freqs[[data_name]]
  term_freq <- tail(term_freq[order(term_freq)], 15)
  names(term_freq) <- substr(names(term_freq), start = 1, stop = 35)
  df <- data.frame(
    Term = names(term_freq),
    Frequency = as.numeric(term_freq)
    )
  # Lock in the order of the terms so ggplot doesn't re-sort them alphabetically
  df$Term <- factor(df$Term, levels = df$Term)
  if (data_name == "shared") title <- "a) Shared Annotations"
  if (startsWith(data_name, "derks2021")) {
    if (endsWith(data_name, "mela")) {
      title <- "b) Derks et. al., (2021), Melanoma"
    } else {
      title <- "c) Derks et. al., (2021), U937"
    }
  }
  if (startsWith(data_name, "khan2023")) {
    if (endsWith(data_name, "day0")) {
      title <- "d) Khan et. al., (2023), Control"
    } else {
      title <- "e) Khan et. al., (2023), TGFB"
    }
  }
  if (startsWith(data_name, "krull2024")) {
    if (endsWith(data_name, "control")) {
      title <- "f) Krull et. al., (2024), Control"
    } else {
      title <- "g) Krull et. al., (2024), IFNy"
    }
  }
  if (startsWith(data_name, "leduc2022")) {
    if (endsWith(data_name, "mela")) {
      title <- "h) Leduc et. al., (2022), Melanoma"
    } else {
      title <- "k) Leduc et. al., (2022), Monocyte"
    }
  }
  if (startsWith(data_name, "schoof2021")) {
    if (endsWith(data_name, "cdPos")) {
      title <- "l) Schoof et. al., (2021), CD38 +"
    } else {
      title <- "m) Schoof et. al., (2021), LSC"
    }
  }
  if (startsWith(data_name, "specht2021")) {
    if (endsWith(data_name, "mono")) {
      title <- "s) Specht et. al., (2021), Monocyte"
    } else {
      title <- "r) Specht et. al., (2021), Macrophage"
    }
  }
  if (startsWith(data_name, "woo2022")) {
    if (endsWith(data_name, "control")) {
      title <- "n) Woo et. al., (2022), Control"
    } else {
      title <- "p) Woo et. al., (2022), LPS"
    }
  }
  p <- ggplot(df, aes(x = Frequency, y = Term)) +
    geom_bar(stat = "identity", fill = "skyblue", color = "black", width = 0.4) +
    theme_minimal() +
    labs(
      title = title,
      x = "Number of Significantly Enriched Modules",
      y = NULL
    ) +
    theme(
      axis.text.y = element_text(size = 10),
      plot.title = element_text(face = "bold", size = 14)
    )
  plot_list[[data_name]] <- p
}

# Combine all plots in the list into a 3-column grid
combined_plot <- wrap_plots(plot_list, ncol = 3) +
  plot_annotation(
    title = "Annotations of Best Module Sets",
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

# Save the combined plot
ggsave(
  filename = "figures/Figure4.jpeg",
  plot = combined_plot,
  width = 5300, height = 5000, units = "px")
# ggsave(
#   filename = "figures/Figure4.svg",
#   plot = combined_plot,
#   width = 5300, height = 5000, units = "px")

