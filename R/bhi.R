#' @title Calculate Biological Homogeneity Index (BHI) for Protein Modules
#'
#' @description
#' Computes the Biological Homogeneity Index (BHI) for a set of protein modules
#' given protein-to-pathway (e.g., KEGG) annotations. The BHI quantifies how
#' biologically coherent each module is, based on shared functional annotations.
#'
#' @param modules A list of character vectors, where each vector contains
#' proteins in a module. Each protein can be a semicolon-separated string; the
#' function will split them into individual protein IDs.
#' @param annotations A data frame containing protein-to-term mappings, with at
#' least columns `from` (e.g. KEGG Pathways) and `to` (e.g. protein ID).
#'
#' @details
#' The function constructs a binary annotation matrix (proteins × Pathways)
#' and maps cluster memberships for each protein. Overlapping modules,
#' non-annotated or non-clustered proteins are handled.
#'
#' @return
#' A numeric value representing the BHI score for the given set of modules.
#' Values closer to 1 indicate higher biological homogeneity.
#'
#' @export
#'

bhi <- function(modules, annotations) {
  # Split modules into lists of proteins
  modules <- lapply(modules, function(x) unlist(strsplit(x, ";")))
  names(modules) <- 1:length(modules)

  # Define the universe of proteins (all unique proteins in modules)
  universe <- unique(unlist(modules))

  # Filter annotation data
  data_filtered <- annotations[annotations$to %in% universe, , drop = FALSE]

  # Remove pathways ('from') that occur only once
  from_counts <- table(data_filtered$from)
  keep_from <- names(from_counts[from_counts > 1])
  data_filtered <- data_filtered[data_filtered$from %in% keep_from, , drop = FALSE]

  # Create a binary annotation matrix (proteins x pathways)
  annot <- as.matrix(table(data_filtered$to, data_filtered$from) > 0)

  # Create binary membership matrix (proteins x clusters)
  module_names <- names(modules)
  memberships <- matrix(FALSE,
                        nrow = length(universe),
                        ncol = length(module_names),
                        dimnames = list(universe, module_names))

  # Fill in TRUE for proteins belonging to each module
  for (m in module_names) {
    present <- intersect(modules[[m]], universe)
    memberships[present, m] <- TRUE
  }

  # Extend annotation matrix to include unannotated proteins
  to_add <- setdiff(rownames(memberships), rownames(annot))
  if (length(to_add) > 0) {
    mat <- matrix(FALSE,
                  nrow = length(to_add),
                  ncol = ncol(annot),
                  dimnames = list(to_add, colnames(annot)))
    annot <- rbind(annot, mat)
  }

  # Order annotation rows to match membership rows
  annot <- annot[rownames(memberships), , drop = FALSE]

  # Compute Biological Homogeneity Index (BHI) allowing overlaps
  return(myBHI(memberships, annot))
}


## Adapted from clValid::BHI()
myBHI <- function(statClust, annotation) {
  # statClust: binary matrix (rows = elements, cols = clusters)
  # annotation: binary matrix (rows = elements, cols = functional categories)

  bhi <- numeric(ncol(statClust))
  names(bhi) <- colnames(statClust)

  for (k in seq_len(ncol(statClust))) {
    Ck.idx <- which(statClust[, k])
    if (length(Ck.idx) < 2) next

    Ck.bhi <- 0
    for (i in Ck.idx) {
      B <- which(annotation[i, ])
      if (length(B) == 0) next

      annot <- annotation[Ck.idx[Ck.idx != i], B, drop = FALSE]
      if (length(B) == 1)
        Ck.bhi <- Ck.bhi + sum(annot)
      else
        Ck.bhi <- Ck.bhi + sum(rowSums(annot) > 0)
    }

    nk <- sum(rowSums(annotation[Ck.idx, , drop = FALSE]) > 0)
    if (nk > 1)
      bhi[k] <- Ck.bhi / (nk * (nk - 1))
  }

  mean(bhi, na.rm = TRUE)
}

