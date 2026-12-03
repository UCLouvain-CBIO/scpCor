
#!/usr/bin/env Rscript
library("roxygen2")
roxygen2::roxygenise()
library("scpCor")
library("parallel")

all_benchmark <- readRDS("data/all_benchmark.rds")
best_mods <- all_benchmark$best_mods
universes <- all_benchmark$universes

## GO_DATA objects
go_versions <- list.files("data/go_versions/", full.names = TRUE)

all_results <- list()
for (best in names(best_mods)) {
  modules <- best_mods[[best]][[1]]$modules
  data <- strsplit(best, "_")[[1]][[1]]

  all_enr <- list()
  for (go in go_versions) {
    GO_DATA <- prepareGO(go, universes[[data]])
    version <- sub(".rds", "", strsplit(go, "/")[[1]][[4]])
    enr_res <- mclapply(modules, function(module) {
      enrichGOlight(module, GO_DATA, universe = universes[[data]],
                    pvalueCutoff = 1)
    }, mc.cores = detectCores() - 2)

    enr_res <- lapply(enr_res, as.data.frame)
    df <- do.call(rbind, enr_res)
    all_enr[[version]] <- df
  }
  all_results[[best]] <- all_enr
  saveRDS(all_results, "data/go_versions.rds")
}

