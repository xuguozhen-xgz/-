#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "BiocManager",
  "optparse",
  "Seurat",
  "tidyverse",
  "patchwork",
  "future",
  "Matrix"
)

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran) > 0) {
  install.packages(missing_cran, Ncpus = max(1L, parallel::detectCores() - 1L))
}

bioc_packages <- c(
  "scDblFinder",
  "SingleCellExperiment"
)

missing_bioc <- setdiff(bioc_packages, rownames(installed.packages()))
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE, Ncpus = max(1L, parallel::detectCores() - 1L))
}
