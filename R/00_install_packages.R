# ============================================================
# Install R packages for metabolomics analysis
# ============================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "tidyverse",
  "ggplot2",
  "data.table",
  "pheatmap",
  "corrplot",
  "RColorBrewer",
  "viridis",
  "caret",
  "glmnet",
  "randomForest",
  "pROC",
  "ropls",
  "mixOmics",
  "limma",
  "sva",
  "lme4",
  "lmerTest",
  "survival",
  "survminer",
  "patchwork",
  "ggpubr"
)

bioc_packages <- c(
  "xcms",
  "CAMERA",
  "MSnbase",
  "BiocParallel",
  "impute",
  "ComplexHeatmap",
  "clusterProfiler",
  "KEGGREST"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install_if_missing(pkg)
  }
}

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

message("R package installation finished.")
