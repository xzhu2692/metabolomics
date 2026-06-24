# ============================================================
# Common R utility functions for metabolomics
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
})

create_dir <- function(path) {
  # Create a directory if it does not exist.
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

save_plot <- function(p, filename, width = 7, height = 5, dpi = 300) {
  # Save ggplot object with consistent settings.
  ggsave(filename = filename, plot = p, width = width, height = height, dpi = dpi)
}

read_metabolomics_matrix <- function(feature_csv, metadata_csv, feature_id_col = "feature_id", sample_id_col = "sample_id") {
  # Read feature table and metadata, then return list(feature_meta, matrix, metadata).
  features <- read.csv(feature_csv, check.names = FALSE)
  metadata <- read.csv(metadata_csv, check.names = FALSE)
  metadata[[sample_id_col]] <- as.character(metadata[[sample_id_col]])

  sample_cols <- intersect(metadata[[sample_id_col]], colnames(features))
  feature_meta <- features[, setdiff(colnames(features), sample_cols), drop = FALSE]

  mat <- features[, sample_cols, drop = FALSE]
  rownames(mat) <- features[[feature_id_col]]
  mat <- as.matrix(sapply(mat, as.numeric))
  rownames(mat) <- features[[feature_id_col]]

  metadata <- metadata[match(colnames(mat), metadata[[sample_id_col]]), , drop = FALSE]

  return(list(feature_meta = feature_meta, mat = mat, metadata = metadata))
}

pareto_scale <- function(mat) {
  # Pareto scale features by rows.
  row_means <- rowMeans(mat, na.rm = TRUE)
  row_sds <- apply(mat, 1, sd, na.rm = TRUE)
  scaled <- sweep(mat, 1, row_means, "-")
  scaled <- sweep(scaled, 1, sqrt(row_sds), "/")
  scaled[is.na(scaled)] <- 0
  return(scaled)
}
