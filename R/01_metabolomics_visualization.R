# ============================================================
# Metabolomics visualization in R
# Inputs:
# - Processed feature table
# - Sample metadata
# - Differential analysis result
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(pheatmap)
  library(corrplot)
  library(patchwork)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
differential_csv <- "results/06_differential_metabolites.csv"
output_dir <- "results/R_metabolomics_visualization"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
group_col <- "group"

create_dir(output_dir)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
mat <- dat$mat
metadata <- dat$metadata

# ---------------------------
# PCA score plot
# ---------------------------

pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
scores <- as.data.frame(pca$x[, 1:3])
scores[[sample_id_col]] <- rownames(scores)
scores <- cbind(scores, metadata)

explained <- pca$sdev^2 / sum(pca$sdev^2)

p_pca <- ggplot(scores, aes(x = PC1, y = PC2, color = .data[[group_col]])) +
  geom_point(size = 3, alpha = 0.85) +
  theme_classic() +
  labs(
    title = "PCA score plot",
    x = paste0("PC1 (", round(explained[1] * 100, 1), "%)"),
    y = paste0("PC2 (", round(explained[2] * 100, 1), "%)")
  )

save_plot(p_pca, file.path(output_dir, "pca_score_plot.png"), width = 7, height = 6)

# ---------------------------
# Sample correlation heatmap
# ---------------------------

sample_cor <- cor(mat, use = "pairwise.complete.obs", method = "spearman")

png(file.path(output_dir, "sample_correlation_heatmap.png"), width = 1000, height = 900)
pheatmap(sample_cor, main = "Sample correlation heatmap")
dev.off()

# ---------------------------
# Feature heatmap for top variable features
# ---------------------------

feature_var <- apply(mat, 1, var, na.rm = TRUE)
top_features <- names(sort(feature_var, decreasing = TRUE))[1:min(50, length(feature_var))]
mat_top <- mat[top_features, , drop = FALSE]

annotation_col <- data.frame(group = metadata[[group_col]])
rownames(annotation_col) <- metadata[[sample_id_col]]

png(file.path(output_dir, "top_variable_feature_heatmap.png"), width = 1100, height = 900)
pheatmap(
  mat_top,
  scale = "row",
  annotation_col = annotation_col,
  show_colnames = FALSE,
  main = "Top variable metabolites/features"
)
dev.off()

# ---------------------------
# Volcano plot
# ---------------------------

if (file.exists(differential_csv)) {
  diff <- read.csv(differential_csv, check.names = FALSE)

  if (all(c("log2_fold_change", "welch_t_fdr") %in% colnames(diff))) {
    diff$significant <- diff$welch_t_fdr < 0.05 & abs(diff$log2_fold_change) > 1

    p_volcano <- ggplot(diff, aes(x = log2_fold_change, y = -log10(welch_t_fdr + 1e-300), color = significant)) +
      geom_point(alpha = 0.7) +
      theme_classic() +
      labs(
        title = "Differential metabolomics volcano plot",
        x = "log2 fold change",
        y = "-log10 FDR"
      )

    save_plot(p_volcano, file.path(output_dir, "volcano_plot.png"), width = 7, height = 6)
  }
}

message("Metabolomics visualization finished.")
