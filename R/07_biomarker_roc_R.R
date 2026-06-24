# ============================================================
# Biomarker ROC analysis for top differential metabolites
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(pROC)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
differential_csv <- "results/06_differential_metabolites.csv"
output_dir <- "results/R_biomarker_roc"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
group_col <- "group"
case_group <- "Case"
control_group <- "Control"
top_n <- 10

create_dir(output_dir)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
mat <- dat$mat
metadata <- dat$metadata

diff <- read.csv(differential_csv, check.names = FALSE)

top_features <- diff %>%
  arrange(welch_t_fdr) %>%
  pull(.data[[feature_id_col]]) %>%
  head(top_n)

metadata$binary_group <- ifelse(metadata[[group_col]] == case_group, 1, 0)

roc_results <- list()

for (fid in top_features) {
  if (!fid %in% rownames(mat)) {
    next
  }

  score <- as.numeric(mat[fid, ])
  roc_obj <- roc(metadata$binary_group, score)

  auc_value <- as.numeric(auc(roc_obj))
  roc_results[[fid]] <- data.frame(feature_id = fid, AUC = auc_value)

  png(file.path(output_dir, paste0("ROC_", make.names(fid), ".png")), width = 700, height = 700)
  plot(roc_obj, main = paste0("ROC: ", fid, ", AUC = ", round(auc_value, 3)))
  dev.off()
}

out <- bind_rows(roc_results) %>%
  arrange(desc(AUC))

write.csv(out, file.path(output_dir, "top_feature_roc_auc.csv"), row.names = FALSE)

message("Biomarker ROC analysis finished.")
