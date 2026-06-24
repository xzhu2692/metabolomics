# ============================================================
# Differential metabolomics analysis in R
# Methods:
# - Welch t-test
# - limma
# - FDR correction
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
output_dir <- "results/R_differential_metabolomics"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
group_col <- "group"
case_group <- "Case"
control_group <- "Control"

create_dir(output_dir)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
feature_meta <- dat$feature_meta
mat <- dat$mat
metadata <- dat$metadata

keep <- metadata[[group_col]] %in% c(case_group, control_group)
mat <- mat[, keep, drop = FALSE]
metadata <- metadata[keep, , drop = FALSE]

group <- factor(metadata[[group_col]], levels = c(control_group, case_group))

# ---------------------------
# limma analysis
# ---------------------------

design <- model.matrix(~ group)
fit <- lmFit(mat, design)
fit <- eBayes(fit)

limma_res <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
limma_res[[feature_id_col]] <- rownames(limma_res)

limma_out <- feature_meta %>%
  inner_join(limma_res, by = feature_id_col)

write.csv(limma_out, file.path(output_dir, "limma_differential_metabolites.csv"), row.names = FALSE)

# ---------------------------
# Simple Welch t-test
# ---------------------------

results <- lapply(rownames(mat), function(fid) {
  case_values <- mat[fid, group == case_group]
  control_values <- mat[fid, group == control_group]

  p_value <- t.test(case_values, control_values)$p.value
  fc <- mean(case_values, na.rm = TRUE) / mean(control_values, na.rm = TRUE)

  data.frame(
    feature_id = fid,
    case_mean = mean(case_values, na.rm = TRUE),
    control_mean = mean(control_values, na.rm = TRUE),
    fold_change = fc,
    log2_fold_change = log2(fc),
    p_value = p_value
  )
})

ttest_res <- bind_rows(results) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr)

ttest_out <- feature_meta %>%
  inner_join(ttest_res, by = feature_id_col)

write.csv(ttest_out, file.path(output_dir, "ttest_differential_metabolites.csv"), row.names = FALSE)

message("R differential metabolomics analysis finished.")
