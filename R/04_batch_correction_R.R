# ============================================================
# Batch effect correction for metabolomics
# Methods:
# - limma removeBatchEffect
# - ComBat from sva
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(sva)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
output_dir <- "results/R_batch_correction"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
batch_col <- "batch"
group_col <- "group"

create_dir(output_dir)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
feature_meta <- dat$feature_meta
mat <- dat$mat
metadata <- dat$metadata

if (!batch_col %in% colnames(metadata)) {
  stop("Batch column not found in metadata.")
}

batch <- as.factor(metadata[[batch_col]])
group <- as.factor(metadata[[group_col]])

# ---------------------------
# limma removeBatchEffect
# ---------------------------

design <- model.matrix(~ group)
mat_limma <- removeBatchEffect(mat, batch = batch, design = design)

out_limma <- cbind(feature_meta, as.data.frame(mat_limma))
write.csv(out_limma, file.path(output_dir, "feature_table_batch_corrected_limma.csv"), row.names = FALSE)

# ---------------------------
# ComBat
# ---------------------------

combat_mat <- ComBat(dat = mat, batch = batch, mod = design, par.prior = TRUE, prior.plots = FALSE)

out_combat <- cbind(feature_meta, as.data.frame(combat_mat))
write.csv(out_combat, file.path(output_dir, "feature_table_batch_corrected_combat.csv"), row.names = FALSE)

message("Batch correction finished.")
