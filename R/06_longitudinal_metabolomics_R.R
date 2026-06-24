# ============================================================
# Longitudinal metabolomics analysis in R
# Mixed-effects model per feature
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(lmerTest)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
output_dir <- "results/R_longitudinal_metabolomics"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
subject_col <- "subject_id"
time_col <- "time"
group_col <- "group"

create_dir(output_dir)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
mat <- dat$mat
metadata <- dat$metadata

required <- c(subject_col, time_col, group_col)
missing <- setdiff(required, colnames(metadata))
if (length(missing) > 0) {
  stop("Missing metadata columns: ", paste(missing, collapse = ", "))
}

results <- list()

for (fid in rownames(mat)) {
  df <- metadata
  df$intensity <- as.numeric(mat[fid, ])

  fit <- tryCatch({
    lmer(
      as.formula(paste0("intensity ~ ", time_col, " * ", group_col, " + (1|", subject_col, ")")),
      data = df,
      REML = FALSE
    )
  }, error = function(e) NULL)

  if (!is.null(fit)) {
    coef_df <- summary(fit)$coefficients %>%
      as.data.frame() %>%
      rownames_to_column("term")

    coef_df$feature_id <- fid
    results[[fid]] <- coef_df
  }
}

out <- bind_rows(results) %>%
  rename(p_value = `Pr(>|t|)`) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr)

write.csv(out, file.path(output_dir, "longitudinal_mixed_model_results.csv"), row.names = FALSE)

message("R longitudinal metabolomics analysis finished.")
