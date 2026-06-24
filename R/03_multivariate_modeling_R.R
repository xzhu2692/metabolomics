# ============================================================
# Multivariate metabolomics modeling in R
# Methods:
# - PCA
# - PLS-DA using mixOmics
# - Random forest
# - ROC evaluation
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(mixOmics)
  library(randomForest)
  library(caret)
  library(pROC)
})

source("R/utils_metabolomics_R.R")

# ---------------------------
# User parameters
# ---------------------------

feature_csv <- "results/04_preprocessed_feature_table.csv"
metadata_csv <- "data/metadata/sample_metadata.csv"
output_dir <- "results/R_multivariate_modeling"

feature_id_col <- "feature_id"
sample_id_col <- "sample_id"
group_col <- "group"
case_group <- "Case"
control_group <- "Control"

create_dir(output_dir)
set.seed(42)

dat <- read_metabolomics_matrix(feature_csv, metadata_csv, feature_id_col, sample_id_col)
mat <- dat$mat
metadata <- dat$metadata

keep <- metadata[[group_col]] %in% c(case_group, control_group)
X <- t(mat[, keep, drop = FALSE])
metadata <- metadata[keep, , drop = FALSE]
Y <- factor(metadata[[group_col]], levels = c(control_group, case_group))

# ---------------------------
# PLS-DA
# ---------------------------

plsda_model <- plsda(X, Y, ncomp = 2)
scores <- as.data.frame(plsda_model$variates$X)
scores$group <- Y
scores[[sample_id_col]] <- rownames(scores)

p_pls <- ggplot(scores, aes(x = comp1, y = comp2, color = group)) +
  geom_point(size = 3, alpha = 0.85) +
  theme_classic() +
  labs(title = "PLS-DA score plot", x = "Component 1", y = "Component 2")

save_plot(p_pls, file.path(output_dir, "plsda_score_plot.png"), width = 7, height = 6)

vip <- vip(plsda_model)
vip_df <- data.frame(
  feature_id = rownames(vip),
  VIP_comp1 = vip[, 1],
  VIP_comp2 = vip[, 2]
) %>%
  arrange(desc(VIP_comp1))

write.csv(vip_df, file.path(output_dir, "plsda_vip_scores.csv"), row.names = FALSE)

# ---------------------------
# Random forest
# ---------------------------

train_index <- createDataPartition(Y, p = 0.8, list = FALSE)
X_train <- X[train_index, , drop = FALSE]
X_test <- X[-train_index, , drop = FALSE]
Y_train <- Y[train_index]
Y_test <- Y[-train_index]

rf_train <- data.frame(group = Y_train, X_train)
rf_model <- randomForest(group ~ ., data = rf_train, ntree = 500, importance = TRUE)

rf_prob <- predict(rf_model, newdata = data.frame(X_test), type = "prob")[, case_group]
roc_obj <- roc(Y_test, rf_prob, levels = c(control_group, case_group))
auc_value <- as.numeric(auc(roc_obj))

png(file.path(output_dir, "random_forest_roc.png"), width = 700, height = 700)
plot(roc_obj, main = paste0("Random forest ROC, AUC = ", round(auc_value, 3)))
dev.off()

importance_df <- importance(rf_model) %>%
  as.data.frame() %>%
  rownames_to_column("feature_id") %>%
  arrange(desc(MeanDecreaseGini))

write.csv(importance_df, file.path(output_dir, "random_forest_importance.csv"), row.names = FALSE)

saveRDS(plsda_model, file.path(output_dir, "plsda_model.rds"))
saveRDS(rf_model, file.path(output_dir, "random_forest_model.rds"))

message("R multivariate modeling finished.")
