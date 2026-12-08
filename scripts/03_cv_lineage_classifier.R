library(tidyverse)
library(ISLR2)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

# Require >= 6 samples per lineage so outer and inner folds retain every class
lineage_counts <- table(cancer_type)
keep_lineages <- names(lineage_counts[lineage_counts >= 6])

keep_idx <- cancer_type %in% keep_lineages
X <- expr_mat[keep_idx, , drop = FALSE]
y <- factor(cancer_type[keep_idx])

col_vars <- apply(X, 2, var, na.rm = TRUE)
X <- X[, !is.na(col_vars) & col_vars > 1e-8, drop = FALSE]

n_samples <- nrow(X)
k_folds <- 5

make_stratified_folds <- function(y_vec, k) {
  f_out <- integer(length(y_vec))
  for (lvl in levels(y_vec)) {
    idx <- which(y_vec == lvl)
    f_out[idx] <- rep(seq_len(k), length.out = length(idx))[sample(length(idx))]
  }
  f_out
}

folds <- make_stratified_folds(y, k_folds)

oof_preds_lasso <- character(n_samples)
oof_preds_ridge <- character(n_samples)
oof_preds_maj   <- character(n_samples)
selected_features_list <- list()

n_inner <- 3L

for (f in seq_len(k_folds)) {
  train_idx <- which(folds != f)
  test_idx  <- which(folds == f)

  X_train <- X[train_idx, , drop = FALSE]
  y_train <- factor(as.character(y[train_idx]), levels = levels(y))
  X_test  <- X[test_idx, , drop = FALSE]

  train_means <- colMeans(X_train)
  train_sds   <- apply(X_train, 2, sd)
  train_sds[train_sds == 0 | is.na(train_sds)] <- 1

  X_train_sc <- scale(X_train, center = train_means, scale = train_sds)
  X_test_sc  <- scale(X_test, center = train_means, scale = train_sds)

  maj_class <- names(sort(table(y_train), decreasing = TRUE))[1]
  oof_preds_maj[test_idx] <- rep(maj_class, length(test_idx))

  inner_foldid <- make_stratified_folds(y_train, n_inner)

  cv_lasso <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "multinomial",
    alpha = 1,
    foldid = inner_foldid
  )

  cv_ridge <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "multinomial",
    alpha = 0,
    foldid = inner_foldid
  )

  pred_lasso <- predict(cv_lasso, newx = X_test_sc, s = "lambda.min", type = "class")[, 1]
  pred_ridge <- predict(cv_ridge, newx = X_test_sc, s = "lambda.min", type = "class")[, 1]

  oof_preds_lasso[test_idx] <- as.character(pred_lasso)
  oof_preds_ridge[test_idx] <- as.character(pred_ridge)

  beta_list <- coef(cv_lasso, s = "lambda.min")
  for (cls_name in names(beta_list)) {
    mat_coef <- as.matrix(beta_list[[cls_name]])
    if (nrow(mat_coef) > 1) {
      nz_rows <- which(abs(mat_coef[-1, 1]) > 0) + 1
      if (length(nz_rows) > 0) {
        selected_features_list[[length(selected_features_list) + 1]] <- tibble(
          fold = f,
          lineage = cls_name,
          feature = rownames(mat_coef)[nz_rows],
          coef = mat_coef[nz_rows, 1]
        )
      }
    }
  }
}

cv_summary <- tibble(
  model = c("Majority Baseline", "Ridge Multinomial (alpha = 0)", "Lasso Multinomial (alpha = 1)"),
  n_samples = n_samples,
  n_lineages = nlevels(y),
  cv_folds = k_folds,
  oof_accuracy = c(
    mean(oof_preds_maj == as.character(y)),
    mean(oof_preds_ridge == as.character(y)),
    mean(oof_preds_lasso == as.character(y))
  )
) %>%
  arrange(desc(oof_accuracy))

write_csv(cv_summary, "results/nci60_cv_model_benchmark.csv")
print(cv_summary)

feature_stability <- if (length(selected_features_list) > 0) {
  bind_rows(selected_features_list) %>%
    group_by(feature) %>%
    summarise(
      folds_selected = n_distinct(fold),
      lineages_covered = paste(sort(unique(lineage)), collapse = ", "),
      mean_abs_coef = mean(abs(coef)),
      .groups = "drop"
    ) %>%
    arrange(desc(folds_selected), desc(mean_abs_coef))
} else {
  tibble(feature = character(), folds_selected = integer(), lineages_covered = character(), mean_abs_coef = double())
}

write_csv(feature_stability, "results/nci60_lasso_feature_stability.csv")

p_bench <- ggplot(cv_summary, aes(x = reorder(model, oof_accuracy), y = oof_accuracy * 100, fill = model)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", oof_accuracy * 100)), hjust = -0.15, size = 3.8) +
  coord_flip(ylim = c(0, 105)) +
  labs(
    title = "Out-of-Fold Cross-Validation Benchmark: NCI60 Tumor Lineage",
    subtitle = sprintf("5-fold CV across %d lineages (%d cell lines); scaling & tuning fit inside folds", nlevels(y), n_samples),
    x = NULL,
    y = "Out-of-Fold Accuracy (%)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/nci60_cv_benchmark.png", plot = p_bench, width = 8.2, height = 4.8, dpi = 300)
