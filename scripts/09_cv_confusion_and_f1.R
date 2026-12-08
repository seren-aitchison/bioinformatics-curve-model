library(tidyverse)
library(ISLR2)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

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
oof_pred <- character(n_samples)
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

  inner_foldid <- make_stratified_folds(y_train, n_inner)
  cv_ridge <- cv.glmnet(
    x = X_train_sc,
    y = y_train,
    family = "multinomial",
    alpha = 0,
    foldid = inner_foldid
  )

  oof_pred[test_idx] <- as.character(
    predict(cv_ridge, newx = X_test_sc, s = "lambda.min", type = "class")[, 1]
  )
}

truth_chr <- as.character(y)
classes <- sort(unique(truth_chr))

conf_df <- expand_grid(actual_lineage = classes, predicted_lineage = classes) %>%
  rowwise() %>%
  mutate(
    count = sum(truth_chr == actual_lineage & oof_pred == predicted_lineage)
  ) %>%
  ungroup()

write_csv(conf_df, "results/nci60_ridge_oof_confusion_matrix.csv")

per_class_metrics <- map_dfr(classes, function(cls) {
  tp <- sum(truth_chr == cls & oof_pred == cls)
  fp <- sum(truth_chr != cls & oof_pred == cls)
  fn <- sum(truth_chr == cls & oof_pred != cls)
  support <- sum(truth_chr == cls)

  precision <- if ((tp + fp) > 0) tp / (tp + fp) else 0
  recall    <- if ((tp + fn) > 0) tp / (tp + fn) else 0
  f1_score  <- if ((precision + recall) > 0) 2 * precision * recall / (precision + recall) else 0

  tibble(
    lineage = cls,
    support = support,
    tp = tp,
    fp = fp,
    fn = fn,
    precision = round(precision, 3),
    recall = round(recall, 3),
    f1_score = round(f1_score, 3)
  )
}) %>%
  arrange(desc(f1_score), desc(support))

write_csv(per_class_metrics, "results/nci60_ridge_per_class_f1.csv")
print(per_class_metrics)

p_conf <- ggplot(conf_df, aes(x = predicted_lineage, y = actual_lineage, fill = count)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = count), size = 3.8, fontface = "bold", color = "black") +
  scale_fill_gradient(low = "#eef4fa", high = "#2b5c8f") +
  labs(
    title = "Out-of-Fold Confusion Matrix: Ridge Multinomial (5-Fold CV)",
    subtitle = sprintf("n = %d NCI60 cell lines across %d tumor lineages", n_samples, length(classes)),
    x = "Predicted Lineage",
    y = "True Lineage",
    fill = "Count"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank()
  )

ggsave("results/nci60_ridge_confusion_matrix.png", plot = p_conf, width = 8.0, height = 6.2, dpi = 300)
