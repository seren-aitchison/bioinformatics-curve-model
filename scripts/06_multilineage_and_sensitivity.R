library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

# 1. Sensitivity check: variance captured by PC1 + PC2 across top-K variable feature sets
k_values <- c(100L, 500L, 1000L, ncol(expr_mat))
gene_vars <- apply(expr_mat, 2, var, na.rm = TRUE)
ordered_cols <- order(gene_vars, decreasing = TRUE)

pca_sensitivity <- map_dfr(k_values, function(k_use) {
  k_actual <- min(k_use, length(ordered_cols))
  sub_mat <- expr_mat[, ordered_cols[seq_len(k_actual)], drop = FALSE]
  pca_fit <- prcomp(sub_mat, center = TRUE, scale. = TRUE)
  var_pct <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2) * 100

  tibble(
    n_features = k_actual,
    pc1_var_pct = round(var_pct[1], 2),
    pc2_var_pct = round(var_pct[2], 2),
    cum_pc1_pc2_pct = round(var_pct[1] + var_pct[2], 2)
  )
})

write_csv(pca_sensitivity, "results/nci60_pca_feature_sensitivity.csv")
print(pca_sensitivity)

# 2. Multi-lineage differential summary across major lineages (n >= 6)
major_lineages <- c("MELANOMA", "LEUKEMIA", "COLON", "RENAL", "BREAST", "OVARIAN")

multilineage_hits <- map_dfr(major_lineages, function(lin) {
  is_lin <- cancer_type == lin
  map_dfr(seq_len(ncol(expr_mat)), function(j) {
    vals <- expr_mat[, j]
    g1 <- vals[is_lin & !is.na(vals)]
    g0 <- vals[!is_lin & !is.na(vals)]
    if (length(g1) < 2 || length(g0) < 2) {
      return(tibble(lineage = lin, feature = colnames(expr_mat)[j], mean_diff = NA_real_, p_value = NA_real_))
    }
    tt <- t.test(g1, g0, var.equal = FALSE)
    tibble(
      lineage = lin,
      feature = colnames(expr_mat)[j],
      mean_diff = mean(g1) - mean(g0),
      p_value = tt$p.value
    )
  }) %>%
    filter(!is.na(p_value)) %>%
    mutate(fdr = p.adjust(p_value, method = "BH")) %>%
    summarise(
      lineage = lin,
      n_tested = n(),
      n_fdr_lt_0.05 = sum(fdr < 0.05),
      n_fdr_lt_0.05_and_abs_diff_ge_1 = sum(fdr < 0.05 & abs(mean_diff) >= 1.0),
      max_abs_mean_diff = round(max(abs(mean_diff), na.rm = TRUE), 2),
      .groups = "drop"
    )
}) %>%
  arrange(desc(n_fdr_lt_0.05_and_abs_diff_ge_1))

write_csv(multilineage_hits, "results/nci60_multilineage_de_counts.csv")
print(multilineage_hits)

p_multi <- ggplot(multilineage_hits, aes(x = reorder(lineage, n_fdr_lt_0.05_and_abs_diff_ge_1), y = n_fdr_lt_0.05_and_abs_diff_ge_1, fill = lineage)) +
  geom_col(width = 0.58, show.legend = FALSE) +
  geom_text(aes(label = n_fdr_lt_0.05_and_abs_diff_ge_1), hjust = -0.2, size = 3.6) +
  coord_flip(ylim = c(0, max(multilineage_hits$n_fdr_lt_0.05_and_abs_diff_ge_1) * 1.2 + 5)) +
  labs(
    title = "Significant Lineage-Associated Features Across Major NCI60 Lineages",
    subtitle = "Features meeting BH FDR < 0.05 and |mean difference| >= 1.0 (one-vs-rest Welch t-test)",
    x = "Tumor Lineage",
    y = "Number of Significant Features"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/nci60_multilineage_hits.png", plot = p_multi, width = 8, height = 4.8, dpi = 300)
