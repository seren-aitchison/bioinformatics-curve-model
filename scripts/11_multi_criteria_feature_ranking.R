library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs
is_target <- cancer_type == "MELANOMA"
feat_names <- colnames(expr_mat)

# Compute per-feature variance, melanoma effect size/FDR, and PC1 loading magnitude
gene_var <- apply(expr_mat, 2, var, na.rm = TRUE)

top500_idx <- order(gene_var, decreasing = TRUE)[seq_len(min(500, length(gene_var)))]
pca_fit <- prcomp(expr_mat[, top500_idx, drop = FALSE], center = TRUE, scale. = TRUE)
pc1_load_vec <- setNames(rep(0, length(feat_names)), feat_names)
pc1_load_vec[rownames(pca_fit$rotation)] <- abs(pca_fit$rotation[, 1])

de_rank_tbl <- map_dfr(seq_along(feat_names), function(j) {
  vals <- expr_mat[, j]
  g1 <- vals[is_target & !is.na(vals)]
  g0 <- vals[!is_target & !is.na(vals)]
  if (length(g1) < 2 || length(g0) < 2) {
    return(tibble(
      feature = feat_names[j],
      mean_diff = NA_real_,
      p_value = NA_real_
    ))
  }
  tt <- t.test(g1, g0, var.equal = FALSE)
  tibble(
    feature = feat_names[j],
    mean_diff = mean(g1) - mean(g0),
    p_value = tt$p.value
  )
}) %>%
  filter(!is.na(p_value)) %>%
  mutate(
    fdr = p.adjust(p_value, method = "BH"),
    variance = gene_var[feature],
    abs_pc1_loading = pc1_load_vec[feature],
    abs_mean_diff = abs(mean_diff),
    # Percentile ranks (0 to 1, higher = stronger signal)
    pct_rank_effect = percent_rank(abs_mean_diff),
    pct_rank_fdr    = percent_rank(-log10(pmax(fdr, 1e-300))),
    pct_rank_var    = percent_rank(variance),
    pct_rank_pc1    = percent_rank(abs_pc1_loading),
    composite_score = round(0.35 * pct_rank_fdr + 0.30 * pct_rank_effect + 0.20 * pct_rank_var + 0.15 * pct_rank_pc1, 4)
  ) %>%
  arrange(desc(composite_score))

top25_candidates <- de_rank_tbl %>%
  slice_head(n = 25) %>%
  mutate(
    rank = row_number(),
    mean_diff = round(mean_diff, 3),
    fdr = signif(fdr, 3),
    variance = round(variance, 3),
    abs_pc1_loading = round(abs_pc1_loading, 4)
  ) %>%
  select(rank, feature, composite_score, mean_diff, fdr, variance, abs_pc1_loading)

write_csv(top25_candidates, "results/nci60_melanoma_top25_prioritized_features.csv")
print(head(top25_candidates, 10))

p_rank <- ggplot(head(top25_candidates, 15), aes(x = reorder(feature, composite_score), y = composite_score)) +
  geom_col(fill = "#2b5c8f", width = 0.62) +
  geom_text(aes(label = sprintf("%.3f", composite_score)), hjust = -0.12, size = 3.3) +
  coord_flip(ylim = c(0, 1.12)) +
  labs(
    title = "Top 15 Prioritized MELANOMA Candidate Features",
    subtitle = "Weighted percentile rank across BH FDR, |mean diff|, expression variance, and |PC1 loading|",
    x = "Feature ID",
    y = "Composite Priority Score (0-1)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/nci60_top15_composite_ranking.png", plot = p_rank, width = 8.2, height = 5.0, dpi = 300)
