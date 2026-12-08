library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

gene_vars <- apply(expr_mat, 2, var, na.rm = TRUE)
top40_idx <- order(gene_vars, decreasing = TRUE)[seq_len(min(40, length(gene_vars)))]
sub_expr <- expr_mat[, top40_idx, drop = FALSE]

sub_scaled <- scale(sub_expr)
sub_scaled[is.na(sub_scaled)] <- 0

sample_dist <- dist(sub_scaled, method = "euclidean")
sample_hc <- hclust(sample_dist, method = "ward.D2")
sample_order <- sample_hc$labels[sample_hc$order]

probe_cor <- cor(sub_scaled, method = "pearson", use = "pairwise.complete.obs")
probe_cor[is.na(probe_cor)] <- 0
probe_dist <- as.dist(1 - probe_cor)
probe_hc <- hclust(probe_dist, method = "complete")
probe_order <- probe_hc$labels[probe_hc$order]

heat_df <- as_tibble(sub_scaled, rownames = "cell_line") %>%
  mutate(
    cancer_type = cancer_type,
    sample_label = paste0(cell_line, " [", cancer_type, "]")
  ) %>%
  pivot_longer(
    cols = -c(cell_line, cancer_type, sample_label),
    names_to = "probe",
    values_to = "z_expr"
  )

label_lookup <- heat_df %>%
  distinct(cell_line, sample_label) %>%
  deframe()

heat_df <- heat_df %>%
  mutate(
    sample_ordered = factor(label_lookup[sample_order], levels = label_lookup[sample_order]),
    probe_ordered  = factor(probe, levels = probe_order)
  )

p_heat <- ggplot(heat_df, aes(x = probe_ordered, y = sample_ordered, fill = z_expr)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#2b5c8f",
    mid = "#f7f7f7",
    high = "#d95f02",
    midpoint = 0,
    limits = c(-3.5, 3.5),
    oob = scales::squish
  ) +
  labs(
    title = "NCI60 Top-40 Variable Probes: Hierarchical Clustering Heatmap",
    subtitle = "Row-standardized expression (z-score); Ward.D2 linkage on cell lines, correlation distance on probes",
    x = "Expression Probe (clustered by 1 - Pearson r)",
    y = "Cell Line [Lineage] (clustered by Ward.D2)",
    fill = "Z-Score"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    axis.text.y = element_text(size = 6.5),
    panel.grid = element_blank()
  )

ggsave("results/nci60_top40_clustering_heatmap.png", plot = p_heat, width = 10, height = 8, dpi = 300)

top100_idx <- order(gene_vars, decreasing = TRUE)[seq_len(min(100, length(gene_vars)))]
mat100 <- expr_mat[, top100_idx, drop = FALSE]

pearson_mat <- cor(mat100, method = "pearson", use = "pairwise.complete.obs")
spearman_mat <- cor(mat100, method = "spearman", use = "pairwise.complete.obs")

upper_idx <- which(upper.tri(pearson_mat), arr.ind = TRUE)

cor_pairs <- tibble(
  probe_a = colnames(mat100)[upper_idx[, 1]],
  probe_b = colnames(mat100)[upper_idx[, 2]],
  pearson_r = pearson_mat[upper_idx],
  spearman_rho = spearman_mat[upper_idx]
) %>%
  filter(!is.na(pearson_r), !is.na(spearman_rho)) %>%
  mutate(abs_diff = abs(pearson_r - spearman_rho)) %>%
  arrange(desc(abs(pearson_r)))

write_csv(slice_head(cor_pairs, n = 100), "results/nci60_top100_coexpression_pairs.csv")

cor_audit <- tibble(
  n_pairs = nrow(cor_pairs),
  median_pearson_r = round(median(cor_pairs$pearson_r), 4),
  median_spearman_rho = round(median(cor_pairs$spearman_rho), 4),
  n_strong_pos_pearson_gt_0.7 = sum(cor_pairs$pearson_r > 0.7),
  n_strong_neg_pearson_lt_neg0.7 = sum(cor_pairs$pearson_r < -0.7),
  median_abs_r_minus_rho = round(median(cor_pairs$abs_diff), 4),
  max_abs_r_minus_rho = round(max(cor_pairs$abs_diff), 4)
)

write_csv(cor_audit, "results/nci60_pearson_vs_spearman_audit.csv")

p_cor <- ggplot(cor_pairs, aes(x = pearson_r, y = spearman_rho)) +
  geom_point(alpha = 0.25, size = 1.1, color = "#2b5c8f") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#d95f02") +
  labs(
    title = "Co-Expression Pairwise Concordance: Pearson r vs. Spearman rho",
    subtitle = sprintf("All %d unique pairs among top 100 variable NCI60 probes (dashed y = x)", nrow(cor_pairs)),
    x = "Pearson Correlation (r)",
    y = "Spearman Rank Correlation (rho)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/nci60_pearson_vs_spearman.png", plot = p_cor, width = 7.5, height = 5.5, dpi = 300)
