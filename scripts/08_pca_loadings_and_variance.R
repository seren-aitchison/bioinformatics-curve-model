library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
gene_vars <- apply(expr_mat, 2, var, na.rm = TRUE)
top500_idx <- order(gene_vars, decreasing = TRUE)[seq_len(min(500, length(gene_vars)))]
sub_mat <- expr_mat[, top500_idx, drop = FALSE]

pca_fit <- prcomp(sub_mat, center = TRUE, scale. = TRUE)
n_pcs <- min(15, ncol(pca_fit$x))

var_tbl <- tibble(
  pc = paste0("PC", seq_len(n_pcs)),
  pc_index = seq_len(n_pcs),
  prop_variance = (pca_fit$sdev[seq_len(n_pcs)]^2) / sum(pca_fit$sdev^2),
  cum_variance = cumsum((pca_fit$sdev[seq_len(n_pcs)]^2) / sum(pca_fit$sdev^2))
) %>%
  mutate(
    prop_variance_pct = round(prop_variance * 100, 2),
    cum_variance_pct = round(cum_variance * 100, 2)
  )

write_csv(var_tbl, "results/nci60_top500_scree_variance.csv")

top_loadings_pc1 <- tibble(
  feature = rownames(pca_fit$rotation),
  pc1_loading = pca_fit$rotation[, 1],
  abs_loading = abs(pca_fit$rotation[, 1])
) %>%
  arrange(desc(abs_loading)) %>%
  slice_head(n = 20)

write_csv(top_loadings_pc1, "results/nci60_pc1_top20_loadings.csv")

p_scree <- ggplot(var_tbl, aes(x = pc_index)) +
  geom_col(aes(y = prop_variance_pct), fill = "#2b5c8f", width = 0.6) +
  geom_line(aes(y = cum_variance_pct), color = "#d95f02", linewidth = 1.0) +
  geom_point(aes(y = cum_variance_pct), color = "#d95f02", size = 2.2) +
  scale_x_continuous(breaks = seq_len(n_pcs), labels = var_tbl$pc) +
  labs(
    title = "NCI60 Top-500 PCA Scree & Cumulative Variance (PC1-PC15)",
    subtitle = "Bars = individual PC variance (%); line = cumulative variance explained (%)",
    x = "Principal Component",
    y = "Variance Explained (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("results/nci60_top500_scree_plot.png", plot = p_scree, width = 8.2, height = 5.0, dpi = 300)
