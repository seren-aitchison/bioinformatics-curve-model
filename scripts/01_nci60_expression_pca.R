library(tidyverse)
library(ISLR2)

setwd("~/Desktop/bioinformatics-curve-model")
dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

gene_vars <- apply(expr_mat, 2, var, na.rm = TRUE)
top_idx <- order(gene_vars, decreasing = TRUE)[seq_len(min(500, length(gene_vars)))]
expr_top <- expr_mat[, top_idx, drop = FALSE]

pca_res <- prcomp(expr_top, center = TRUE, scale. = TRUE)
var_explained <- (pca_res$sdev^2) / sum(pca_res$sdev^2) * 100

pca_df <- tibble(
  cell_line = rownames(expr_top),
  cancer_type = cancer_type,
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2]
)

type_summary <- pca_df %>%
  group_by(cancer_type) %>%
  summarise(
    n_cell_lines = n(),
    mean_PC1 = mean(PC1),
    sd_PC1 = sd(PC1),
    mean_PC2 = mean(PC2),
    sd_PC2 = sd(PC2),
    .groups = "drop"
  ) %>%
  arrange(desc(n_cell_lines), cancer_type)

write_csv(type_summary, "results/nci60_cancer_type_pca_summary.csv")

common_types <- type_summary %>%
  filter(n_cell_lines >= 3) %>%
  pull(cancer_type)

pca_plot_df <- pca_df %>%
  mutate(
    group_label = if_else(cancer_type %in% common_types, cancer_type, "Other (<3 lines)")
  )

p <- ggplot(pca_plot_df, aes(x = PC1, y = PC2, color = group_label)) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "NCI60 Cancer Cell Line Gene Expression PCA",
    subtitle = sprintf(
      "Top 500 variable features (PC1: %.1f%% variance, PC2: %.1f%% variance)",
      var_explained[1], var_explained[2]
    ),
    x = sprintf("PC1 (%.1f%%)", var_explained[1]),
    y = sprintf("PC2 (%.1f%%)", var_explained[2]),
    color = "Tumor Lineage"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "right")

ggsave("results/nci60_pca_plot.png", plot = p, width = 8.5, height = 5.5, dpi = 300)
