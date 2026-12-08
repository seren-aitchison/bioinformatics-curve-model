library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

sample_cor <- cor(t(expr_mat), method = "pearson", use = "pairwise.complete.obs")
sample_names <- rownames(expr_mat)

qc_samples <- map_dfr(seq_along(sample_names), function(i) {
  s_name <- sample_names[i]
  s_type <- cancer_type[i]

  other_corrs <- sample_cor[i, -i]
  same_lineage_idx <- which(cancer_type == s_type & seq_along(sample_names) != i)

  mean_peer_cor <- if (length(same_lineage_idx) > 0) {
    mean(sample_cor[i, same_lineage_idx], na.rm = TRUE)
  } else {
    NA_real_
  }

  tibble(
    cell_line = s_name,
    cancer_type = s_type,
    mean_cor_all_others = round(mean(other_corrs, na.rm = TRUE), 4),
    median_cor_all_others = round(median(other_corrs, na.rm = TRUE), 4),
    mean_cor_same_lineage = round(mean_peer_cor, 4)
  )
})

cor_threshold <- quantile(qc_samples$mean_cor_all_others, probs = 0.10, na.rm = TRUE)

qc_samples <- qc_samples %>%
  mutate(
    outlier_flag = if_else(mean_cor_all_others <= cor_threshold, "Bottom 10% Correlation", "Typical"),
    sample_label = paste0(cell_line, " (", cancer_type, ")")
  ) %>%
  arrange(mean_cor_all_others)

write_csv(qc_samples, "results/nci60_sample_correlation_qc.csv")

p_qc_cor <- ggplot(qc_samples, aes(x = reorder(sample_label, mean_cor_all_others), y = mean_cor_all_others, color = outlier_flag)) +
  geom_point(size = 2.4) +
  geom_hline(yintercept = cor_threshold, linetype = "dashed", color = "#d95f02") +
  coord_flip() +
  scale_color_manual(values = c("Bottom 10% Correlation" = "#d95f02", "Typical" = "#2b5c8f")) +
  labs(
    title = "NCI60 Sample-to-Sample Mean Expression Correlation QC",
    subtitle = sprintf("Pearson r across all expression features; dashed line = 10th percentile (r = %.3f)", cor_threshold),
    x = "Cell Line (Lineage)",
    y = "Mean Correlation With Other Cell Lines (r)",
    color = "QC Flag"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    axis.text.y = element_text(size = 6.5),
    legend.position = "bottom"
  )

ggsave("results/nci60_sample_correlation_qc.png", plot = p_qc_cor, width = 8.5, height = 8.5, dpi = 300)
