library(tidyverse)
library(ISLR2)

setwd("~/Desktop/bioinformatics-curve-model")
dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

target_group <- "MELANOMA"
is_target <- cancer_type == target_group

de_results <- map_dfr(seq_len(ncol(expr_mat)), function(j) {
  probe_id <- colnames(expr_mat)[j]
  vals <- expr_mat[, j]

  grp_target <- vals[is_target & !is.na(vals)]
  grp_other  <- vals[!is_target & !is.na(vals)]

  if (length(grp_target) < 2 || length(grp_other) < 2) {
    return(tibble(
      feature = probe_id,
      mean_target = NA_real_,
      mean_other = NA_real_,
      mean_diff = NA_real_,
      t_stat = NA_real_,
      p_value = NA_real_
    ))
  }

  tt <- t.test(grp_target, grp_other, var.equal = FALSE)

  tibble(
    feature = probe_id,
    mean_target = mean(grp_target),
    mean_other = mean(grp_other),
    mean_diff = mean(grp_target) - mean(grp_other),
    t_stat = unname(tt$statistic),
    p_value = tt$p.value
  )
}) %>%
  filter(!is.na(p_value)) %>%
  mutate(
    fdr = p.adjust(p_value, method = "BH"),
    neg_log10_fdr = -log10(pmax(fdr, .Machine$double.xmin)),
    regulation = case_when(
      fdr < 0.05 & mean_diff >= 1.0  ~ "Up in MELANOMA",
      fdr < 0.05 & mean_diff <= -1.0 ~ "Down in MELANOMA",
      TRUE                           ~ "Not Significant"
    )
  ) %>%
  arrange(fdr, desc(abs(mean_diff)))

write_csv(de_results, "results/nci60_melanoma_de_results.csv")

top_features <- de_results %>%
  slice_head(n = 20)

write_csv(top_features, "results/nci60_melanoma_top20_features.csv")

label_df <- de_results %>%
  filter(fdr < 0.05 & abs(mean_diff) >= 1.0) %>%
  slice_head(n = 10)

p_volcano <- ggplot(de_results, aes(x = mean_diff, y = neg_log10_fdr, color = regulation)) +
  geom_point(alpha = 0.65, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_text(
    data = label_df,
    aes(label = feature),
    size = 2.8,
    vjust = -0.6,
    show.legend = FALSE,
    check_overlap = TRUE
  ) +
  scale_color_manual(
    values = c(
      "Up in MELANOMA" = "#d95f02",
      "Down in MELANOMA" = "#2b5c8f",
      "Not Significant" = "grey75"
    )
  ) +
  labs(
    title = "Differential Expression: MELANOMA vs. Other NCI60 Cell Lines",
    subtitle = "Welch's t-test with Benjamini-Hochberg FDR adjustment (dashed lines: |Δ mean| = 1, FDR = 0.05)",
    x = "Mean Expression Difference (MELANOMA − Other)",
    y = expression(-log[10](FDR)),
    color = "Status"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("results/nci60_melanoma_volcano.png", plot = p_volcano, width = 8.5, height = 5.5, dpi = 300)
