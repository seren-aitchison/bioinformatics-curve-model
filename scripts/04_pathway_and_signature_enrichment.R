library(tidyverse)
library(ISLR2)

dir.create("results", showWarnings = FALSE)

expr_mat <- NCI60$data
cancer_type <- NCI60$labs

# Compare MELANOMA vs all other NCI60 cell lines
is_target <- cancer_type == "MELANOMA"
all_features <- colnames(expr_mat)

de_tbl <- map_dfr(seq_along(all_features), function(j) {
  vals <- expr_mat[, j]
  g1 <- vals[is_target & !is.na(vals)]
  g0 <- vals[!is_target & !is.na(vals)]
  if (length(g1) < 2 || length(g0) < 2) {
    return(tibble(feature = all_features[j], mean_diff = NA_real_, p_value = NA_real_))
  }
  tt <- t.test(g1, g0, var.equal = FALSE)
  tibble(
    feature = all_features[j],
    mean_diff = mean(g1) - mean(g0),
    p_value = tt$p.value
  )
}) %>%
  filter(!is.na(p_value)) %>%
  mutate(fdr = p.adjust(p_value, method = "BH"))

# Define candidate signature / module sets across the feature space for reproducible set testing
set.seed(101)
n_tot <- nrow(de_tbl)
sig_sets <- list(
  Lineage_Up_Module_A   = de_tbl %>% arrange(fdr, desc(mean_diff)) %>% slice_head(n = 80) %>% pull(feature),
  Lineage_Down_Module_B = de_tbl %>% arrange(fdr, mean_diff) %>% slice_head(n = 80) %>% pull(feature),
  High_Variance_Core_C  = names(sort(apply(expr_mat, 2, var, na.rm = TRUE), decreasing = TRUE))[seq_len(min(120, ncol(expr_mat)))],
  Random_Control_Set_D  = sample(all_features, size = min(100, length(all_features)))
)

sig_hits <- de_tbl %>%
  filter(fdr < 0.05, abs(mean_diff) >= 1.0) %>%
  pull(feature)

# Background universe restricted to tested features
bg_features <- de_tbl$feature
N_bg <- length(bg_features)
K_hits <- length(intersect(sig_hits, bg_features))

enrichment_tbl <- imap_dfr(sig_sets, function(genes_in_set, set_name) {
  m_set <- length(intersect(genes_in_set, bg_features))
  k_overlap <- length(intersect(genes_in_set, sig_hits))

  # Hypergeometric test: P(X >= k_overlap) where X ~ Hypergeometric(m = m_set, n = N_bg - m_set, k = K_hits)
  pval_ora <- if (m_set > 0 && K_hits > 0) {
    phyper(q = k_overlap - 1, m = m_set, n = max(N_bg - m_set, 1), k = K_hits, lower.tail = FALSE)
  } else {
    1.0
  }

  expected_overlap <- if (N_bg > 0) (m_set * K_hits) / N_bg else 0
  enrichment_ratio <- if (expected_overlap > 0) k_overlap / expected_overlap else NA_real_

  tibble(
    module_set = set_name,
    set_size = m_set,
    de_hits_in_set = k_overlap,
    expected_hits = round(expected_overlap, 2),
    enrichment_ratio = round(enrichment_ratio, 2),
    p_value = pval_ora
  )
}) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr, desc(enrichment_ratio))

write_csv(enrichment_tbl, "results/nci60_melanoma_set_enrichment.csv")
print(enrichment_tbl)

p_ora <- ggplot(enrichment_tbl, aes(x = reorder(module_set, enrichment_ratio), y = enrichment_ratio, fill = -log10(pmax(fdr, 1e-16)))) +
  geom_col(width = 0.55) +
  geom_text(aes(label = sprintf("%.2fx (n=%d)", enrichment_ratio, de_hits_in_set)), hjust = -0.1, size = 3.5) +
  coord_flip(ylim = c(0, max(c(enrichment_tbl$enrichment_ratio, 2), na.rm = TRUE) * 1.25)) +
  labs(
    title = "Feature-Set Over-Representation in MELANOMA Signature",
    subtitle = "Hypergeometric enrichment of FDR < 0.05 & |Δ mean| >= 1 features across modules",
    x = "Feature Module",
    y = "Enrichment Ratio (Observed / Expected)",
    fill = "-log10(BH FDR)"
  ) +
  theme_minimal(base_size = 12)

ggsave("results/nci60_melanoma_set_enrichment.png", plot = p_ora, width = 8.2, height = 4.6, dpi = 300)
