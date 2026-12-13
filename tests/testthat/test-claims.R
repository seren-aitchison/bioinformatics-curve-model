test_that("NCI-60 lineage classifiers beat the majority baseline", {
  d <- read_result("nci60_cv_model_benchmark.csv")
  base <- row_where(d, "model", "Majority")
  models <- d[!grepl("Majority", d$model), ]
  expect_true(all(models$oof_accuracy > base$oof_accuracy))
})

test_that("per-class F1 is the harmonic mean of precision and recall", {
  d <- read_result("nci60_ridge_per_class_f1.csv")
  pr <- d$precision
  rc <- d$recall
  f1 <- ifelse(pr + rc > 0, 2 * pr * rc / (pr + rc), 0)
  expect_lte(max(abs(f1 - d$f1_score)), 0.002)
})

test_that("confusion matrix agrees with per-class table and reported accuracy", {
  cm <- read_result("nci60_ridge_oof_confusion_matrix.csv")
  f1 <- read_result("nci60_ridge_per_class_f1.csv")
  ridge <- row_where(read_result("nci60_cv_model_benchmark.csv"), "model", "Ridge")
  expect_equal(sum(cm$count), ridge$n_samples)
  expect_equal(sum(f1$support), ridge$n_samples)
  diag_cm <- cm[cm$actual_lineage == cm$predicted_lineage, ]
  expect_equal(sum(diag_cm$count) / sum(cm$count), ridge$oof_accuracy, tolerance = 1e-6)
  tp <- stats::setNames(diag_cm$count, diag_cm$actual_lineage)
  expect_equal(unname(tp[f1$lineage]), f1$tp)
})

test_that("bootstrap IC50 intervals are ordered and resolve the resistance shift", {
  d <- read_result("dose_response_bootstrap_ci.csv")
  expect_true(all(d$ic50_ci95_low <= d$ic50_median & d$ic50_median <= d$ic50_ci95_high))
  expect_true(all(d$hill_ci95_low <= d$hill_median & d$hill_median <= d$hill_ci95_high))
  expect_gt(row_where(d, "cohort", "Resistant")$ic50_ci95_low,
            row_where(d, "cohort", "Wild-Type")$ic50_ci95_high)
})

test_that("Hill fits recover the simulated ordering: resistant IC50 above wild-type", {
  d <- read_result("fitted_parameters.csv")
  ic50 <- d[d$term == "ic50", ]
  expect_gt(ic50$estimate[grepl("Resistant", ic50$strain)],
            ic50$estimate[grepl("Wild-Type", ic50$strain)])
})

test_that("differential-expression FDR is exactly Benjamini-Hochberg", {
  d <- read_result("nci60_melanoma_de_results.csv")
  expect_unit_interval(d$p_value)
  expect_true(all(d$fdr >= d$p_value - 1e-12))
  expect_equal(d$fdr, stats::p.adjust(d$p_value, method = "BH"), tolerance = 1e-6)
})

test_that("random control gene set is not enriched (negative control)", {
  d <- read_result("nci60_melanoma_set_enrichment.csv")
  expect_gt(row_where(d, "module_set", "Random_Control")$fdr, 0.05)
})
