pipeline_scripts <- c(
  "scripts/resistance_curves.R",
  "scripts/01_nci60_expression_pca.R",
  "scripts/02_differential_expression_and_features.R",
  "scripts/03_cv_lineage_classifier.R",
  "scripts/04_pathway_and_signature_enrichment.R",
  "scripts/05_clustering_heatmap_and_coexpression.R",
  "scripts/06_multilineage_and_sensitivity.R",
  "scripts/07_sample_correlation_and_outlier_qc.R",
  "scripts/08_pca_loadings_and_variance.R",
  "scripts/09_cv_confusion_and_f1.R",
  "scripts/10_dose_response_bootstrap_ic50.R",
  "scripts/11_multi_criteria_feature_ranking.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All pipeline steps completed successfully.")
