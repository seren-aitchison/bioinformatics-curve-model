# Bioinformatics & Dose-Response Modeling in R

Reproducible R pipeline spanning nonlinear dose-response curve modeling, bootstrap `IC50` uncertainty, `NCI60` transcriptomic PCA and scree/loading audits, sample correlation QC, FDR-controlled differential expression, hypergeometric module enrichment, hierarchical clustering and Pearson-vs-Spearman co-expression checks, leakage-aware cross-validated lineage classification with confusion/F1 diagnostics, and multi-criteria candidate feature ranking.

## Pipeline Modules

* `scripts/run_all.R` — Runs all numbered and dose-response scripts sequentially with timing and error checks.
* `scripts/resistance_curves.R` — Fits nonlinear Hill dose-response curves (`nls`) across Wild-Type (`WF`) and Resistant Mutant (`MF`) cohorts (`results/fitted_parameters.csv`, `results/resistance_curves.png`).
* `scripts/01_nci60_expression_pca.R` — Runs standardized PCA (`prcomp`) on top-500 variable `NCI60` probes (`results/nci60_cancer_type_pca_summary.csv`, `results/nci60_pca_plot.png`).
* `scripts/02_differential_expression_and_features.R` — Performs Welch's t-tests (`MELANOMA` vs. other lineages) with Benjamini-Hochberg FDR adjustment (`results/nci60_melanoma_de_results.csv`, `results/nci60_melanoma_top20_features.csv`, `results/nci60_melanoma_volcano.png`).
* `scripts/03_cv_lineage_classifier.R` — Evaluates multinomial Ridge and Lasso (`glmnet`) against a majority baseline across lineages with >= 6 samples using stratified nested folds (`results/nci60_cv_model_benchmark.csv`, `results/nci60_lasso_feature_stability.csv`, `results/nci60_cv_benchmark.png`).
* `scripts/04_pathway_and_signature_enrichment.R` — Computes hypergeometric over-representation (`phyper`) with BH FDR correction across candidate feature sets (`results/nci60_melanoma_set_enrichment.csv`, `results/nci60_melanoma_set_enrichment.png`).
* `scripts/05_clustering_heatmap_and_coexpression.R` — Builds a Ward.D2 / correlation-distance heatmap of top-40 variable probes and compares Pearson vs. Spearman correlations across top-100 probes (`results/nci60_top40_clustering_heatmap.png`, `results/nci60_top100_coexpression_pairs.csv`, `results/nci60_pearson_vs_spearman_audit.csv`, `results/nci60_pearson_vs_spearman.png`).
* `scripts/06_multilineage_and_sensitivity.R` — Audits PC1+PC2 variance across top-K feature counts and counts significant features across major lineages (`results/nci60_pca_feature_sensitivity.csv`, `results/nci60_multilineage_de_counts.csv`, `results/nci60_multilineage_hits.png`).
* `scripts/07_sample_correlation_and_outlier_qc.R` — Evaluates sample-to-sample correlation across all 64 cell lines to flag low-coherence samples (`results/nci60_sample_correlation_qc.csv`, `results/nci60_sample_correlation_qc.png`).
* `scripts/08_pca_loadings_and_variance.R` — Exports PC1-PC15 variance explained and top PC1 feature loadings (`results/nci60_top500_scree_variance.csv`, `results/nci60_pc1_top20_loadings.csv`, `results/nci60_top500_scree_plot.png`).
* `scripts/09_cv_confusion_and_f1.R` — Computes out-of-fold confusion counts and per-class precision, recall, and F1 scores (`results/nci60_ridge_oof_confusion_matrix.csv`, `results/nci60_ridge_per_class_f1.csv`, `results/nci60_ridge_confusion_matrix.png`).
* `scripts/10_dose_response_bootstrap_ic50.R` — Estimates 95% bootstrap confidence intervals for `IC50` and Hill slope across sensitive and resistant cohorts (`results/dose_response_bootstrap_input.csv`, `results/dose_response_bootstrap_ci.csv`, `results/dose_response_bootstrap_ic50.png`).
* `scripts/11_multi_criteria_feature_ranking.R` — Ranks `MELANOMA` candidate features via a composite percentile score combining BH FDR, effect size, variance, and PC1 loading magnitude (`results/nci60_melanoma_top25_prioritized_features.csv`, `results/nci60_top15_composite_ranking.png`).

## Notes & Limitations

* Preprocessing steps (scaling, imputation, and penalty tuning) are isolated inside cross-validation resamples to prevent leakage; multiple testing uses Benjamini-Hochberg FDR.
* `NCI60` microarray features are analyzed directly without external cohort validation or wet-lab follow-up; simulated dose-response/biomarker modules illustrate statistical methodology cleanly and reproducibly.

## Run Locally

    Rscript scripts/run_all.R
