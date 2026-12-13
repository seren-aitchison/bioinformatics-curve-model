# Bioinformatics & Dose-Response Modeling in R

[![Reproduce pipeline](https://github.com/seren-aitchison/bioinformatics-curve-model/actions/workflows/reproduce.yml/badge.svg)](https://github.com/seren-aitchison/bioinformatics-curve-model/actions/workflows/reproduce.yml)

End-to-end R analysis pipeline investigating **nonlinear pharmacodynamic dose-response modeling**, **bootstrap `IC50` uncertainty**, and **multi-lineage cancer transcriptomics (`NCI60`)**. Built with leakage-aware cross-validation, multiple-testing control, and multi-criteria feature prioritization to mirror reproducible computational biology workflows.

## Scientific Focus & Key Takeaways

* **Dose-Response & Potency Uncertainty:** Nonlinear Hill curves (`nls`) model potency shifts between sensitive and resistant cohorts, while non-parametric bootstrap resampling quantifies 95% confidence intervals for `IC50` and Hill slope rather than relying on point estimates alone.
* **Transcriptomic Structure & QC:** Sample-to-sample correlation audits flag low-coherence cell lines prior to downstream modeling, and standardized PCA + scree/loading analysis separates major tumor lineages across high-variance probes.
* **Differential Expression, Co-Expression & Enrichment:** Per-feature Welch tests with Benjamini-Hochberg (`BH`) FDR control identify lineage-enriched features, paired with hypergeometric over-representation analysis (`phyper`), Ward.D2 clustering heatmaps, and Pearson-vs-Spearman co-expression concordance checks.
* **Nested Lineage Classification & Prioritization:** Stratified outer and inner folds prevent `glmnet` multinomial class-collapse and leakage when benchmarking Ridge, Lasso, and majority baselines, followed by per-class F1/confusion diagnostics and composite feature ranking across FDR, effect size, variance, and PC1 loading.

## Pipeline Modules

* `scripts/run_all.R` — Sequential runner with execution timing and non-zero exit checks.
* `scripts/resistance_curves.R` — Nonlinear Hill dose-response fitting across `WF` and `MF` cohorts (`results/fitted_parameters.csv`, `results/resistance_curves.png`).
* `scripts/01_nci60_expression_pca.R` — Standardized PCA on top-500 variable `NCI60` probes (`results/nci60_cancer_type_pca_summary.csv`, `results/nci60_pca_plot.png`).
* `scripts/02_differential_expression_and_features.R` — `MELANOMA` vs. non-melanoma Welch tests with BH FDR adjustment (`results/nci60_melanoma_de_results.csv`, `results/nci60_melanoma_top20_features.csv`, `results/nci60_melanoma_volcano.png`).
* `scripts/03_cv_lineage_classifier.R` — Stratified cross-validated multinomial Ridge and Lasso vs. majority baseline (`results/nci60_cv_model_benchmark.csv`, `results/nci60_lasso_feature_stability.csv`, `results/nci60_cv_benchmark.png`).
* `scripts/04_pathway_and_signature_enrichment.R` — Hypergeometric module enrichment with BH FDR correction (`results/nci60_melanoma_set_enrichment.csv`, `results/nci60_melanoma_set_enrichment.png`).
* `scripts/05_clustering_heatmap_and_coexpression.R` — Hierarchical clustering heatmap (top-40 probes) and Pearson vs. Spearman correlation audit (top-100 probes) (`results/nci60_top40_clustering_heatmap.png`, `results/nci60_top100_coexpression_pairs.csv`, `results/nci60_pearson_vs_spearman_audit.csv`, `results/nci60_pearson_vs_spearman.png`).
* `scripts/06_multilineage_and_sensitivity.R` — PC1+PC2 variance sensitivity across top-K feature cutoffs and multi-lineage DE hit counts (`results/nci60_pca_feature_sensitivity.csv`, `results/nci60_multilineage_de_counts.csv`, `results/nci60_multilineage_hits.png`).
* `scripts/07_sample_correlation_and_outlier_qc.R` — Pairwise sample correlation QC across all 64 cell lines (`results/nci60_sample_correlation_qc.csv`, `results/nci60_sample_correlation_qc.png`).
* `scripts/08_pca_loadings_and_variance.R` — PC1-PC15 variance explained and top PC1 loadings (`results/nci60_top500_scree_variance.csv`, `results/nci60_pc1_top20_loadings.csv`, `results/nci60_top500_scree_plot.png`).
* `scripts/09_cv_confusion_and_f1.R` — Out-of-fold confusion matrix and per-class precision, recall, and F1 scores (`results/nci60_ridge_oof_confusion_matrix.csv`, `results/nci60_ridge_per_class_f1.csv`, `results/nci60_ridge_confusion_matrix.png`).
* `scripts/10_dose_response_bootstrap_ic50.R` — Bootstrap 95% confidence intervals for `IC50` and Hill slope (`results/dose_response_bootstrap_input.csv`, `results/dose_response_bootstrap_ci.csv`, `results/dose_response_bootstrap_ic50.png`).
* `scripts/11_multi_criteria_feature_ranking.R` — Composite percentile ranking across BH FDR, effect size, variance, and PC1 loading (`results/nci60_melanoma_top25_prioritized_features.csv`, `results/nci60_top15_composite_ranking.png`).

## Methodological Safeguards & Caveats

* Feature scaling and regularization tuning occur inside resampling folds rather than across the full matrix.
* Multiple hypothesis testing is controlled via Benjamini-Hochberg FDR; exploratory `NCI60` findings and simulated dose-response benchmarks are intended as reproducible analytical workflows rather than wet-lab claims.

## Reproducibility

    Rscript scripts/run_all.R

## Tests

`tests/testthat/` checks the claims in this README against the regenerated `results/`: models beat their baselines, error-rate and uncertainty summaries are valid, and summary tables agree with the detailed tables they come from. CI runs these tests after every full pipeline run.

    Rscript tests/run_tests.R

## Licence

Code is released under the [MIT Licence](LICENSE). To cite this repository, use [`CITATION.cff`](CITATION.cff).

Third-party datasets used or bundled by this project (for example R package datasets such as survival::lung or ISLR2::NCI60) remain under their original licences and are not covered by this licence.
