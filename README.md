# Bioinformatics & Dose-Response Modeling in R

A reproducible R workflow covering **pharmacodynamic dose-response modeling**, **cancer cell line transcriptomics (`NCI60`)**, **FDR-controlled differential analysis**, **hypergeometric set enrichment**, **leakage-aware cross-validated classification**, **hierarchical clustering / co-expression audits**, **feature-count / multi-lineage sensitivity checks**, and **sample-level correlation QC**.

## Repository Structure

* `scripts/run_all.R` — Runs all R scripts sequentially with timing and error checks.
* `scripts/resistance_curves.R` — Fits nonlinear Hill dose-response curves via `nls()` across Wild-Type (`WF`) and Resistant Mutant (`MF`) cohorts, extracting `IC50` and Hill slope estimates (`broom`) and saving `results/fitted_parameters.csv` and `results/resistance_curves.png`.
* `scripts/01_nci60_expression_pca.R` — Performs standardized PCA (`prcomp`) on the top 500 variable expression features across 64 `NCI60` cancer cell lines (`ISLR2`), exporting `results/nci60_cancer_type_pca_summary.csv` and `results/nci60_pca_plot.png`.
* `scripts/02_differential_expression_and_features.R` — Runs per-feature Welch's t-tests comparing `MELANOMA` against non-melanoma cell lines with Benjamini-Hochberg FDR correction, exporting `results/nci60_melanoma_de_results.csv`, `results/nci60_melanoma_top20_features.csv`, and `results/nci60_melanoma_volcano.png`.
* `scripts/03_cv_lineage_classifier.R` — Benchmarks multinomial Ridge and Lasso classifiers (`glmnet`) against a majority-class baseline across `NCI60` lineages with >= 4 cell lines using fold-isolated scaling and tuning, exporting `results/nci60_cv_model_benchmark.csv`, `results/nci60_lasso_feature_stability.csv`, and `results/nci60_cv_benchmark.png`.
* `scripts/04_pathway_and_signature_enrichment.R` — Computes hypergeometric over-representation (`phyper`) with BH FDR correction across candidate feature modules, exporting `results/nci60_melanoma_set_enrichment.csv` and `results/nci60_melanoma_set_enrichment.png`.
* `scripts/05_clustering_heatmap_and_coexpression.R` — Generates a hierarchical clustering heatmap across cell lines and top-40 variable probes alongside a Pearson vs. Spearman co-expression audit across top-100 variable probes, exporting `results/nci60_top40_clustering_heatmap.png`, `results/nci60_top100_coexpression_pairs.csv`, `results/nci60_pearson_vs_spearman_audit.csv`, and `results/nci60_pearson_vs_spearman.png`.
* `scripts/06_multilineage_and_sensitivity.R` — Audits PCA variance sensitivity across top-K variable feature thresholds and summarizes significant (`BH FDR < 0.05` and `|mean difference| >= 1.0`) feature counts across major `NCI60` tumor lineages, exporting `results/nci60_pca_feature_sensitivity.csv`, `results/nci60_multilineage_de_counts.csv`, and `results/nci60_multilineage_hits.png`.
* `scripts/07_sample_correlation_and_outlier_qc.R` — Audits sample-to-sample expression correlation across all `NCI60` cell lines and flags low-coherence samples, exporting `results/nci60_sample_correlation_qc.csv` and `results/nci60_sample_correlation_qc.png`.

## Key Figures

### Nonlinear Dose-Response & Resistance Shift (`IC50`)
![Resistance Curves](results/resistance_curves.png)

### NCI60 Transcriptomic Lineage Structure (PCA)
![NCI60 PCA](results/nci60_pca_plot.png)

### Lineage Differential Expression Volcano Plot (`MELANOMA` vs. Other)
![Melanoma Volcano Plot](results/nci60_melanoma_volcano.png)

### Cross-Validated Lineage Classification Benchmark
![CV Benchmark](results/nci60_cv_benchmark.png)

### Feature-Set Over-Representation (`MELANOMA`)
![Set Enrichment](results/nci60_melanoma_set_enrichment.png)

### Hierarchical Clustering Heatmap & Co-Expression Concordance
![Clustering Heatmap](results/nci60_top40_clustering_heatmap.png)
![Pearson vs Spearman](results/nci60_pearson_vs_spearman.png)

### Multi-Lineage Differential Hit Counts
![Multi-Lineage Hits](results/nci60_multilineage_hits.png)

### Sample-to-Sample Correlation QC
![Sample Correlation QC](results/nci60_sample_correlation_qc.png)

## How to Run Locally

    Rscript scripts/run_all.R
