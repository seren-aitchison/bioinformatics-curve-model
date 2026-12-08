# Bioinformatics & Dose-Response Modeling in R

A reproducible R workflow combining **pharmacodynamic dose-response curve fitting**, **cancer cell line transcriptomic exploration (NCI60)**, and **leakage-aware cross-validated feature selection / classification**.

## Repository Structure

* `scripts/resistance_curves.R` — Fits nonlinear Hill dose-response curves via `nls()` across Wild-Type (`WF`) and Resistant Mutant (`MF`) cohorts, extracting `IC50` and Hill slope estimates (`broom`) and saving `results/fitted_parameters.csv` and `results/resistance_curves.png`.
* `scripts/01_nci60_expression_pca.R` — Performs standardized PCA (`prcomp`) on the top 500 variable expression features across 64 `NCI60` cancer cell lines (`ISLR2`), exporting `results/nci60_cancer_type_pca_summary.csv` and `results/nci60_pca_plot.png`.
* `scripts/02_differential_expression_and_features.R` — Runs per-feature Welch's t-tests comparing `MELANOMA` against non-melanoma cell lines with Benjamini-Hochberg FDR correction, exporting `results/nci60_melanoma_de_results.csv`, `results/nci60_melanoma_top20_features.csv`, and `results/nci60_melanoma_volcano.png`.
* `scripts/03_cv_lineage_classifier.R` — Benchmarks multinomial Ridge and Lasso classifiers (`glmnet`) against a majority-class baseline across `NCI60` lineages with >= 4 cell lines using nested/fold-isolated scaling and tuning, exporting `results/nci60_cv_model_benchmark.csv`, `results/nci60_lasso_feature_stability.csv`, and `results/nci60_cv_benchmark.png`.

## Key Figures & Findings

### 1. Nonlinear Dose-Response & Resistance Shift (`IC50`)
![Resistance Curves](results/resistance_curves.png)

Nonlinear Hill fitting captures right-shifted `IC50` values and slope changes between sensitive and resistant cohorts.

### 2. NCI60 Transcriptomic Lineage Structure (PCA)
![NCI60 PCA](results/nci60_pca_plot.png)

Standardized PCA across top-variance features shows clear separation for lineages such as `MELANOMA` (along `PC2`) and `LEUKEMIA`/`COLON` vs. `RENAL`/`CNS` (along `PC1`), alongside broad dispersion in `BREAST`.

### 3. Lineage Differential Expression Volcano Plot (`MELANOMA` vs. Other)
![Melanoma Volcano Plot](results/nci60_melanoma_volcano.png)

Welch's t-tests with BH FDR adjustment highlight lineage-associated features exceeding statistical (`FDR < 0.05`) and magnitude (`|mean difference| >= 1`) thresholds.

### 4. Cross-Validated Lineage Classification Benchmark
![CV Benchmark](results/nci60_cv_benchmark.png)

Evaluating regularized multinomial models with fold-isolated preprocessing tests generalization beyond training fit and tracks feature selection stability across folds.

## Methods & Limitations

* **Leakage prevention:** Feature standardization and regularization (`lambda.min`) are fit strictly within training folds rather than across the full matrix prior to splitting.
* **Limitations:** `NCI60` is a modest-sample microarray cohort ($p \gg n$), so out-of-fold accuracy on small multi-class splits has variance; external validation cohorts and pathway/gene-symbol annotation remain future extensions.

## How to Run Locally

    Rscript scripts/resistance_curves.R
    Rscript scripts/01_nci60_expression_pca.R
    Rscript scripts/02_differential_expression_and_features.R
    Rscript scripts/03_cv_lineage_classifier.R
