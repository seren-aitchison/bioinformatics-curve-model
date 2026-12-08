# Bioinformatics & Dose-Response Modeling in R

A reproducible R workflow combining **pharmacodynamic dose-response curve fitting** with **cancer cell line transcriptomic exploration (NCI60)**—designed as a modular foundation for computational biology, drug-response analysis, and multi-omics research.

## Repository Structure

* `scripts/resistance_curves.R` — Simulates replicate dose-response viability data for Wild-Type (`WF`) and Resistant Mutant (`MF`) cohorts, fits nonlinear Hill curves via `nls()`, extracts `IC50` and Hill slope estimates (`broom`), and exports `results/fitted_parameters.csv` and `results/resistance_curves.png`.
* `scripts/01_nci60_expression_pca.R` — Runs standardized PCA (`prcomp`) on the top 500 most variable features of the `NCI60` gene-expression matrix (`ISLR2`) across 64 cancer cell lines and exports `results/nci60_cancer_type_pca_summary.csv` and `results/nci60_pca_plot.png`.
* `scripts/02_differential_expression_and_features.R` — Performs per-feature Welch's t-tests comparing `MELANOMA` against all other `NCI60` cell lines with Benjamini-Hochberg FDR correction, exporting `results/nci60_melanoma_de_results.csv`, `results/nci60_melanoma_top20_features.csv`, and `results/nci60_melanoma_volcano.png`.

## Key Figures & Findings

### 1. Nonlinear Dose-Response & Resistance Shift (`IC50`)
![Resistance Curves](results/resistance_curves.png)

Fitting nonlinear Hill curves to replicate viability measurements illustrates how resistance shifts the half-maximal inhibitory concentration (`IC50`) toward higher drug concentrations while capturing differences in curve steepness (Hill coefficient).

### 2. NCI60 Transcriptomic Lineage Structure (PCA)
![NCI60 PCA](results/nci60_pca_plot.png)

Principal component analysis of the top 500 variable expression features highlights lineage-level transcriptional separation—such as `MELANOMA` separating along `PC2` and `LEUKEMIA`/`COLON` vs. `RENAL`/`CNS` shifting along `PC1`—while `BREAST` shows broad dispersion across subtypes.

### 3. Lineage Differential Expression Volcano Plot (`MELANOMA` vs. Other)
![Melanoma Volcano Plot](results/nci60_melanoma_volcano.png)

Testing each feature between `MELANOMA` and non-melanoma cell lines with Benjamini-Hochberg FDR adjustment separates lineage-enriched vs. depleted expression markers using statistical significance (`FDR < 0.05`) alongside effect size (`|mean difference| >= 1`).

## Methods & Limitations

* **Preprocessing & statistical choices:** PCA centers and scales top-variance features (`prcomp(..., center = TRUE, scale. = TRUE)`), and differential analysis uses Welch's two-sample t-test (unequal variances) with BH multiple-testing correction (`p.adjust(..., method = "BH")`).
* **Limitations:** The initial dose-response script uses simulated replicate data to validate curve-fitting mechanics, and `NCI60` microarray probe IDs are analyzed at the feature/probe level without full pathway enrichment or external cohort validation yet.

## How to Run Locally

    Rscript scripts/resistance_curves.R
    Rscript scripts/01_nci60_expression_pca.R
    Rscript scripts/02_differential_expression_and_features.R
