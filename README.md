# One-Carbon Metabolic Reprogramming Stratifies Prognosis and Defines Distinct Biological States in IDH1-Mutant Gliomas

Welcome to the official repository for the manuscript: **"One-Carbon Metabolic Reprogramming Stratifies Prognosis and Defines Distinct Biological States in IDH1-Mutant Gliomas"**. 

This repository houses the computational analysis code, raw datasets, and generated figures used to investigate how the One-Carbon Metabolism (OCM) network is rewired in IDH1-mutant gliomas and contributes to prognostic heterogeneity.

**Data Availability Note:** Due to file size constraints, the raw datasets used to execute the computational pipelines are hosted externally as a GitHub Release and are not located within the main branch file tree (see GitHub Release **v1.0-Raw-Data-OCM-Divergence**).

## 📖 Abstract Summary
IDH1 mutations in diffuse gliomas drive epigenetic remodelling and metabolic stress, primarily through 2-hydroxyglutarate accumulation. This study integrates transcriptional profiling to define an OCM signature that stratifies patient survival to define biological states for identifying therapeutic vulnerabilities in IDH-mutant gliomas. 

By analyzing the expression of 64 core OCM genes using transcriptomic data from the TCGA and CGGA datasets (n=709). This work reveals that IDH1-mutant tumors exhibit a distinct two-state metabolic phenotype: a global suppression of proliferative genes alongside a compensatory upregulation of one-carbon (1C) folate enzymes. 

## 🗂️ Repository Structure

* **`Analysis-Code/`**: Contains all Python notebooks used for the computational analyses in the manuscript.
* **`Raw Data Archive`**: The compressed directory (Raw Data OCM Divergence.zip) containing the primary datasets, clinical metadata, and output assets of this study has been formally published and is hosted in the GitHub Release **v1.0-Raw-Data-OCM-Divergence**.

## 💻 Computational Analyses Included

The Python scripts and notebooks in this repository cover the following methodologies detailed in the study:

* **Transcriptomics Expression Analysis**: Processing of normalized mRNA expression datasets and calculation of composite OCM signature scores using Z-score normalization.
* **Principal Component Analysis (PCA)**: Dimensionality reduction techniques applied to the 64-gene OCM signature to distinguish between biological subtypes.
* **Driver Gene Analysis**: Evaluation of somatic mutation data for TP53, ATRX, and TERT in relation to the OCM signature.
* **Survival and Prognostic Analysis**: Implementation of Kaplan-Meier methods and univariate/bivariate Cox proportional hazards regression models to assess the clinical relevance of the OCM signature.
* **Tumor Microenvironment Analysis**: Integration with CIBERSORTx deconvolution methods to estimate the relative fractions of 22 distinct human hematopoietic cell phenotypes and correlate them with the OCM signature.

## 👥 Authors, Affiliations and Contributions
**Mayank Bajaj, Fathima Zahara, Manjari Kiran, Roy Karnati***

School of Life Sciences, University of Hyderabad, Hyderabad – 500046, India

**M.B.**: Writing original manuscript draft, visualisation, validation, investigation of in-silico and in-vitro methodology, formal analysis, and data curation. **F.Z.**: writing, review and editing manuscript, development and validation of 9-gene signature, visualisation, formal analysis, and data curation. **M.K.:** supervision of prognostic signature development, writing, review and editing manuscript, formal analysis, and data curation. **R.K.:** Conceptualisation, writing, review and editing manuscript, data analysis, supervision, project administration, and funding acquisition. All authors have read and agreed to the published version of the manuscript.

*Corresponding author

## 🚀 Getting Started

1.  Clone this repository to your local machine:
    `git clone https://github.com/mayankbajaj17/OCM-Divergence.git`
2.  Navigate to the Releases section on the right-hand sidebar of this repository and download the `Raw Data OCM Divergence.zip` archive from the `v1.0-Raw-Data-OCM-Divergence` release.
3.  Unzip the `Raw Data OCM Divergence.zip` file to access the underlying expression matrices and generated figures.
4.  Open the scripts within the `Analysis-Code/` directory using Jupyter Notebook, Google Colab, or your preferred Python IDE to review or rerun the analyses.

## 9-gene weighted OCM signature (R scripts)

Derived in TCGA (1000-trial repeated-split Cox-LASSO) and validated with fixed weights in CGGA.
Genes: MTHFD2, PCYT2, CEPT1, GLRX, GCLM, SHMT1, AHCY, MTHFS, TYMS.
Scripts are in `Analysis-Code/9gene_signature_R/`. Edit the paths in the CONFIG block at the top of each script.

| Step | Script | Purpose |
|---|---|---|
| 1 | `ocm_tcga_DAS_full_pipeline.R` | TCGA 1000-trial LASSO, selection frequency, weights |
| 2 | `cgga_build_analysis_plots_DAS.R` | Build CGGA cohort, score, KM and forest plots |
| 3 | `ocm_dual_volcano_DAS.R` | Per-gene HR by IDH stratum (dual volcano) |
| 4 | `ocm_signature_prune_eval.R` | 10-, 9- and 8-gene versions |
| 5 | `cgga_exclusion_counts.R` | CGGA patient flow |
| 6 | `ocm_final_figures_9gene.R` | Final weights, KM grid, forest plot |
| 7 | `ocm_multivariable_and_leave_one_out.R` | Multivariable Cox, leave-one-gene-out |
| 8 | `ocm_multivariable_figures.R` | Multivariable and clinical-variable figures |
| 9 | `ocm_tcga_subgroup_KM.R` | TCGA KM by risk group within age, grade and gender |
