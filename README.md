# Joint Stratification by Neoantigen Burden and a Bulk Transcriptomic Antigen-Presentation Signature in Urothelial Carcinoma

This repository contains the reproducible R analysis and plotting scripts accompanying the manuscript:

> **Joint Stratification by Neoantigen Burden and a Bulk Transcriptomic Antigen-Presentation Signature Is Associated with Survival after PD-L1 Blockade in Urothelial Carcinoma**

## Overview

We evaluated four-group stratification by cohort-median neoantigen burden and a 7-gene bulk transcriptomic MHC class I antigen processing and presentation machinery (APM) signature (*HLA-A*, *HLA-B*, *HLA-C*, *B2M*, *TAP1*, *TAP2*, and *TAPBP*) across:
- **TCGA-BLCA** (*n* = 398 primary tumors; *n* = 396 complete clinical covariates; *n* = 394 with WXS mutation calls)
- **IMvigor210** anti-PD-L1 metastatic urothelial carcinoma trial (*n* = 245 with OS; *n* = 216 response-evaluable; *n* = 192 complete multivariable covariates)
- **CancerSCEM scRNA-seq** (5 BLCA biopsies from BLCA-031 and BLCA-115; 29,674 cells)
- **TESLA pan-cancer peptide benchmark** (*n* = 608 peptides across 6 patients)

## Repository Structure

| Script | Description |
| :--- | :--- |
| `BLCA_Reproducible_Pipeline.R` | Core data preprocessing, 7-gene bulk APM calculation, TCGA-BLCA & IMvigor210 stratification, survival analysis, and single-cell *W*<sub>sc</sub> profiling. |
| `BLCA_Revision_Diagnostics.R` | Multivariable Cox modeling, Schoenfeld residual testing (`cox.zph`), TME expression proxy adjustment, and sensitivity diagnostics. |
| `TESLA_GroupCV_Analysis_v2.R` | Patient-grouped 5-fold out-of-fold cross-validation (XGBoost, logistic regression, affinity-only baseline), paired DeLong tests, multi-seed sensitivity, and SHAP attribution. |
| `BLCA_Final_Revision_Checks.R` | Missing-data diagnostics, TCGA clinical/stage/TME-proxy Cox models, Fig 1B BH-adjusted tests, and TESLA fold composition (Table S4). |
| `BLCA_Submission_Figures_and_RMST.R` | 18-month RMST analyses (Table S6), 1,000-iteration bootstrap C-index (Table 4), Table 3 baseline summary, primary-site-adjusted Cox sensitivity models (Table S5), and synchronized 300 DPI publication figures (`Figure_1` to `Figure_5`). |

## Software Environment

All analyses were conducted in **R (version 4.6.2)**. Required packages:

```r
install.packages(c(
  "tidyverse", "data.table", "survival", "survminer",
  "ggrepel", "xgboost", "SHAPforxgboost", "pROC",
  "cowplot", "magick", "readxl", "ggpubr"
))
# Bioconductor package:
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("maftools")
## Public Data Sources

Raw datasets are publicly available and are not redistributed in this repository:
1. **TCGA-BLCA**: WXS mutations, STAR-TPM RNA-seq, clinical annotations, and OS from [UCSC Xena](https://xenabrowser.net/); neoantigen counts (`numberOfBindingExpressedPMHC`) and CIBERSORT fractions from Thorsson et al. (*Immunity*, 2018).
2. **CancerSCEM**: BLCA-031 (`GSE135337`) and BLCA-115 scRNA-seq matrices from [CancerSCEM](https://ngdc.cncb.ac.cn/cancerscem/).
3. **TESLA**: `NIHMS1634895-supplement-4` (`master-bindings-selected`) from Wells et al. (*Cell*, 2020).
4. **IMvigor210**: `cds.RData` from the `IMvigor210CoreBiologies` R package (Mariathasan et al., *Nature*, 2018).

## License

This project is licensed under the MIT License.
