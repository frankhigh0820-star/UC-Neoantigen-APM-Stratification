# Joint Stratification by Neoantigen/Mutational Burden and a Bulk Antigen-Presentation Signature in Urothelial Carcinoma

Reproducible R analysis and figure-generation code accompanying the manuscript:

> **Joint stratification by neoantigen or mutational burden and a bulk antigen-presentation signature is associated with survival after PD-1/PD-L1 blockade in urothelial carcinoma**
> Longlong Fan†, Hang Guo†, Weiguo Chen*

---

## Study Overview

This repository provides end-to-end R scripts evaluating four-group stratification by neoantigen/tumor mutational burden (TMB) and a 7-gene bulk MHC class I antigen processing and presentation machinery (APM) signature (`HLA-A`, `HLA-B`, `HLA-C`, `B2M`, `TAP1`, `TAP2`, `TAPBP`) across four publicly available urothelial carcinoma datasets:

| Cohort | Expression Scale & Cohort Medians | Sample Size | Analytical Role |
| :--- | :--- | :--- | :--- |
| **TCGA-BLCA** | UCSC Xena STAR-TPM (native `log2(TPM + 1)`, range 0.00–13.68); median expressed neoantigens = 183.5 pMHCs (*n*=394 WXS) | *n* = 398 OS (*n* = 396 complete clinical; *n* = 394 WXS) | Checkpoint-naive baseline immune & survival control |
| **IMvigor210** | `log2(CPM + 1)`; median neoantigen burden = 0.9216 neoantigens/Mb; median bulk APM = 8.4183 | *n* = 245 OS (*n* = 216 ORR; *n* = 192 complete covariates; *n* = 103 excluded) | Anti-PD-L1 trial evaluation, RMST, MICE, IPW, post hoc 6-mo piecewise Cox, E2E bootstrap |
| **GSE176307** | Salmon `log2(TPM + 1)`; median TMB = 5.30 mut/Mb; median bulk APM = 8.27 | *n* = 88 unique OS (*n* = 87 ORR/PFS; replicate `BACI165` averaged) | Independent multi-agent ICB evaluation, parsimonious/Firth/ridge Cox, RMST, E2E bootstrap |
| **CancerSCEM scRNA-seq** | Pseudo-bulk malignant vs. TME CPM (`W_sc`) | 5 biopsies (29,674 annotated cells) | External per-sample cellular-origin profiling of all 7 APM genes |

---

## Repository Scripts (Zero Hardcoded Paths)

All revision scripts read the project directory from `Sys.getenv("UC_APM_DIR", unset = getwd())`:

1. `Master_Revision_Supplement_and_Figures.R` — Deduplicated GSE176307 analyses (reverse-KM follow-up, 12/18-mo RMST, covariate-adjusted 18-mo RMST via Andersen–Klein pseudo-observations with HC1 SE, parsimonious/Firth `coxphf`/ridge Cox, end-to-end 1,000-iteration bootstrap refitting medians and Z-scaling inside each resample with paired ΔC-index 95% CIs), single-cell 7-APM per-sample `W_sc` heatmap, and 600 DPI title-free figure export (`Fig3`, `Fig4`).
2. `Run_IMvigor210_Revision_Only.R` — Zero-install IMvigor210 loader reading `cds.RData` directly without legacy `DESeq` dependency; produces included (*n*=245) vs. excluded (*n*=103) selection-bias comparisons, reverse-KM follow-up, 12/18/22-mo unadjusted RMST, covariate-adjusted 18-mo RMST, and 6-month piecewise Cox models.
3. `Run_IMvigor210_Part2_Fig2_MICE_Boot.R` — Exports 600 DPI title-free `Fig2`, runs MICE multiple imputation (`mice` *m*=20), and runs end-to-end 1,000-iteration bootstrap refitting medians and Z-scaling inside each resample with ΔC-index 95% CIs.
4. `Run_Final_IUN_Audit_Patch.R` — Outputs exact IMvigor210 cohort medians/IQRs, post hoc 6-month piecewise death counts, multivariable piecewise `cox.zph`, formal `Group × Period` interaction tests, stabilized inverse probability of inclusion weighting (IPW) Cox models for the 103 excluded patients, MICE `maxit=20` convergence checks (`polyreg`, zero logged warnings), and UCSC Xena TCGA-BLCA native `log2(TPM+1)` scale verification.
5. `BLCA_Reproducible_Pipeline.R` — TCGA-BLCA discovery preprocessing, CIBERSORT CD8+ comparison, somatic mutation oncoplot (`Supplementary Fig. S1`), and baseline Cox/KM modeling (`Fig1`).
6. `sessionInfo.txt` — Exact R (`R 4.6.2`) and package version lock file.

---

## Quick Start

```r
install.packages(c("tidyverse", "data.table", "survival", "survminer",
                   "cowplot", "magick", "mice", "coxphf"))

Sys.setenv(UC_APM_DIR = "/path/to/your/data_folder")

source("Master_Revision_Supplement_and_Figures.R")
source("Run_IMvigor210_Revision_Only.R")
source("Run_IMvigor210_Part2_Fig2_MICE_Boot.R")
source("Run_Final_IUN_Audit_Patch.R")
```

---

## Archival Release

Create a GitHub Release tag (e.g., `v2.1-submission`) synchronized with the submitted manuscript and connect to Zenodo to mint a permanent DOI.
