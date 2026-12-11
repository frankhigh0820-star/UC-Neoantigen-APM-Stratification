# ==============================================================================
# Title: BLCA Final Pre-Submission Revision Checks
# Purpose: Generate all remaining exact statistics requested in the final review:
#   1. IMvigor210 direct incremental value: (Clinical + Neo) vs. (Clinical + Neo + APM)
#      with LRT P, AIC, C-index, delta C-index, and 200x Bootstrap internal validation
#   2. IMvigor210 missing-data diagnostics (n=245 -> complete cases), group n & events,
#      parsimonious & missing-indicator sensitivity models, multivariable cox.zph(),
#      and bladder-only primary site sensitivity
#   3. TCGA-BLCA multivariable Cox adjusting for Age, Sex, Stage + Tumor Purity Proxy
#      (auto-checks/downloads UCSC Xena TCGA-BLCA clinical file with safe fallback)
#   4. Fig 1B BH-adjusted pairwise Wilcoxon tests
#   5. TESLA per-fold patient & positive-peptide composition table (seed = 2026)
# Output: `Final_Revision_Report.txt` in D:/bladder cancer
# ==============================================================================

setwd("D:/bladder cancer")
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(readxl)
})

# --- Helper Functions ---
get_lr_pval <- function(fml, df) {
  sd <- survdiff(fml, data = df)
  1 - pchisq(sd$chisq, df = length(sd$n) - 1)
}

tidy_cox <- function(fit) {
  s <- summary(fit)
  tibble(
    Term   = rownames(s$coefficients),
    HR     = round(s$conf.int[, "exp(coef)"], 3),
    CI_low = round(s$conf.int[, "lower .95"], 3),
    CI_hi  = round(s$conf.int[, "upper .95"], 3),
    P_val  = signif(s$coefficients[, "Pr(>|z|)"], 3)
  )
}

# Pure survival::coxph Bootstrap Optimism-Corrected C-index (no extra packages)
boot_cindex_cox <- function(fml, df, B = 200, seed = 2026) {
  fit_orig <- coxph(fml, data = df)
  c_app <- unname(summary(fit_orig)$concordance["C"])
  n <- nrow(df)
  set.seed(seed)
  opt_vals <- numeric(B)
  valid <- 0
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    df_b <- df[idx, , drop = FALSE]
    fit_b <- tryCatch(coxph(fml, data = df_b), error = function(e) NULL, warning = function(w) suppressWarnings(coxph(fml, data = df_b)))
    if (is.null(fit_b)) next
    c_boot <- unname(summary(fit_b)$concordance["C"])
    lp_orig <- tryCatch(predict(fit_b, newdata = df, type = "lp"), error = function(e) NULL)
    if (is.null(lp_orig) || any(!is.finite(lp_orig))) next
    # Harrell's C on original dataset using bootstrap-trained linear predictor
    resp <- model.response(model.frame(fml, data = df))
    c_test <- unname(concordance(resp ~ I(-lp_orig))$concordance)
    if (is.finite(c_boot) && is.finite(c_test)) {
      valid <- valid + 1
      opt_vals[valid] <- c_boot - c_test
    }
  }
  mean_opt <- if (valid > 0) mean(opt_vals[seq_len(valid)]) else NA_real_
  tibble(
    Apparent_C   = round(c_app, 4),
    Optimism     = round(mean_opt, 4),
    Corrected_C  = round(c_app - mean_opt, 4),
    Valid_Boots  = valid
  )
}

report_file <- "Final_Revision_Report.txt"
sink(report_file, split = TRUE)

tryCatch({

  cat("========================================================================\n")
  cat("BLCA / UROTHELIAL CARCINOMA FINAL PRE-SUBMISSION REVISION REPORT\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

  # ============================================================================
  # SECTION 1: IMVIGOR210 MISSING DATA, DIRECT INCREMENTAL VALUE & SENSITIVITIES
  # ============================================================================
  cat("========================================================================\n")
  cat("SECTION 1: IMvigor210 Diagnostics (Incremental Value, Missingness, Purity, Site)\n")
  cat("========================================================================\n\n")

  load("IMvigor210_raw/IMvigor210CoreBiologies-master/data/cds.RData")
  imv_counts <- cds@assayData$counts
  imv_genes  <- cds@featureData@data
  imv_pheno  <- cds@phenoData@data

  cat("[1.0] Available clinical columns in IMvigor210 phenoData:\n")
  print(colnames(imv_pheno))
  cat("\n")

  lib_size   <- colSums(imv_counts)
  imv_logcpm <- log2(sweep(imv_counts, 2, lib_size, "/") * 1e6 + 1)

  get_imv_gene <- function(sym) {
    idx <- which(imv_genes$symbol == sym)
    if (length(idx) == 0) {
      out <- rep(NA_real_, ncol(imv_logcpm))
    } else {
      out <- colMeans(imv_logcpm[idx, , drop = FALSE], na.rm = TRUE)
    }
    names(out) <- colnames(imv_logcpm)
    out
  }

  apm_syms    <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
  immune_syms <- c("PTPRC", "CD3D", "CD3E", "CD8A", "C1QA", "CD68")
  stroma_syms <- c("FAP", "COL1A1", "COL1A2", "COL3A1", "LUM", "DCN")

  apm_mat_imv <- sapply(apm_syms, get_imv_gene); rownames(apm_mat_imv) <- colnames(imv_logcpm)
  imm_mat_imv <- sapply(immune_syms, get_imv_gene); rownames(imm_mat_imv) <- colnames(imv_logcpm)
  str_mat_imv <- sapply(stroma_syms, get_imv_gene); rownames(str_mat_imv) <- colnames(imv_logcpm)

  # Transcriptomic non-tumor (TME = immune + stromal) proxy for purity adjustment
  tme_score_imv <- rowMeans(cbind(apply(imm_mat_imv, 2, scale), apply(str_mat_imv, 2, scale)), na.rm = TRUE)
  names(tme_score_imv) <- colnames(imv_logcpm)

  imv_df <- imv_pheno %>%
    as_tibble(rownames = "SampleID") %>%
    mutate(
      APM_raw      = rowMeans(apm_mat_imv[SampleID, , drop = FALSE], na.rm = TRUE),
      TME_proxy    = tme_score_imv[SampleID],  # Higher = more TME / lower tumor purity
      Neoantigen   = `Neoantigen burden per MB`,
      TMB          = `FMOne mutation burden per MB`,
      ECOG         = as.factor(`Baseline ECOG Score`),
      Met_Status   = as.factor(`Met Disease Status`),
      Platinum     = as.factor(`Received platinum`),
      IC_Level     = as.factor(`IC Level`),
      Immune_Pheno = as.factor(`Immune phenotype`),
      Sex          = as.factor(Sex),
      Tissue_Site  = if ("Tissue" %in% names(.)) as.character(Tissue) else NA_character_
    ) %>%
    filter(!is.na(Neoantigen), !is.na(APM_raw), !is.na(os), !is.na(censOS)) %>%
    mutate(
      z_logNeo  = as.numeric(scale(log1p(Neoantigen))),
      z_APM_raw = as.numeric(scale(APM_raw)),
      Neo_group = factor(ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
                         levels = c("Low Neo", "High Neo")),
      APM_group = factor(ifelse(APM_raw >= median(APM_raw, na.rm = TRUE), "High APM", "Low APM"),
                         levels = c("Low APM", "High APM")),
      Group = factor(
        paste(Neo_group, APM_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      )
    )

  # [1.1] Exact Missingness Breakdown among n = 245 OS cohort
  cat("[1.1] Covariate Missingness Breakdown among IMvigor210 OS Cohort (n =", nrow(imv_df), "):\n")
  miss_tbl <- tibble(
    Covariate = c("ECOG", "Sex", "Met_Status", "Platinum", "IC_Level", "Immune_Pheno", "TMB", "Tissue_Site", "binaryResponse"),
    N_Missing = sapply(c("ECOG", "Sex", "Met_Status", "Platinum", "IC_Level", "Immune_Pheno", "TMB", "Tissue_Site", "binaryResponse"),
                       function(v) sum(is.na(imv_df[[v]])))
  ) %>%
    mutate(Pct_Missing = round(N_Missing / nrow(imv_df) * 100, 1))
  print(as.data.frame(miss_tbl), row.names = FALSE)

  # Complete-case flag WITH the 6 clinical/biomarker covariates actually in the multivariable model (NO TMB filter!)
  imv_df <- imv_df %>%
    mutate(
      CC_6cov = !is.na(ECOG) & !is.na(Sex) & !is.na(Met_Status) & !is.na(Platinum) & !is.na(IC_Level) & !is.na(Immune_Pheno),
      CC_withTMB = CC_6cov & !is.na(TMB)
    )

  cat(sprintf("\n  Complete cases for 6 multivariable covariates (ECOG+Sex+Met+Plat+IC+Pheno): n = %d (excluded: %d)\n",
              sum(imv_df$CC_6cov), sum(!imv_df$CC_6cov)))
  cat(sprintf("  Complete cases if also requiring TMB (previous v3 model): n = %d (excluded: %d)\n\n",
              sum(imv_df$CC_withTMB), sum(!imv_df$CC_withTMB)))

  # [1.2] Selection Bias Check: Complete Cases vs. Incomplete Cases (both CC_6cov and CC_withTMB)
  for (cc_flag in c("CC_6cov", "CC_withTMB")) {
    cat(sprintf("[1.2] Selection Bias Check (%s: Included n=%d vs. Incomplete n=%d):\n",
                cc_flag, sum(imv_df[[cc_flag]]), sum(!imv_df[[cc_flag]])))
    fml_cc <- as.formula(paste("Surv(os, censOS) ~", cc_flag))
    cat("  OS Log-rank P =", signif(get_lr_pval(fml_cc, imv_df), 4), "\n")
    print(as.data.frame(tidy_cox(coxph(fml_cc, data = imv_df))), row.names = FALSE)
    cat("  Baseline comparisons (Fisher/Wilcoxon P):\n")
    for (v in c("Group", "Sex", "ECOG", "Platinum", "IC_Level", "binaryResponse")) {
      tab <- table(imv_df[[cc_flag]], imv_df[[v]])
      pv <- tryCatch(fisher.test(tab, simulate.p.value = TRUE)$p.value, error = function(e) NA)
      cat(sprintf("    %-15s: P = %s\n", v, signif(pv, 3)))
    }
    cat("\n")
  }

  # [1.3] Subgroup n and Death Events in Full (n=245), CC_6cov, and CC_withTMB
  cat("[1.3] Subgroup Sample Sizes and Death Events (censOS == 1):\n")
  ev_tbl <- imv_df %>%
    group_by(Group) %>%
    summarise(
      Full_n      = n(),
      Full_Events = sum(censOS == 1),
      CC6_n       = sum(CC_6cov),
      CC6_Events  = sum(CC_6cov & censOS == 1),
      CC_TMB_n    = sum(CC_withTMB),
      CC_TMB_Ev   = sum(CC_withTMB & censOS == 1),
      .groups = "drop"
    )
  print(as.data.frame(ev_tbl), row.names = FALSE)
  cat("\n")

  # [1.4] Multivariable Cox Models + cox.zph() + Purity Proxy + Parsimonious + Missing-Indicator Models
  mv_cc6 <- imv_df %>% filter(CC_6cov)
  cat(sprintf("[1.4a] Primary Complete-Case Multivariable Cox (6 covariates, n = %d, events = %d):\n",
              nrow(mv_cc6), sum(mv_cc6$censOS == 1)))
  fit_mv_cc6 <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno, data = mv_cc6)
  print(as.data.frame(tidy_cox(fit_mv_cc6)), row.names = FALSE)
  cat("  Proportional Hazards Test (cox.zph) for IMvigor210 Multivariable Model:\n")
  print(cox.zph(fit_mv_cc6))

  cat("\n[1.4b] Multivariable Cox + TME Purity Proxy (n =", nrow(mv_cc6), "):\n")
  fit_mv_pur <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno + TME_proxy, data = mv_cc6)
  print(as.data.frame(tidy_cox(fit_mv_pur)), row.names = FALSE)

  # Parsimonious model (dropping high-missingness Met_Status & Immune_Pheno)
  mv_pars <- imv_df %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(Platinum), !is.na(IC_Level))
  cat(sprintf("\n[1.4c] Parsimonious Sensitivity Model (ECOG + Sex + Platinum + IC_Level; n = %d, events = %d):\n",
              nrow(mv_pars), sum(mv_pars$censOS == 1)))
  fit_mv_pars <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Platinum + IC_Level, data = mv_pars)
  print(as.data.frame(tidy_cox(fit_mv_pars)), row.names = FALSE)
  print(cox.zph(fit_mv_pars))

  # Missing-indicator ("Unknown") sensitivity model retaining ALL n = 245 patients
  imv_missind <- imv_df %>%
    mutate(
      Met_Status_u   = fct_na_value_to_level(Met_Status, level = "Unknown"),
      Immune_Pheno_u = fct_na_value_to_level(Immune_Pheno, level = "Unknown"),
      IC_Level_u     = fct_na_value_to_level(IC_Level, level = "Unknown"),
      ECOG_u         = fct_na_value_to_level(ECOG, level = "Unknown")
    )
  cat(sprintf("\n[1.4d] Missing-Indicator Sensitivity Model (ALL n = %d, events = %d):\n",
              nrow(imv_missind), sum(imv_missind$censOS == 1)))
  fit_mv_all <- coxph(Surv(os, censOS) ~ Group + ECOG_u + Sex + Met_Status_u + Platinum + IC_Level_u + Immune_Pheno_u, data = imv_missind)
  print(as.data.frame(tidy_cox(fit_mv_all)), row.names = FALSE)
  print(cox.zph(fit_mv_all))
  cat("\n")

  # [1.5] DIRECT INCREMENTAL VALUE: (Clinical + Neo) vs. (Clinical + Neo + APM) + Bootstrap Validation
  cat("[1.5] Direct Nested OS Incremental Value Tests (Clinical + Neo vs. + APM, with 200x Bootstrap):\n")
  run_inc_suite <- function(df_in, label_str, clin_rhs) {
    cat(sprintf("\n  --- Suite: %s (n = %d, events = %d) ---\n", label_str, nrow(df_in), sum(df_in$censOS == 1)))
    f_A_cont <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ z_logNeo"))
    f_B_cont <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ z_logNeo + z_APM_raw"))
    f_C_cont <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ z_logNeo * z_APM_raw"))
    f_A_cat  <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Neo_group"))
    f_B_cat  <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Neo_group + APM_group"))
    f_C_cat  <- as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Group"))

    models <- list(
      "A_cont: Clin + Neo (cont)"      = f_A_cont,
      "B_cont: Clin + Neo + APM"       = f_B_cont,
      "C_cont: Clin + Neo * APM"       = f_C_cont,
      "A_cat : Clin + Neo (bin)"       = f_A_cat,
      "B_cat : Clin + Neo + APM (bin)" = f_B_cat,
      "C_cat : Clin + 4-Group"         = f_C_cat
    )

    fits <- lapply(models, function(f) coxph(f, data = df_in))
    boots <- lapply(models, function(f) boot_cindex_cox(f, df_in, B = 200, seed = 2026))

    lrt_p <- c(
      NA,
      anova(fits[[1]], fits[[2]], test = "Chisq")[2, "Pr(>|Chi|)"],
      anova(fits[[1]], fits[[3]], test = "Chisq")[2, "Pr(>|Chi|)"],
      NA,
      anova(fits[[4]], fits[[5]], test = "Chisq")[2, "Pr(>|Chi|)"],
      anova(fits[[4]], fits[[6]], test = "Chisq")[2, "Pr(>|Chi|)"]
    )

    res_tbl <- tibble(
      Model        = names(models),
      Apparent_C   = sapply(boots, `[[`, "Apparent_C"),
      Delta_C_App  = round(c(0, boots[[2]]$Apparent_C - boots[[1]]$Apparent_C, boots[[3]]$Apparent_C - boots[[1]]$Apparent_C,
                             0, boots[[5]]$Apparent_C - boots[[4]]$Apparent_C, boots[[6]]$Apparent_C - boots[[4]]$Apparent_C), 4),
      Boot_Corr_C  = sapply(boots, `[[`, "Corrected_C"),
      Delta_C_Corr = round(c(0, boots[[2]]$Corrected_C - boots[[1]]$Corrected_C, boots[[3]]$Corrected_C - boots[[1]]$Corrected_C,
                             0, boots[[5]]$Corrected_C - boots[[4]]$Corrected_C, boots[[6]]$Corrected_C - boots[[4]]$Corrected_C), 4),
      AIC          = round(sapply(fits, AIC), 2),
      LRT_vs_A_P   = signif(lrt_p, 3)
    )
    print(as.data.frame(res_tbl), row.names = FALSE)
  }

  run_inc_suite(mv_cc6, "Complete-Case Clinical (ECOG+Sex+Met+Plat)", "ECOG + Sex + Met_Status + Platinum")
  run_inc_suite(mv_cc6, "Complete-Case Full (Clin+IC+ImmunePheno)", "ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno")
  run_inc_suite(imv_missind, "All n=245 Missing-Indicator Clinical", "ECOG_u + Sex + Met_Status_u + Platinum")

  # [1.6] Primary Tumor Site Breakdown & Bladder-Only Sensitivity in IMvigor210
  cat("\n[1.6] IMvigor210 Primary Tumor Site Breakdown & Bladder-Only Sensitivity:\n")
  print(table(imv_df$Tissue_Site, useNA = "ifany"))
  bl_df <- imv_df %>% filter(str_detect(tolower(Tissue_Site), "bladder"))
  if (nrow(bl_df) > 20) {
    cat(sprintf("  Bladder-only subset: n = %d (events = %d)\n", nrow(bl_df), sum(bl_df$censOS == 1)))
    cat("  Bladder-only Overall Log-Rank P =", signif(get_lr_pval(Surv(os, censOS) ~ Group, bl_df), 4), "\n")
    print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Group, data = bl_df))), row.names = FALSE)
    bl_cc6 <- bl_df %>% filter(CC_6cov)
    if (nrow(bl_cc6) > 30) {
      cat(sprintf("  Bladder-only Multivariable Cox (n = %d):\n", nrow(bl_cc6)))
      print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno, data = bl_cc6))), row.names = FALSE)
    }
  }
  cat("\n")


  # ============================================================================
  # SECTION 2: TCGA-BLCA CLINICAL COVARIATES (AGE, SEX, STAGE, PURITY) & FIG 1B BH
  # ============================================================================
  cat("========================================================================\n")
  cat("SECTION 2: TCGA-BLCA Clinical Adjustment (Age, Sex, Stage, Purity) & Fig 1B BH\n")
  cat("========================================================================\n\n")

  surv <- read_tsv("TCGA-BLCA.survival.tsv.gz", show_col_types = FALSE)
  expr <- read_tsv("TCGA-BLCA.star_tpm.tsv.gz", show_col_types = FALSE)
  neo  <- read_tsv("TCGA_pMHC_SNV_sampleSummary_MC3_v0.2.8.CONTROLLED_170404.tsv", show_col_types = FALSE)
  cib  <- read_tsv("TCGA.Kallisto.fullIDs.cibersort.relative.tsv", show_col_types = FALSE)

  cat("[2.0] Columns in TCGA-BLCA.survival.tsv.gz:\n")
  print(colnames(surv))

  # Extract APM + immune + stromal genes for purity proxy in TCGA
  expr_clean <- expr %>% mutate(ensg_clean = str_remove(Ensembl_ID, "\\..*"))
  tcga_gene_ids <- c(
    "HLA-A"  = "ENSG00000206503", "HLA-B"  = "ENSG00000234745", "HLA-C"  = "ENSG00000204525",
    "B2M"    = "ENSG00000166710", "TAP1"   = "ENSG00000168394", "TAP2"   = "ENSG00000204267",
    "TAPBP"  = "ENSG00000231925",
    "PTPRC"  = "ENSG00000081237", "CD3D"   = "ENSG00000167286", "CD3E"   = "ENSG00000198851",
    "CD8A"   = "ENSG00000153563", "C1QA"   = "ENSG00000173372", "CD68"   = "ENSG00000129226",
    "FAP"    = "ENSG00000078098", "COL1A1" = "ENSG00000108821", "COL1A2" = "ENSG00000164692",
    "COL3A1" = "ENSG00000168542", "LUM"    = "ENSG00000139329", "DCN"    = "ENSG00000011465",
    "IFNG"   = "ENSG00000111537", "STAT1"  = "ENSG00000115415",
    "CXCL9"  = "ENSG00000138755", "CXCL10" = "ENSG00000169245"
  )

  sub_tcga <- expr_clean %>%
    filter(ensg_clean %in% unname(tcga_gene_ids)) %>%
    mutate(Symbol = names(tcga_gene_ids)[match(ensg_clean, unname(tcga_gene_ids))]) %>%
    select(-Ensembl_ID, -ensg_clean) %>%
    pivot_longer(-Symbol, names_to = "sample_expr", values_to = "val") %>%
    filter(str_sub(sample_expr, 14, 15) == "01") %>%
    mutate(patient_id = str_sub(sample_expr, 1, 12)) %>%
    group_by(patient_id, Symbol) %>%
    summarise(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Symbol, values_from = val)

  p_apm <- intersect(apm_syms, colnames(sub_tcga))
  p_imm <- intersect(immune_syms, colnames(sub_tcga))
  p_str <- intersect(stroma_syms, colnames(sub_tcga))
  p_ifn <- intersect(c("IFNG", "STAT1", "CXCL9", "CXCL10"), colnames(sub_tcga))

  tcga_scores <- sub_tcga %>%
    mutate(
      APM_raw   = rowMeans(across(all_of(p_apm)), na.rm = TRUE),
      TME_proxy = rowMeans(across(all_of(c(p_imm, p_str)), ~ as.numeric(scale(.x))), na.rm = TRUE),
      IFNG_sig  = rowMeans(across(all_of(p_ifn), ~ as.numeric(scale(.x))), na.rm = TRUE)
    ) %>%
    select(patient_id, APM_raw, TME_proxy, IFNG_sig)

  neo_df <- neo %>%
    mutate(patient_id = str_sub(barcode, 1, 12)) %>%
    select(patient_id, Neoantigen = numberOfBindingExpressedPMHC) %>%
    distinct(patient_id, .keep_all = TRUE)

  cib_df <- cib %>%
    filter(CancerType == "BLCA") %>%
    mutate(sample_clean = str_replace_all(SampleID, "\\.", "-"), patient_id = str_sub(sample_clean, 1, 12)) %>%
    filter(str_sub(sample_clean, 14, 15) == "01") %>%
    select(patient_id, CD8_T = T.cells.CD8) %>%
    distinct(patient_id, .keep_all = TRUE)

  surv_df <- surv %>%
    mutate(patient_id = `_PATIENT`) %>%
    select(patient_id, OS, OS.time) %>%
    filter(!is.na(OS), !is.na(OS.time), OS.time > 0) %>%
    distinct(patient_id, .keep_all = TRUE)

  tcga_df <- tcga_scores %>%
    inner_join(neo_df, by = "patient_id") %>%
    inner_join(cib_df, by = "patient_id") %>%
    inner_join(surv_df, by = "patient_id") %>%
    mutate(
      OS_years  = OS.time / 365.25,
      Neo_group = factor(ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
                         levels = c("Low Neo", "High Neo")),
      APM_group = factor(ifelse(APM_raw >= median(APM_raw, na.rm = TRUE), "High APM", "Low APM"),
                         levels = c("Low APM", "High APM")),
      Group = factor(
        paste(Neo_group, APM_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      )
    )

  # [2.1] Fig 1B BH-Adjusted Pairwise Wilcoxon Tests (Critique 6)
  cat("\n[2.1] Fig 1B CIBERSORT CD8+ T-Cell Infiltration — Pairwise Wilcoxon Tests (TCGA, n =", nrow(tcga_df), "):\n")
  cat("  BH-adjusted P-values:\n")
  print(pairwise.wilcox.test(tcga_df$CD8_T, tcga_df$Group, p.adjust.method = "BH"))
  cat("  Unadjusted P-values:\n")
  print(pairwise.wilcox.test(tcga_df$CD8_T, tcga_df$Group, p.adjust.method = "none"))

  # [2.2] Locate or Auto-Download TCGA-BLCA Clinical File (Age, Sex, Stage)
  clin_candidates <- list.files(pattern = "TCGA-BLCA.*(clinical|phenotype).*\\.tsv(\\.gz)?$", ignore.case = TRUE)
  clin_file <- if (length(clin_candidates) > 0) clin_candidates[1] else "TCGA-BLCA.clinical.tsv.gz"

  if (!file.exists(clin_file)) {
    cat("\n[2.2] Local TCGA-BLCA clinical file not found; attempting download from UCSC Xena GDC Hub...\n")
    urls <- c(
      "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BLCA.clinical.tsv.gz",
      "https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BLCA.GDC_phenotype.tsv.gz"
    )
    old_timeout <- getOption("timeout")
    options(timeout = 45)
    for (u in urls) {
      ok <- tryCatch({
        download.file(u, destfile = clin_file, mode = "wb", quiet = TRUE)
        file.exists(clin_file) && file.info(clin_file)$size > 1000
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) {
        cat("  Downloaded successfully from:", u, "\n")
        break
      }
    }
    options(timeout = old_timeout)
  }

  if (file.exists(clin_file) && file.info(clin_file)$size > 1000) {
    clin_raw <- read_tsv(clin_file, show_col_types = FALSE)
    cnames <- colnames(clin_raw)

    # Robust column matching across UCSC Xena GDC clinical / phenotype formats
    id_col <- cnames[str_detect(tolower(cnames), "^sample$|submitter_id\\.samples|^submitter_id$")][1]
    age_col <- cnames[str_detect(tolower(cnames), "age_at_index|age_at_initial_pathologic_diagnosis|age_at_diagnosis")][1]
    sex_col <- cnames[str_detect(tolower(cnames), "gender\\.demographic|^gender$|^sex$")][1]
    stg_col <- cnames[str_detect(tolower(cnames), "ajcc_pathologic_stage|tumor_stage\\.diagnoses|pathologic_stage")][1]

    cat(sprintf("  Matched clinical columns -> ID: %s | Age: %s | Sex: %s | Stage: %s\n", id_col, age_col, sex_col, stg_col))

    clin_clean <- clin_raw %>%
      transmute(
        patient_id = str_sub(as.character(.data[[id_col]]), 1, 12),
        Age_raw    = suppressWarnings(as.numeric(.data[[age_col]])),
        Sex        = tolower(as.character(.data[[sex_col]])),
        Stage_raw  = tolower(as.character(.data[[stg_col]]))
      ) %>%
      mutate(
        # Convert days to years if age_at_diagnosis is stored in days
        Age = ifelse(!is.na(Age_raw) & Age_raw > 120, Age_raw / 365.25, Age_raw),
        Sex = case_when(Sex %in% c("male", "m") ~ "Male", Sex %in% c("female", "f") ~ "Female", TRUE ~ NA_character_),
        Stage_grp = case_when(
          str_detect(Stage_raw, "iv") ~ "Stage IV",
          str_detect(Stage_raw, "iii") ~ "Stage III",
          str_detect(Stage_raw, "ii|i") ~ "Stage I-II",
          TRUE ~ NA_character_
        )
      ) %>%
      filter(!is.na(patient_id)) %>%
      group_by(patient_id) %>%
      summarise(
        Age       = na.omit(Age)[1],
        Sex       = na.omit(Sex)[1],
        Stage_grp = na.omit(Stage_grp)[1],
        .groups   = "drop"
      )

    tcga_clin <- tcga_df %>%
      left_join(clin_clean, by = "patient_id") %>%
      mutate(
        Sex = factor(Sex),
        Stage_grp = factor(Stage_grp, levels = c("Stage I-II", "Stage III", "Stage IV"))
      )

    tcga_mv_df <- tcga_clin %>% filter(!is.na(Age), !is.na(Sex), !is.na(Stage_grp))
    cat(sprintf("\n  TCGA Complete Clinical + Purity Multivariable Model (n = %d, events = %d):\n",
                nrow(tcga_mv_df), sum(tcga_mv_df$OS == 1)))
    cat("  Subgroup counts & events in TCGA multivariable model:\n")
    print(as.data.frame(tcga_mv_df %>% group_by(Group) %>% summarise(n = n(), events = sum(OS == 1))), row.names = FALSE)

    fit_tcga_clin <- coxph(Surv(OS_years, OS) ~ Group + Age + Sex + Stage_grp + TME_proxy, data = tcga_mv_df)
    cat("\n  (a) TCGA Multivariable Cox (Group + Age + Sex + Stage + TME Purity Proxy):\n")
    print(as.data.frame(tidy_cox(fit_tcga_clin)), row.names = FALSE)
    cat("  Proportional Hazards Test (cox.zph):\n")
    print(cox.zph(fit_tcga_clin))

    fit_tcga_clin2 <- coxph(Surv(OS_years, OS) ~ Group + Age + Sex + Stage_grp + TME_proxy + IFNG_sig + CD8_T, data = tcga_mv_df)
    cat("\n  (b) TCGA Multivariable Cox (+ IFN-gamma + CD8_T):\n")
    print(as.data.frame(tidy_cox(fit_tcga_clin2)), row.names = FALSE)
  } else {
    cat("  [Notice] Could not locate or download TCGA-BLCA clinical file automatically.\n")
    cat("  Please download `TCGA-BLCA.clinical.tsv.gz` from UCSC Xena (GDC TCGA-BLCA -> Phenotype)\n")
    cat("  into `D:/bladder cancer/` and re-run this script.\n")
    cat("\n  Running Purity-Proxy-Only sensitivity check on TCGA (n = 398) in the meantime:\n")
    print(as.data.frame(tidy_cox(coxph(Surv(OS_years, OS) ~ Group + TME_proxy + IFNG_sig + CD8_T, data = tcga_df))), row.names = FALSE)
  }
  cat("\n")


  # ============================================================================
  # SECTION 3: TESLA PER-FOLD PATIENT & POSITIVE PEPTIDE COMPOSITION (SEED = 2026)
  # ============================================================================
  cat("========================================================================\n")
  cat("SECTION 3: TESLA Patient-Grouped 5-Fold Composition Table (Seed = 2026)\n")
  cat("========================================================================\n\n")

  raw_tesla <- read_excel("NIHMS1634895-supplement-4.xlsx", sheet = "master-bindings-selected")
  tesla_df <- raw_tesla %>%
    filter(!is.na(VALIDATED), !is.na(PATIENT_ID)) %>%
    mutate(y = as.integer(as.logical(VALIDATED)), PATIENT_ID = as.character(PATIENT_ID))

  set.seed(2026)
  pt_folds <- tesla_df %>%
    group_by(PATIENT_ID) %>%
    summarise(has_pos = as.integer(sum(y) > 0), n_pep = n(), .groups = "drop") %>%
    slice_sample(prop = 1) %>%
    arrange(desc(has_pos), desc(n_pep)) %>%
    mutate(Fold = rep(1:5, length.out = n()))

  tesla_folded <- tesla_df %>% left_join(pt_folds %>% select(PATIENT_ID, Fold), by = "PATIENT_ID")
  fold_tbl <- tesla_folded %>%
    group_by(Fold) %>%
    summarise(
      Patient_IDs = paste(sort(unique(PATIENT_ID)), collapse = ", "),
      N_Patients  = n_distinct(PATIENT_ID),
      N_Peptides  = n(),
      N_Positive  = sum(y == 1),
      Pos_Rate    = sprintf("%.1f%%", mean(y == 1) * 100),
      .groups     = "drop"
    )
  print(as.data.frame(fold_tbl), row.names = FALSE)

  cat("\n========================================================================\n")
  cat("ALL FINAL REVISION CHECKS COMPLETED. Saved to:", report_file, "\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
