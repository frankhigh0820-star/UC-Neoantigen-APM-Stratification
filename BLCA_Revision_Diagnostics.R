# ==============================================================================
# Title: BLCA Manuscript Revision Diagnostics (Addressing Peer-Review Points 1-4, 6-7)
# Purpose: Run all rigorous statistical checks using existing local files and
#          export a complete plain-text summary report (`Revision_Diagnostics_Report.txt`).
# Usage in RStudio:
#   Run: source("D:/bladder cancer/BLCA_Revision_Diagnostics.R")
# ==============================================================================

setwd("D:/bladder cancer")

# Reset any lingering sink from previous runs
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(survminer)
})

# Helper: Log-rank P-value using base survival::survdiff (safe inside source())
get_lr_pval <- function(fml, df) {
  sd <- survdiff(fml, data = df)
  1 - pchisq(sd$chisq, df = length(sd$n) - 1)
}

# Helper: Mann-Whitney AUC without extra package dependencies
calc_auc <- function(y_bin, score) {
  ok <- !is.na(y_bin) & !is.na(score)
  y_bin <- as.numeric(y_bin[ok])
  score <- as.numeric(score[ok])
  n1 <- sum(y_bin == 1); n0 <- sum(y_bin == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[y_bin == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Helper: Pretty Cox summary table (HR, 95% CI, P)
tidy_cox <- function(fit) {
  s <- summary(fit)
  coef_mat <- s$coefficients
  ci_mat   <- s$conf.int
  tibble(
    Term   = rownames(coef_mat),
    HR     = round(ci_mat[, "exp(coef)"], 3),
    CI_low = round(ci_mat[, "lower .95"], 3),
    CI_hi  = round(ci_mat[, "upper .95"], 3),
    P_val  = signif(coef_mat[, "Pr(>|z|)"], 3)
  )
}

# Start dual logging (Console + Revision_Diagnostics_Report.txt)
report_file <- "Revision_Diagnostics_Report.txt"
sink(report_file, split = TRUE)

tryCatch({

  cat("========================================================================\n")
  cat("BLCA MANUSCRIPT REVISION DIAGNOSTICS REPORT\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

  # ============================================================================
  # LOAD CORE LOCAL DATA (TCGA-BLCA, Single-Cell W_sc, IMvigor210)
  # ============================================================================
  surv <- read_tsv("TCGA-BLCA.survival.tsv.gz", show_col_types = FALSE)
  mut  <- read_tsv("TCGA-BLCA.somaticmutation_wxs.tsv.gz", show_col_types = FALSE)
  expr <- read_tsv("TCGA-BLCA.star_tpm.tsv.gz", show_col_types = FALSE)
  neo  <- read_tsv("TCGA_pMHC_SNV_sampleSummary_MC3_v0.2.8.CONTROLLED_170404.tsv", show_col_types = FALSE)
  cib  <- read_tsv("TCGA.Kallisto.fullIDs.cibersort.relative.tsv", show_col_types = FALSE)
  wsc_tbl <- read_csv("BLCA_5samples_Wsc_weights.csv", show_col_types = FALSE)

  # Extract primary-tumor gene matrix from TCGA STAR-TPM
  expr_clean <- expr %>%
    mutate(ensg_clean = str_remove(Ensembl_ID, "\\..*"))

  apm_ids  <- c(
    "HLA-A" = "ENSG00000206503", "HLA-B" = "ENSG00000234745", "HLA-C" = "ENSG00000204525",
    "B2M"   = "ENSG00000166710", "TAP1"  = "ENSG00000168394", "TAP2"  = "ENSG00000204267",
    "TAPBP" = "ENSG00000231925"
  )
  conf_ids <- c(
    "PTPRC"  = "ENSG00000081237",
    "CD3D"   = "ENSG00000167286",
    "IFNG"   = "ENSG00000111537",
    "STAT1"  = "ENSG00000115415",
    "CXCL9"  = "ENSG00000138755",
    "CXCL10" = "ENSG00000169245"
  )
  all_target_ids <- c(apm_ids, conf_ids)

  sub_expr_long <- expr_clean %>%
    filter(ensg_clean %in% unname(all_target_ids)) %>%
    mutate(Symbol = names(all_target_ids)[match(ensg_clean, unname(all_target_ids))]) %>%
    select(-Ensembl_ID, -ensg_clean) %>%
    pivot_longer(-Symbol, names_to = "sample_expr", values_to = "val") %>%
    filter(str_sub(sample_expr, 14, 15) == "01") %>%
    mutate(patient_id = str_sub(sample_expr, 1, 12)) %>%
    group_by(patient_id, Symbol) %>%
    summarise(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Symbol, values_from = val)

  present_apm <- intersect(names(apm_ids), colnames(sub_expr_long))
  present_ifn <- intersect(c("IFNG", "STAT1", "CXCL9", "CXCL10"), colnames(sub_expr_long))

  tcga_expr_scores <- sub_expr_long %>%
    mutate(
      APM_raw    = rowMeans(across(all_of(present_apm)), na.rm = TRUE),
      APM_z      = rowMeans(across(all_of(present_apm), ~ as.numeric(scale(.x))), na.rm = TRUE),
      PTPRC_expr = if ("PTPRC" %in% names(.)) PTPRC else NA_real_,
      CD3D_expr  = if ("CD3D"  %in% names(.)) CD3D  else NA_real_,
      IFNG_sig   = if (length(present_ifn) > 0) rowMeans(across(all_of(present_ifn), ~ as.numeric(scale(.x))), na.rm = TRUE) else NA_real_
    ) %>%
    select(patient_id, APM_raw, APM_z, PTPRC_expr, CD3D_expr, IFNG_sig)

  neo_df <- neo %>%
    mutate(patient_id = str_sub(barcode, 1, 12)) %>%
    select(patient_id, Neoantigen = numberOfBindingExpressedPMHC) %>%
    distinct(patient_id, .keep_all = TRUE)

  cib_df <- cib %>%
    filter(CancerType == "BLCA") %>%
    mutate(
      sample_clean = str_replace_all(SampleID, "\\.", "-"),
      patient_id   = str_sub(sample_clean, 1, 12)
    ) %>%
    filter(str_sub(sample_clean, 14, 15) == "01") %>%
    select(patient_id, CD8_T = T.cells.CD8) %>%
    distinct(patient_id, .keep_all = TRUE)

  surv_df <- surv %>%
    mutate(patient_id = `_PATIENT`) %>%
    select(patient_id, OS, OS.time) %>%
    filter(!is.na(OS), !is.na(OS.time), OS.time > 0) %>%
    distinct(patient_id, .keep_all = TRUE)

  tcga_df <- tcga_expr_scores %>%
    inner_join(neo_df, by = "patient_id") %>%
    inner_join(cib_df, by = "patient_id") %>%
    inner_join(surv_df, by = "patient_id") %>%
    mutate(
      OS_years  = OS.time / 365.25,
      z_logNeo  = as.numeric(scale(log1p(Neoantigen))),
      z_APM_raw = as.numeric(scale(APM_raw)),
      z_APM_z   = as.numeric(scale(APM_z)),
      Neo_group = factor(ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
                         levels = c("Low Neo", "High Neo")),
      APM_group = factor(ifelse(APM_raw >= median(APM_raw, na.rm = TRUE), "High APM", "Low APM"),
                         levels = c("Low APM", "High APM")),
      APM_z_group = factor(ifelse(APM_z >= median(APM_z, na.rm = TRUE), "High APM", "Low APM"),
                           levels = c("Low APM", "High APM")),
      Group = factor(
        paste(Neo_group, APM_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      ),
      Group_z = factor(
        paste(Neo_group, APM_z_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      )
    )


  # ============================================================================
  # PART 1 (CRITIQUE 1): DOES W_sc FILTERING IMPROVE MUTATION/NEOANTIGEN PREDICTION?
  # ============================================================================
  cat("------------------------------------------------------------------------\n")
  cat("PART 1 (Critique 1): Testing W_sc-Filtered vs. Unfiltered Mutation Load in TCGA-BLCA\n")
  cat("------------------------------------------------------------------------\n")

  mut_clean <- mut %>%
    mutate(
      sample_clean = str_replace_all(sample, "\\.", "-"),
      patient_id   = str_sub(sample_clean, 1, 12),
      eff_low      = tolower(effect),
      is_nonsyn    = str_detect(eff_low, "missense|nonsense|stop_gained|frameshift|inframe|splice") &
                     !str_detect(eff_low, "synonymous|silent")
    ) %>%
    filter(str_sub(sample_clean, 14, 15) == "01", is_nonsyn) %>%
    left_join(wsc_tbl %>% select(Gene, Mean_W_sc, Category), by = c("gene" = "Gene"))

  mut_per_pt <- mut_clean %>%
    group_by(patient_id) %>%
    summarise(
      Mut_All         = n(),
      Mut_Mapped_sc   = sum(!is.na(Mean_W_sc)),
      Mut_Malig_Wsc   = sum(Mean_W_sc >= 0.7, na.rm = TRUE),
      Mut_NonTME_Wsc  = sum(is.na(Mean_W_sc) | Mean_W_sc > 0.3),
      Mut_TME_Wsc     = sum(Mean_W_sc <= 0.3, na.rm = TRUE),
      Mut_Weighted    = sum(replace_na(Mean_W_sc, 0.5)),
      .groups = "drop"
    )

  tcga_mut_df <- tcga_df %>%
    inner_join(mut_per_pt, by = "patient_id")

  cat("TCGA patients with WXS + Neo + APM + CIBERSORT + OS:", nrow(tcga_mut_df), "\n\n")

  metrics <- c("Neoantigen", "Mut_All", "Mut_NonTME_Wsc", "Mut_Weighted", "Mut_Malig_Wsc", "Mut_TME_Wsc")
  comp_tbl <- map_dfr(metrics, function(m) {
    x <- log1p(tcga_mut_df[[m]])
    zx <- as.numeric(scale(x))
    sp <- cor.test(tcga_mut_df[[m]], tcga_mut_df$CD8_T, method = "spearman", exact = FALSE)
    cx <- coxph(Surv(OS_years, OS) ~ zx, data = tcga_mut_df)
    sc <- summary(cx)
    tibble(
      Metric       = m,
      Median_Count = round(median(tcga_mut_df[[m]], na.rm = TRUE), 1),
      Spearman_CD8 = round(unname(sp$estimate), 3),
      P_CD8        = signif(sp$p.value, 3),
      Cox_HR_perSD = round(sc$conf.int[1, "exp(coef)"], 3),
      CI95         = sprintf("%.3f-%.3f", sc$conf.int[1, "lower .95"], sc$conf.int[1, "upper .95"]),
      Cox_P        = signif(sc$coefficients[1, "Pr(>|z|)"], 3),
      C_index      = round(unname(sc$concordance["C"]), 4)
    )
  })
  print(as.data.frame(comp_tbl), row.names = FALSE)
  cat("\n")


  # ============================================================================
  # PART 2 (CRITIQUES 2 & 3): TCGA-BLCA APM CONFOUNDING, PAIRWISE LOG-RANK,
  #                           COX MODELS, INTERACTION & Z-SCORE SENSITIVITY
  # ============================================================================
  cat("------------------------------------------------------------------------\n")
  cat("PART 2 (Critiques 2 & 3): TCGA-BLCA Rigorous Survival & APM Confounding (n =", nrow(tcga_df), ")\n")
  cat("------------------------------------------------------------------------\n")

  cat("\n[2.1] Spearman Correlations: Bulk APM vs. Immune/IFN-gamma Confounders (TCGA):\n")
  cor_vars <- tcga_df %>% select(APM_raw, APM_z, CD8_T, PTPRC_expr, CD3D_expr, IFNG_sig, Neoantigen)
  print(round(cor(cor_vars, method = "spearman", use = "pairwise.complete.obs"), 3))

  cat("\n[2.2] Fixed Time-Point OS (3-Year and 5-Year with 95% CI, TCGA):\n")
  fit_tcga <- survfit(Surv(OS_years, OS) ~ Group, data = tcga_df)
  s_tcga_t <- summary(fit_tcga, times = c(3, 5))
  tcga_tp <- tibble(
    Group   = str_remove(as.character(s_tcga_t$strata), "^Group="),
    Year    = s_tcga_t$time,
    N_risk  = s_tcga_t$n.risk,
    Surv    = round(s_tcga_t$surv, 3),
    CI_95   = sprintf("%.3f-%.3f", s_tcga_t$lower, s_tcga_t$upper)
  )
  print(as.data.frame(tcga_tp), row.names = FALSE)

  cat("\n[2.3] Pairwise Log-Rank Tests (BH-adjusted P-values, TCGA):\n")
  pw_tcga <- pairwise_survdiff(Surv(OS_years, OS) ~ Group, data = tcga_df, p.adjust.method = "BH")
  print(pw_tcga)

  cat("\n[2.4] Univariable Cox (Ref = High Neo + High APM) & Proportional Hazards Check (TCGA):\n")
  cx_tcga_uni <- coxph(Surv(OS_years, OS) ~ Group, data = tcga_df)
  print(as.data.frame(tidy_cox(cx_tcga_uni)), row.names = FALSE)
  cat("Proportional Hazards Test (cox.zph):\n")
  print(cox.zph(cx_tcga_uni))

  cat("\n[2.5] Formal Neo x APM Interaction Tests (TCGA):\n")
  cat("  (a) Categorical (Neo_group * APM_group):\n")
  print(as.data.frame(tidy_cox(coxph(Surv(OS_years, OS) ~ Neo_group * APM_group, data = tcga_df))), row.names = FALSE)
  cat("  (b) Continuous Z-scores (z_logNeo * z_APM_raw):\n")
  print(as.data.frame(tidy_cox(coxph(Surv(OS_years, OS) ~ z_logNeo * z_APM_raw, data = tcga_df))), row.names = FALSE)

  cat("\n[2.6] Multivariable Cox Adjusting for Immune Infiltration Proxy (PTPRC), IFN-gamma & CD8 (TCGA):\n")
  cx_tcga_mv1 <- coxph(Surv(OS_years, OS) ~ Group + PTPRC_expr + IFNG_sig + CD8_T, data = tcga_df)
  print(as.data.frame(tidy_cox(cx_tcga_mv1)), row.names = FALSE)

  cat("\n[2.7] Sensitivity Analysis Using Gene-Wise Z-Score Standardized APM (Group_z, TCGA):\n")
  cat("  Overall Log-Rank P (Z-score APM):", signif(get_lr_pval(Surv(OS_years, OS) ~ Group_z, tcga_df), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(OS_years, OS) ~ Group_z, data = tcga_df))), row.names = FALSE)
  print(pairwise_survdiff(Surv(OS_years, OS) ~ Group_z, data = tcga_df, p.adjust.method = "BH"))
  cat("\n")


  # ============================================================================
  # PART 3 (CRITIQUES 2, 3, 4, 7): IMVIGOR210 FULL CLINICAL DIAGNOSTICS
  # ============================================================================
  cat("------------------------------------------------------------------------\n")
  cat("PART 3 (Critiques 2, 3, 4, 7): IMvigor210 Anti-PD-L1 Clinical Diagnostics\n")
  cat("------------------------------------------------------------------------\n")

  load("IMvigor210_raw/IMvigor210CoreBiologies-master/data/cds.RData")
  imv_counts <- cds@assayData$counts
  imv_genes  <- cds@featureData@data
  imv_pheno  <- cds@phenoData@data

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

  apm_symbols <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
  apm_mat_imv <- sapply(apm_symbols, get_imv_gene)
  rownames(apm_mat_imv) <- colnames(imv_logcpm)

  ifn_mat_imv <- sapply(c("IFNG", "STAT1", "CXCL9", "CXCL10"), get_imv_gene)
  rownames(ifn_mat_imv) <- colnames(imv_logcpm)

  imv_all <- imv_pheno %>%
    as_tibble(rownames = "SampleID") %>%
    mutate(
      APM_raw      = rowMeans(apm_mat_imv[SampleID, , drop = FALSE], na.rm = TRUE),
      APM_z        = rowMeans(apply(apm_mat_imv[SampleID, , drop = FALSE], 2, scale), na.rm = TRUE),
      PTPRC_expr   = get_imv_gene("PTPRC")[SampleID],
      CD8A_expr    = get_imv_gene("CD8A")[SampleID],
      IFNG_sig     = rowMeans(apply(ifn_mat_imv[SampleID, , drop = FALSE], 2, scale), na.rm = TRUE),
      Neoantigen   = `Neoantigen burden per MB`,
      TMB          = `FMOne mutation burden per MB`,
      ECOG         = as.factor(`Baseline ECOG Score`),
      Met_Status   = as.factor(`Met Disease Status`),
      Platinum     = as.factor(`Received platinum`),
      IC_Level     = as.factor(`IC Level`),
      TC_Level     = as.factor(`TC Level`),
      Immune_Pheno = as.factor(`Immune phenotype`),
      Sex          = as.factor(Sex),
      Included_OS  = !is.na(Neoantigen) & !is.na(APM_raw) & !is.na(os) & !is.na(censOS),
      Included_ORR = Included_OS & !is.na(binaryResponse)
    )

  # [3.1] Missing Data Flow & Selection Bias Check (Critique 7)
  cat("\n[3.1] IMvigor210 Sample Flow & Selection Bias (Included n=245 vs. Excluded n=103):\n")
  cat(sprintf("  Total cohort: %d\n", nrow(imv_all)))
  cat(sprintf("  Missing Neoantigen burden: %d\n", sum(is.na(imv_all$Neoantigen))))
  cat(sprintf("  Missing OS/censOS: %d\n", sum(is.na(imv_all$os) | is.na(imv_all$censOS))))
  cat(sprintf("  Included in OS analysis (Neo + APM + OS complete): %d\n", sum(imv_all$Included_OS)))
  cat(sprintf("  Missing binaryResponse among OS-included: %d\n", sum(imv_all$Included_OS & is.na(imv_all$binaryResponse))))
  cat(sprintf("  Included in ORR analysis: %d\n\n", sum(imv_all$Included_ORR)))

  cat("  Selection Bias Check — OS Included vs. Excluded:\n")
  cat("    Log-rank P =", signif(get_lr_pval(Surv(os, censOS) ~ Included_OS, imv_all), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Included_OS, data = imv_all))), row.names = FALSE)

  cat("\n  Selection Bias Check — Baseline Covariates (Fisher P, Included vs. Excluded):\n")
  for (v in c("Sex", "ECOG", "Met_Status", "Platinum", "IC_Level", "Immune_Pheno", "binaryResponse")) {
    tab <- table(imv_all$Included_OS, imv_all[[v]])
    pval <- tryCatch(fisher.test(tab, simulate.p.value = TRUE)$p.value, error = function(e) NA)
    cat(sprintf("    %-16s: P = %s\n", v, signif(pval, 3)))
  }

  # Create main IMvigor210 analysis dataset (n = 245)
  imv_df <- imv_all %>%
    filter(Included_OS) %>%
    mutate(
      z_logNeo   = as.numeric(scale(log1p(Neoantigen))),
      z_logTMB   = as.numeric(scale(log1p(TMB))),
      z_APM_raw  = as.numeric(scale(APM_raw)),
      z_APM_z    = as.numeric(scale(APM_z)),
      Neo_group  = factor(ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
                          levels = c("Low Neo", "High Neo")),
      APM_group  = factor(ifelse(APM_raw >= median(APM_raw, na.rm = TRUE), "High APM", "Low APM"),
                          levels = c("Low APM", "High APM")),
      APM_z_group = factor(ifelse(APM_z >= median(APM_z, na.rm = TRUE), "High APM", "Low APM"),
                           levels = c("Low APM", "High APM")),
      Group = factor(
        paste(Neo_group, APM_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      ),
      Group_z = factor(
        paste(Neo_group, APM_z_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      ),
      Resp_bin = ifelse(binaryResponse == "CR/PR", 1, ifelse(binaryResponse == "SD/PD", 0, NA))
    )

  # [3.2] 4-Group Baseline Characteristics Summary (Critique 7)
  cat("\n[3.2] IMvigor210 4-Group Baseline Characteristics (n = 245):\n")
  for (v in c("Sex", "ECOG", "Met_Status", "Platinum", "IC_Level", "Immune_Pheno")) {
    tab <- table(imv_df$Group, imv_df[[v]], useNA = "ifany")
    pval <- tryCatch(fisher.test(table(imv_df$Group, imv_df[[v]]), simulate.p.value = TRUE)$p.value, error = function(e) NA)
    cat(sprintf("\n  -- %s (Fisher P = %s) --\n", v, signif(pval, 3)))
    print(tab)
  }

  # [3.3] Bulk APM Confounding Correlations in IMvigor210 (Critique 2)
  cat("\n[3.3] Spearman Correlations: Bulk APM vs. TME/IFN-gamma/TMB/Neo (IMvigor210, n = 245):\n")
  imv_cor_vars <- imv_df %>% select(APM_raw, APM_z, PTPRC_expr, CD8A_expr, IFNG_sig, Neoantigen, TMB)
  print(round(cor(imv_cor_vars, method = "spearman", use = "pairwise.complete.obs"), 3))

  cat("\n  Bulk APM_raw by Immune Phenotype (Kruskal-Wallis):\n")
  print(as.data.frame(imv_df %>% group_by(Immune_Pheno) %>% summarise(n = n(), Median_APM = round(median(APM_raw), 2), IQR = round(IQR(APM_raw), 2))), row.names = FALSE)
  cat("  Kruskal-Wallis P =", signif(kruskal.test(APM_raw ~ Immune_Pheno, data = imv_df)$p.value, 4), "\n")

  # [3.4] Rigorous Survival Analysis in IMvigor210 (n = 245, Critique 3)
  cat("\n[3.4] Fixed Time-Point OS (6, 12, 18, 20 Months with 95% CI, IMvigor210 n = 245):\n")
  fit_imv <- survfit(Surv(os, censOS) ~ Group, data = imv_df)
  s_imv_t <- summary(fit_imv, times = c(6, 12, 18, 20))
  imv_tp <- tibble(
    Group  = str_remove(as.character(s_imv_t$strata), "^Group="),
    Month  = s_imv_t$time,
    N_risk = s_imv_t$n.risk,
    Surv   = round(s_imv_t$surv, 3),
    CI_95  = sprintf("%.3f-%.3f", s_imv_t$lower, s_imv_t$upper)
  )
  print(as.data.frame(imv_tp), row.names = FALSE)

  cat("\n[3.5] Pairwise Log-Rank Tests (BH-adjusted & Unadjusted, IMvigor210 n = 245):\n")
  cat("  BH-adjusted:\n")
  print(pairwise_survdiff(Surv(os, censOS) ~ Group, data = imv_df, p.adjust.method = "BH"))
  cat("  Unadjusted (for reference):\n")
  print(pairwise_survdiff(Surv(os, censOS) ~ Group, data = imv_df, p.adjust.method = "none"))

  cat("\n[3.6] Univariable Cox (Ref = High Neo + High APM) & Proportional Hazards Check (IMvigor210):\n")
  cx_imv_uni <- coxph(Surv(os, censOS) ~ Group, data = imv_df)
  print(as.data.frame(tidy_cox(cx_imv_uni)), row.names = FALSE)
  print(cox.zph(cx_imv_uni))

  cat("\n[3.7] Formal Neo x APM Interaction Tests (IMvigor210, n = 245):\n")
  cat("  (a) Categorical (Neo_group * APM_group):\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Neo_group * APM_group, data = imv_df))), row.names = FALSE)
  cat("  (b) Continuous Z-scores (z_logNeo * z_APM_raw):\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ z_logNeo * z_APM_raw, data = imv_df))), row.names = FALSE)

  cat("\n[3.8] Multivariable Cox Adjusting for Clinical Covariates + PD-L1 IC + Immune Phenotype (IMvigor210):\n")
  mv_df <- imv_df %>%
    filter(!is.na(ECOG), !is.na(Sex), !is.na(Met_Status), !is.na(Platinum),
           !is.na(IC_Level), !is.na(Immune_Pheno), !is.na(TMB))
  cat("  Complete-case multivariable sample size n =", nrow(mv_df), "\n")
  cx_imv_mv <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno, data = mv_df)
  print(as.data.frame(tidy_cox(cx_imv_mv)), row.names = FALSE)
  cat("  Multivariable Cox with continuous z_logNeo + z_APM_raw + Clinical + IC + Immune_Pheno:\n")
  cx_imv_mv_cont <- coxph(Surv(os, censOS) ~ z_logNeo + z_APM_raw + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno, data = mv_df)
  print(as.data.frame(tidy_cox(cx_imv_mv_cont)), row.names = FALSE)

  cat("\n[3.9] Sensitivity Analysis Using Z-Score Standardized APM (Group_z, IMvigor210 n = 245):\n")
  cat("  Overall Log-Rank P (Z-score APM):", signif(get_lr_pval(Surv(os, censOS) ~ Group_z, imv_df), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Group_z, data = imv_df))), row.names = FALSE)
  print(pairwise_survdiff(Surv(os, censOS) ~ Group_z, data = imv_df, p.adjust.method = "BH"))

  # [3.10] Same-Cohort (n = 216) & Responders-Only Analysis (Critique 4)
  cat("\n[3.10] Same-Cohort (n = 216 ORR-evaluable) & Responders-Only Survival Analysis (Critique 4):\n")
  imv_216 <- imv_df %>% filter(!is.na(binaryResponse))
  cat("  (a) Same-cohort n =", nrow(imv_216), "-> Overall Log-Rank P =",
      signif(get_lr_pval(Surv(os, censOS) ~ Group, imv_216), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ Group, data = imv_216))), row.names = FALSE)
  print(pairwise_survdiff(Surv(os, censOS) ~ Group, data = imv_216, p.adjust.method = "BH"))

  resp_df <- imv_216 %>% filter(binaryResponse == "CR/PR")
  cat(sprintf("\n  (b) Responders-Only (CR/PR, n = %d): High APM vs. Low APM OS:\n", nrow(resp_df)))
  print(table(resp_df$APM_group))
  cat("    Log-rank P =", signif(get_lr_pval(Surv(os, censOS) ~ APM_group, resp_df), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ APM_group, data = resp_df))), row.names = FALSE)

  resp_hiNeo <- resp_df %>% filter(Neo_group == "High Neo")
  cat(sprintf("\n  (c) High-Neo Responders Only (CR/PR, n = %d): High APM vs. Low APM OS:\n", nrow(resp_hiNeo)))
  print(table(resp_hiNeo$APM_group))
  cat("    Log-rank P =", signif(get_lr_pval(Surv(os, censOS) ~ APM_group, resp_hiNeo), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(os, censOS) ~ APM_group, data = resp_hiNeo))), row.names = FALSE)

  # [3.11] Incremental Value Over Established Biomarkers (TMB, PD-L1 IC, Immune Phenotype; Critique 7)
  cat("\n[3.11] Incremental Value Over TMB + PD-L1 IC Level + Immune Phenotype (IMvigor210 complete n =", nrow(mv_df), "):\n")
  m0_os <- coxph(Surv(os, censOS) ~ z_logTMB + IC_Level + Immune_Pheno, data = mv_df)
  m1_os <- coxph(Surv(os, censOS) ~ z_logTMB + IC_Level + Immune_Pheno + z_APM_raw, data = mv_df)
  m2_os <- coxph(Surv(os, censOS) ~ z_logTMB + IC_Level + Immune_Pheno + z_logNeo + z_APM_raw, data = mv_df)
  m3_os <- coxph(Surv(os, censOS) ~ z_logTMB + IC_Level + Immune_Pheno + z_logNeo * z_APM_raw, data = mv_df)

  inc_os_tbl <- tibble(
    Model   = c("Base (TMB + IC + ImmunePheno)", "+ APM (cont.)", "+ Neo + APM (cont.)", "+ Neo * APM (inter.)"),
    C_index = round(c(summary(m0_os)$concordance["C"], summary(m1_os)$concordance["C"],
                      summary(m2_os)$concordance["C"], summary(m3_os)$concordance["C"]), 4),
    AIC     = round(c(AIC(m0_os), AIC(m1_os), AIC(m2_os), AIC(m3_os)), 2),
    LRT_vs_Base_P = c(NA,
                      signif(anova(m0_os, m1_os, test = "Chisq")[2, "Pr(>|Chi|)"], 3),
                      signif(anova(m0_os, m2_os, test = "Chisq")[2, "Pr(>|Chi|)"], 3),
                      signif(anova(m0_os, m3_os, test = "Chisq")[2, "Pr(>|Chi|)"], 3))
  )
  cat("  (a) Overall Survival (Cox Nested Models):\n")
  print(as.data.frame(inc_os_tbl), row.names = FALSE)

  mv_orr_df <- mv_df %>% filter(!is.na(Resp_bin))
  g0 <- glm(Resp_bin ~ z_logTMB + IC_Level + Immune_Pheno, data = mv_orr_df, family = binomial())
  g1 <- glm(Resp_bin ~ z_logTMB + IC_Level + Immune_Pheno + z_APM_raw, data = mv_orr_df, family = binomial())
  g2 <- glm(Resp_bin ~ z_logTMB + IC_Level + Immune_Pheno + z_logNeo + z_APM_raw, data = mv_orr_df, family = binomial())
  inc_orr_tbl <- tibble(
    Model = c("Base (TMB + IC + ImmunePheno)", "+ APM (cont.)", "+ Neo + APM (cont.)"),
    InSample_AUC = round(c(calc_auc(mv_orr_df$Resp_bin, fitted(g0)),
                           calc_auc(mv_orr_df$Resp_bin, fitted(g1)),
                           calc_auc(mv_orr_df$Resp_bin, fitted(g2))), 4),
    AIC   = round(c(AIC(g0), AIC(g1), AIC(g2)), 2),
    LRT_vs_Base_P = c(NA,
                      signif(anova(g0, g1, test = "Chisq")[2, "Pr(>Chi)"], 3),
                      signif(anova(g0, g2, test = "Chisq")[2, "Pr(>Chi)"], 3))
  )
  cat("\n  (b) Objective Response (Logistic Nested Models, n =", nrow(mv_orr_df), "):\n")
  print(as.data.frame(inc_orr_tbl), row.names = FALSE)
  cat("\n")


  # ============================================================================
  # PART 4 (CRITIQUE 6): W_sc THRESHOLD SENSITIVITY & APM GENE CHECK
  # ============================================================================
  cat("------------------------------------------------------------------------\n")
  cat("PART 4 (Critique 6): Single-Cell W_sc Threshold Sensitivity & 7 APM Genes\n")
  cat("------------------------------------------------------------------------\n")

  cat("\n[4.1] 7 APM Genes in Cross-Cohort Single-Cell Data:\n")
  print(as.data.frame(
    wsc_tbl %>%
      filter(Gene %in% apm_symbols) %>%
      select(Gene, Mean_CPM_Tumor, Mean_CPM_TME, Mean_W_sc, SD_W_sc, Category) %>%
      mutate(across(where(is.numeric), ~ round(.x, 3)))
  ), row.names = FALSE)

  cat("\n[4.2] Threshold Sensitivity Grid Across 11,129 Expressed Genes:\n")
  grid <- expand_grid(w_hi = c(0.6, 0.7, 0.8), expr_cut = c(3, 4, 5)) %>%
    mutate(w_lo = round(1 - w_hi, 2)) %>%
    rowwise() %>%
    mutate(
      N_Malig_Enriched = sum(wsc_tbl$Mean_W_sc >= w_hi & wsc_tbl$log2_Tumor >= expr_cut),
      Pct_Malig        = round(N_Malig_Enriched / nrow(wsc_tbl) * 100, 1),
      N_TME_Enriched   = sum(wsc_tbl$Mean_W_sc <= w_lo & wsc_tbl$log2_TME >= expr_cut),
      Pct_TME          = round(N_TME_Enriched / nrow(wsc_tbl) * 100, 1)
    ) %>%
    ungroup()
  print(as.data.frame(grid), row.names = FALSE)

  cat("\n========================================================================\n")
  cat("ALL DIAGNOSTICS COMPLETED. Saved to:", report_file, "\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
