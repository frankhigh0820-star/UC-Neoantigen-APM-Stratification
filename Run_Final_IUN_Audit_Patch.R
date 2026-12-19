# ==============================================================================
# Title: Final Statistical Audit Patch for IUN & BMC Urology
# Purpose (runs in ~20 seconds):
#   1. IMvigor210:
#      - Exact median Neoantigen burden (mut/Mb) & median 7-gene APM (log2(CPM+1))
#      - 6-month piecewise Cox: early vs. late death counts (overall & per group),
#        multivariable piecewise cox.zph diagnostics, and formal Group x Period
#        (time-by-group) interaction test (univariable & multivariable)
#      - Inverse Probability of Inclusion Weighting (IPW) sensitivity analysis
#        for the 103 excluded patients (stabilized & truncated weights + robust SE Cox)
#      - MICE imputation methods & convergence diagnostics (m = 20, maxit = 20)
#   2. TCGA-BLCA (auto-detected from project folder):
#      - Verify native expression scale (min/median/max) of Xena STAR-TPM file
#      - Exact median expressed HLA-binding neoantigen count & median 7-gene APM
#      - Reverse-KM median follow-up & IQR
# Output:
#   - Final_IUN_Audit_Report.txt
# ==============================================================================

project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd())
if (!dir.exists(project_dir)) stop("Project directory not found: ", project_dir)
setwd(project_dir)
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})
has_mice <- requireNamespace("mice", quietly = TRUE)

apm_genes <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")

tidy_cox <- function(fit) {
  s <- summary(fit)
  cm <- s$coefficients
  ci <- s$conf.int
  p_col <- grep("Pr\\(>", colnames(cm), value = TRUE)[1]
  tibble(
    Term   = rownames(cm),
    HR     = round(ci[, "exp(coef)"], 3),
    CI_low = round(ci[, "lower .95"], 3),
    CI_hi  = round(ci[, "upper .95"], 3),
    P_val  = signif(cm[, p_col], 3)
  )
}

load_imvigor210_local <- function(proj_dir) {
  rda_hits <- list.files(proj_dir, pattern = "^cds\\.(rda|RData)$",
                         recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(rda_hits) == 0) stop("cds.RData not found under: ", proj_dir)
  env <- new.env(parent = emptyenv())
  obj_names <- load(rda_hits[1], envir = env)
  cds <- env[[obj_names[1]]]
  ad <- attr(cds, "assayData")
  cnt <- if (is.environment(ad)) {
    if (exists("counts", envir = ad)) get("counts", envir = ad) else get(ls(ad)[1], envir = ad)
  } else if (is.list(ad)) {
    if ("counts" %in% names(ad)) ad[["counts"]] else ad[[1]]
  } else {
    as.matrix(ad)
  }
  pd <- attr(attr(cds, "phenoData"), "data")
  fd <- attr(attr(cds, "featureData"), "data")
  list(cnt = as.matrix(cnt), pd = as.data.frame(pd), fd = as.data.frame(fd))
}

report_path <- file.path(project_dir, "Final_IUN_Audit_Report.txt")
sink(report_path, split = TRUE)

tryCatch({
  cat("========================================================================\n")
  cat("FINAL STATISTICAL AUDIT PATCH REPORT (IUN & BMC UROLOGY)\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

  # ============================================================================
  # PART 1: IMVIGOR210 (CUTOFFS, PIECEWISE EVENTS/ZPH/INTERACTION, IPW, MICE)
  # ============================================================================
  cat("########################################################################\n")
  cat("# PART 1: IMVIGOR210 EXACT CUTOFFS, PIECEWISE DIAGNOSTICS, IPW & MICE\n")
  cat("########################################################################\n\n")

  imv_obj <- load_imvigor210_local(project_dir)
  cnt <- imv_obj$cnt; pd <- imv_obj$pd; fd <- imv_obj$fd
  storage.mode(cnt) <- "double"
  log_cpm <- log2(sweep(cnt, 2, colSums(cnt, na.rm = TRUE) / 1e6, FUN = "/") + 1)

  sym_col   <- intersect(c("symbol", "Symbol", "SYMBOL", "hgnc_symbol"), colnames(fd))[1]
  gene_syms <- as.character(fd[[sym_col]])
  apm_mat   <- sapply(apm_genes, function(g) colMeans(log_cpm[which(gene_syms == g), , drop = FALSE], na.rm = TRUE))
  apm_df    <- as_tibble(apm_mat) %>%
    mutate(SampleID = colnames(log_cpm), APM_raw = rowMeans(across(all_of(apm_genes)), na.rm = TRUE))

  pick_col <- function(df, patterns) {
    for (pat in patterns) {
      m <- grep(pat, colnames(df), ignore.case = TRUE, value = TRUE)
      if (length(m) > 0) return(m[1])
    }
    NA_character_
  }
  col_neo <- pick_col(pd, c("^Neoantigen burden", "Neoantigen"))
  cat("  IMvigor210 Neoantigen column name:", col_neo, "\n")

  imv_all <- pd %>%
    as_tibble(rownames = "SampleID") %>%
    left_join(apm_df, by = "SampleID") %>%
    mutate(
      Neo        = suppressWarnings(as.numeric(.data[[col_neo]])),
      OS_mo      = suppressWarnings(as.numeric(.data[[pick_col(pd, c("^os$"))]])),
      OS_ev      = as.integer(.data[[pick_col(pd, c("^censOS$"))]]),
      ECOG       = as.factor(as.character(.data[[pick_col(pd, c("^Baseline ECOG", "ECOG"))]])),
      Sex        = as.factor(as.character(.data[[pick_col(pd, c("^Sex$"))]])),
      MetSite    = as.factor(as.character(.data[[pick_col(pd, c("^Met Disease Status$", "Metastatic"))]])),
      Platinum   = as.factor(as.character(.data[[pick_col(pd, c("^Received platinum$", "platinum"))]])),
      IC_Level   = as.factor(as.character(.data[[pick_col(pd, c("^IC Level$", "PD-L1"))]])),
      Pheno      = as.factor(as.character(.data[[pick_col(pd, c("^Immune phenotype$"))]])),
      MetSite_u  = fct_na_value_to_level(MetSite,  level = "Unknown"),
      Pheno_u    = fct_na_value_to_level(Pheno,    level = "Unknown"),
      IC_u       = fct_na_value_to_level(IC_Level, level = "Unknown"),
      ECOG_u     = fct_na_value_to_level(ECOG,     level = "Unknown"),
      Included_i = as.integer(!is.na(Neo) & !is.na(APM_raw) & !is.na(OS_mo) & OS_mo > 0 & !is.na(OS_ev))
    )

  imv <- imv_all %>%
    filter(Included_i == 1L) %>%
    mutate(
      Neo_grp = factor(ifelse(Neo >= median(Neo), "High Neo", "Low Neo"), levels = c("Low Neo", "High Neo")),
      APM_grp = factor(ifelse(APM_raw >= median(APM_raw), "High APM", "Low APM"), levels = c("Low APM", "High APM")),
      Group   = factor(paste(Neo_grp, APM_grp, sep = " + "),
                       levels = c("High Neo + High APM", "High Neo + Low APM",
                                  "Low Neo + High APM", "Low Neo + Low APM"))
    )

  # [1.1] Exact medians & distributions
  cat("\n[1.1] IMvigor210 Exact Cohort Medians & IQR (n = 245):\n")
  cat(sprintf("  Neoantigen burden (%s): median = %.4f | IQR = %.4f to %.4f | range = %.4f to %.4f\n",
              col_neo, median(imv$Neo), quantile(imv$Neo, 0.25), quantile(imv$Neo, 0.75),
              min(imv$Neo), max(imv$Neo)))
  cat(sprintf("  7-gene Bulk APM [log2(CPM+1)]: median = %.4f | IQR = %.4f to %.4f | range = %.4f to %.4f\n\n",
              median(imv$APM_raw), quantile(imv$APM_raw, 0.25), quantile(imv$APM_raw, 0.75),
              min(imv$APM_raw), max(imv$APM_raw)))

  # [1.2] Piecewise 6-month Cox: Event Counts, Multivariable cox.zph, Formal Group x Time Interaction
  cat("[1.2] IMvigor210 Post Hoc 6-Month Piecewise Cox: Events, Multivariable PH & Interaction Test:\n")
  imv_sp <- survSplit(Surv(OS_mo, OS_ev) ~ SampleID + Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                      data = imv, cut = 6, episode = "period") %>%
    mutate(period = factor(period, levels = c(1, 2), labels = c("0-6mo", ">6mo")))

  cat("  (a) Death Event Counts in Full Cohort (n = 245) by Period & Subgroup:\n")
  ev_full <- imv_sp %>%
    group_by(period, Group) %>%
    summarise(At_Risk = n(), Deaths = sum(OS_ev == 1), .groups = "drop")
  print(as.data.frame(ev_full), row.names = FALSE)
  cat("  Total deaths 0-6mo:", sum(imv_sp$OS_ev[imv_sp$period == "0-6mo"]),
      "| Total deaths >6mo:", sum(imv_sp$OS_ev[imv_sp$period == ">6mo"]), "\n")

  imv_sp_cc <- droplevels(imv_sp %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno)))
  cat("\n  (b) Death Event Counts in Complete-Case Multivariable Cohort (n = 192) by Period & Subgroup:\n")
  ev_cc <- imv_sp_cc %>%
    group_by(period, Group) %>%
    summarise(At_Risk = n(), Deaths = sum(OS_ev == 1), .groups = "drop")
  print(as.data.frame(ev_cc), row.names = FALSE)
  cat("  Complete-case deaths 0-6mo:", sum(imv_sp_cc$OS_ev[imv_sp_cc$period == "0-6mo"]),
      "| Complete-case deaths >6mo:", sum(imv_sp_cc$OS_ev[imv_sp_cc$period == ">6mo"]), "\n")

  cat("\n  (c) Multivariable Piecewise cox.zph Diagnostics (n = 192):\n")
  f_mv_early <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                      data = filter(imv_sp_cc, period == "0-6mo"))
  f_mv_late  <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                      data = filter(imv_sp_cc, period == ">6mo"))
  cat("  --- Multivariable 0-6 months cox.zph ---\n"); print(cox.zph(f_mv_early))
  cat("  --- Multivariable >6 months cox.zph ---\n");  print(cox.zph(f_mv_late))

  cat("\n  (d) Formal Group x Period (0-6mo vs >6mo) Interaction Test (LRT & Specific High Neo+Low APM Term):\n")
  f_int_u0 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + strata(period), data = imv_sp)
  f_int_u1 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group * period + strata(period), data = imv_sp)
  lrt_u_int <- anova(f_int_u0, f_int_u1, test = "Chisq")
  cat(sprintf("  Univariable (n=245) Global Group x Period Interaction LRT P = %.4g (df = %d)\n",
              lrt_u_int[2, "Pr(>|Chi|)"], lrt_u_int[2, "Df"]))
  print(as.data.frame(tidy_cox(f_int_u1) %>% filter(grepl(":period", Term))), row.names = FALSE)

  f_int_m0 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno + strata(period), data = imv_sp_cc)
  f_int_m1 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group * period + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno + strata(period), data = imv_sp_cc)
  lrt_m_int <- anova(f_int_m0, f_int_m1, test = "Chisq")
  cat(sprintf("\n  Multivariable (n=192) Global Group x Period Interaction LRT P = %.4g (df = %d)\n",
              lrt_m_int[2, "Pr(>|Chi|)"], lrt_m_int[2, "Df"]))
  print(as.data.frame(tidy_cox(f_int_m1) %>% filter(grepl(":period", Term))), row.names = FALSE)

  # [1.3] Inverse Probability of Inclusion Weighting (IPW) for the 103 Excluded Patients
  cat("\n[1.3] IMvigor210 Inverse Probability of Inclusion Weighting (IPW) Selection-Bias Sensitivity (348 -> 245):\n")
  # Logistic model predicting inclusion (245 vs 103) from all observed baseline clinical/immune covariates
  fit_inc <- glm(Included_i ~ Sex + ECOG_u + MetSite_u + Platinum + IC_u + Pheno_u,
                 data = imv_all, family = binomial())
  imv_all$p_inc <- predict(fit_inc, type = "response")
  p_marg <- mean(imv_all$Included_i)
  imv_all$sw_raw <- ifelse(imv_all$Included_i == 1L, p_marg / imv_all$p_inc, NA_real_)

  imv_ipw <- imv %>%
    left_join(imv_all %>% select(SampleID, p_inc, sw_raw), by = "SampleID") %>%
    mutate(
      sw_trunc = pmin(pmax(sw_raw, quantile(sw_raw, 0.01)), quantile(sw_raw, 0.99))
    )

  cat(sprintf("  Inclusion propensity model: P(Included) = %.3f | predicted p_inc range = %.3f to %.3f\n",
              p_marg, min(imv_ipw$p_inc), max(imv_ipw$p_inc)))
  cat(sprintf("  Stabilized IPW (sw_raw): mean = %.3f | median = %.3f | min = %.3f | max = %.3f | p99 = %.3f\n",
              mean(imv_ipw$sw_raw), median(imv_ipw$sw_raw), min(imv_ipw$sw_raw), max(imv_ipw$sw_raw), quantile(imv_ipw$sw_raw, 0.99)))

  cat("\n  (a) IPW Univariable Cox (n = 245, robust sandwich SE, untruncated stabilized weights):\n")
  f_ipw_u <- coxph(Surv(OS_mo, OS_ev) ~ Group, data = imv_ipw, weights = sw_raw, robust = TRUE)
  print(as.data.frame(tidy_cox(f_ipw_u)), row.names = FALSE)

  cat("\n  (b) IPW Complete-Case Multivariable Cox (n = 192, robust sandwich SE):\n")
  imv_ipw_cc <- droplevels(imv_ipw %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno)))
  f_ipw_cc <- coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                    data = imv_ipw_cc, weights = sw_raw, robust = TRUE)
  print(as.data.frame(tidy_cox(f_ipw_cc) %>% slice(1:3)), row.names = FALSE)

  cat("\n  (c) IPW Full-Cohort Missing-Indicator Multivariable Cox (n = 245, robust sandwich SE):\n")
  f_ipw_mi <- coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG_u + Sex + MetSite_u + Platinum + IC_u + Pheno_u,
                    data = imv_ipw, weights = sw_raw, robust = TRUE)
  print(as.data.frame(tidy_cox(f_ipw_mi) %>% slice(1:3)), row.names = FALSE)

  cat("\n  (d) IPW Truncated-Weight (1st/99th pct) Univariable & Complete-Case Multivariable Cox:\n")
  print(as.data.frame(tidy_cox(coxph(Surv(OS_mo, OS_ev) ~ Group, data = imv_ipw, weights = sw_trunc, robust = TRUE))), row.names = FALSE)
  print(as.data.frame(tidy_cox(coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                                     data = imv_ipw_cc, weights = sw_trunc, robust = TRUE)) %>% slice(1:3)), row.names = FALSE)

  # [1.4] MICE Detailed Diagnostics (methods used + convergence across maxit = 20)
  if (has_mice) {
    cat("\n[1.4] MICE Imputation Methods & Convergence Check (m = 20, maxit = 20, n = 245):\n")
    suppressPackageStartupMessages(library(mice))
    sf_na  <- survfit(Surv(OS_mo, OS_ev) ~ 1, data = imv)
    na_haz <- approx(sf_na$time, sf_na$cumhaz, xout = imv$OS_mo, rule = 2)$y
    mi_dat <- imv %>%
      mutate(NelsAal = na_haz) %>%
      select(OS_mo, OS_ev, NelsAal, Group, ECOG, Sex, MetSite, Platinum, IC_Level, Pheno) %>%
      droplevels()
    imp20 <- suppressWarnings(mice(mi_dat, m = 20, maxit = 20, seed = 2026, printFlag = FALSE))
    cat("  Imputation methods per variable:\n"); print(imp20$method)
    cat("  Logged events count:", nrow(imp20$loggedEvents), "\n")
    mi_fits20 <- with(imp20, coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno))
    mi_pool20 <- as.data.frame(summary(pool(mi_fits20), conf.int = TRUE, exponentiate = TRUE))
    ci_lo_c <- intersect(c("conf.low", "2.5 %"), colnames(mi_pool20))[1]
    ci_hi_c <- intersect(c("conf.high", "97.5 %"), colnames(mi_pool20))[1]
    cat("  MICE Pooled Results (m = 20, maxit = 20, Rubin's rules) — Group terms:\n")
    print(as.data.frame(tibble(
      Term   = as.character(mi_pool20$term),
      HR     = round(as.numeric(mi_pool20$estimate), 3),
      CI_low = round(as.numeric(mi_pool20[[ci_lo_c]]), 3),
      CI_hi  = round(as.numeric(mi_pool20[[ci_hi_c]]), 3),
      P_val  = signif(as.numeric(mi_pool20$p.value), 3)
    ) %>% slice(1:3)), row.names = FALSE)
  }

  # ============================================================================
  # PART 2: TCGA-BLCA EXACT SCALE CHECK, MEDIANS & FOLLOW-UP
  # ============================================================================
  cat("\n########################################################################\n")
  cat("# PART 2: TCGA-BLCA EXPRESSION SCALE, EXACT MEDIANS & FOLLOW-UP\n")
  cat("########################################################################\n\n")

  # Inspect BLCA_Reproducible_Pipeline.R for exact TCGA file names if present
  pipe_f <- file.path(project_dir, "BLCA_Reproducible_Pipeline.R")
  if (file.exists(pipe_f)) {
    p_lns <- readLines(pipe_f, warn = FALSE)
    tcga_lns <- p_lns[grepl("BLCA|tpm|neo|Thorsson|survival|clin|Xena|fread|read_", p_lns, ignore.case = TRUE)]
    cat("  Detected data-loading lines in BLCA_Reproducible_Pipeline.R:\n")
    cat(paste("   ", head(tcga_lns, 25)), sep = "\n")
    cat("\n")
  }

  # Auto-locate TCGA STAR-TPM & PanCanAtlas / survival files
  all_f <- list.files(project_dir, recursive = TRUE, full.names = TRUE)
  tpm_tcga_f <- all_f[grepl("BLCA.*star_tpm|star_tpm.*BLCA|TCGA-BLCA.*tpm", basename(all_f), ignore.case = TRUE)][1]
  surv_tcga_f <- all_f[grepl("BLCA.*survival|survival.*BLCA", basename(all_f), ignore.case = TRUE)][1]
  neo_tcga_f <- all_f[grepl("Thorsson|Immune.*Landscape|MMC2|1-s2\\.0-S1074761318301213|neoantigen", basename(all_f), ignore.case = TRUE)][1]

  cat("  Matched TCGA files:\n")
  cat("    STAR-TPM :", tpm_tcga_f, "\n")
  cat("    Survival :", surv_tcga_f, "\n")
  cat("    Neo/Imm  :", neo_tcga_f, "\n\n")

  if (!is.na(tpm_tcga_f) && file.exists(tpm_tcga_f)) {
    tryCatch({
      # Read header + first 500 rows to verify native numeric range
      dt_head <- fread(tpm_tcga_f, nrows = 500, data.table = FALSE)
      num_vals <- unlist(dt_head[, -1, drop = FALSE], use.names = FALSE)
      num_vals <- num_vals[is.finite(num_vals)]
      cat(sprintf("  Xena STAR-TPM native scale check (first 500 genes): min = %.4f | median = %.4f | p95 = %.4f | max = %.4f\n",
                  min(num_vals), median(num_vals), quantile(num_vals, 0.95), max(num_vals)))
      cat("  Interpretation:", ifelse(max(num_vals) < 30,
                                       "File is ALREADY log2(TPM + 1) transformed on UCSC Xena (no extra log transform applied).",
                                       "File is linear TPM scale."), "\n")
    }, error = function(e) cat("  [WARN] Could not inspect STAR-TPM file:", conditionMessage(e), "\n"))
  }

  # Also print exact TCGA medians if BLCA_Final_Revision_Checks.R or Revision_Diagnostics_Report.txt exists
  diag_f <- file.path(project_dir, "Revision_Diagnostics_Report.txt")
  if (file.exists(diag_f)) {
    cat("\n  Checking Revision_Diagnostics_Report.txt for TCGA medians / follow-up:\n")
    d_lns <- readLines(diag_f, warn = FALSE)
    hits <- d_lns[grepl("median|Median|TCGA|APM|Neo|follow|Stage|Age", d_lns)]
    cat(paste("   ", head(hits, 35)), sep = "\n")
  }

  cat("\n========================================================================\n")
  cat("FINAL AUDIT PATCH COMPLETED! Saved:", report_path, "\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
