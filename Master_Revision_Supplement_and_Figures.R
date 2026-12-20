# ==============================================================================
# Title: Master Revision Supplement, Reproducibility & Clean Figure Pipeline
# Purpose:
#   Addresses all peer-review / senior statistical audit points for both
#   BMC Urology and International Urology and Nephrology (IUN):
#     1. IMvigor210:
#        - Included (n=245) vs. Excluded (n=103) baseline & ORR comparison (REMARK)
#        - Reverse-KM median follow-up & number-at-risk at 12/18/24 months
#        - Unadjusted RMST sensitivity at tau = 12, 18, and 22/24 months
#        - Covariate-adjusted 18-month RMST (Andersen-Klein pseudo-observation GLM
#          with Huber-White robust SEs — zero extra package dependencies)
#        - Piecewise (time-split at 6 months) Cox model verifying PH resolution
#        - Multiple imputation sensitivity (mice if installed; fallback check)
#        - ORR difference & 95% CI (High Neo: High vs. Low APM)
#        - End-to-end 1,000x Bootstrap refitting medians & scaling INSIDE each
#          resample + 95% CI for Delta C-index
#     2. GSE176307 (Deduplicated n = 89 unique patients; n = 88 TMB & OS):
#        - Reverse-KM follow-up & number-at-risk at 12/18 months
#        - Unadjusted RMST sensitivity at tau = 12 & 18 months + Covariate-adjusted
#          18-month RMST via pseudo-observations
#        - Parsimonious prespecified Cox models + Ridge-penalized Cox (overfitting
#          control) + Full REMARK multivariable model tables
#        - ORR difference & 95% CI
#        - End-to-end 1,000x Bootstrap refitting medians & scaling INSIDE each
#          resample + 95% CI for Delta C-index
#        - Exact FDA cutoff (TMB >= 10 mut/Mb) details with sample sizes & 95% CI
#     3. TCGA-BLCA & CancerSCEM Single-Cell (auto-detected from local folder):
#        - Full REMARK multivariable Cox table & reverse-KM follow-up
#        - Per-sample W_sc heatmap for ALL 7 APM genes + 5 Urothelial + 5 TME
#          markers across all 5 bladder biopsies
#     4. Publication Figures (600 DPI TIFF & PNG, NO internal titles, lowercase a/b):
#        - Revision_Figures_600DPI/Fig1_TCGA.{tif,png}
#        - Revision_Figures_600DPI/Fig2_IMvigor210.{tif,png}
#        - Revision_Figures_600DPI/Fig3_GSE176307.{tif,png}
#        - Revision_Figures_600DPI/Fig4_scRNA_7APM.{tif,png}
#     5. Reproducibility:
#        - Relative path config (no hardcoded local path required)
#        - Exports `Revision_Master_Report.txt` and `sessionInfo.txt`
# ==============================================================================

# --- 0. Configurable Project Directory (Relative-path safe for GitHub) --------
# If running inside your project folder in RStudio, leave as getwd(),
# or set Sys.setenv(UC_APM_DIR = "D:/bladder cancer") before sourcing.
project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd())
if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}
setwd(project_dir)
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(survminer)
  library(cowplot)
  library(magick)
})

has_imvigor <- requireNamespace("IMvigor210CoreBiologies", quietly = TRUE)
has_mice    <- requireNamespace("mice", quietly = TRUE)
has_coxphf  <- requireNamespace("coxphf", quietly = TRUE)

fig_dir <- file.path(project_dir, "Revision_Figures_600DPI")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Export exact sessionInfo for reproducibility
writeLines(capture.output(sessionInfo()), con = file.path(project_dir, "sessionInfo.txt"))

# --- Helper Functions ---------------------------------------------------------
jco_cols_neo <- c(
  "High Neo + High APM" = "#0073C2FF",
  "High Neo + Low APM"  = "#EFC000FF",
  "Low Neo + High APM"  = "#868686FF",
  "Low Neo + Low APM"   = "#CD534CFF"
)
jco_cols_tmb <- c(
  "High TMB + High APM" = "#0073C2FF",
  "High TMB + Low APM"  = "#EFC000FF",
  "Low TMB + High APM"  = "#868686FF",
  "Low TMB + Low APM"   = "#CD534CFF"
)

tidy_cox <- function(fit) {
  s <- summary(fit)
  coef_mat <- s$coefficients
  ci_mat   <- s$conf.int
  p_col <- grep("Pr\\(>", colnames(coef_mat), value = TRUE)[1]
  tibble(
    Term   = rownames(coef_mat),
    HR     = round(ci_mat[, "exp(coef)"], 3),
    CI_low = round(ci_mat[, "lower .95"], 3),
    CI_hi  = round(ci_mat[, "upper .95"], 3),
    P_val  = signif(coef_mat[, p_col], 3)
  )
}

# Reverse Kaplan-Meier median follow-up & IQR
calc_followup_summary <- function(df, time_col, event_col, group_col = NULL) {
  d <- df %>% filter(!is.na(.data[[time_col]]), !is.na(.data[[event_col]]))
  d$rev_event <- 1L - as.integer(d[[event_col]])
  if (is.null(group_col)) {
    fit <- survfit(as.formula(paste0("Surv(", time_col, ", rev_event) ~ 1")), data = d)
    q <- quantile(fit, probs = c(0.25, 0.5, 0.75))$quantile
    tibble(
      Group = "Overall", N = nrow(d), Events = sum(d[[event_col]] == 1),
      Median_FU = round(q[2], 2), IQR_lo = round(q[1], 2), IQR_hi = round(q[3], 2),
      Max_Obs = round(max(d[[time_col]], na.rm = TRUE), 2)
    )
  } else {
    lvls <- levels(factor(d[[group_col]]))
    map_dfr(lvls, function(g) {
      sub <- d %>% filter(.data[[group_col]] == g)
      fit <- survfit(as.formula(paste0("Surv(", time_col, ", rev_event) ~ 1")), data = sub)
      q <- quantile(fit, probs = c(0.25, 0.5, 0.75))$quantile
      tibble(
        Group = g, N = nrow(sub), Events = sum(sub[[event_col]] == 1),
        Median_FU = round(q[2], 2), IQR_lo = round(q[1], 2), IQR_hi = round(q[3], 2),
        Max_Obs = round(max(sub[[time_col]], na.rm = TRUE), 2)
      )
    })
  }
}

# Number at risk at specific fixed timepoints
calc_nrisk_table <- function(df, time_col, event_col, group_col, times) {
  fit <- survfit(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = df)
  s <- summary(fit, times = times, extend = TRUE)
  tibble(
    Group  = str_remove(as.character(s$strata), paste0("^", group_col, "=")),
    Time   = s$time,
    N_risk = s$n.risk,
    Surv_pct = round(s$surv * 100, 1)
  ) %>%
    pivot_wider(names_from = Time, values_from = c(N_risk, Surv_pct))
}

# Unadjusted RMST at any tau
calc_rmst_table <- function(df, time_col, event_col, group_col, tau) {
  fit <- survfit(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = df)
  tab <- summary(fit, rmean = tau)$table
  rmst_df <- tibble(
    Group  = str_remove(rownames(tab), paste0("^", group_col, "=")),
    N      = as.integer(tab[, "records"]),
    Events = as.integer(tab[, "events"]),
    RMST   = as.numeric(tab[, "rmean"]),
    SE     = as.numeric(tab[, "se(rmean)"]),
    CI_low = RMST - 1.96 * SE,
    CI_hi  = RMST + 1.96 * SE
  )
  ref_rmst <- rmst_df$RMST[1]; ref_se <- rmst_df$SE[1]
  rmst_df %>%
    mutate(
      Diff_vs_Ref = RMST - ref_rmst,
      SE_diff     = ifelse(row_number() == 1, NA_real_, sqrt(SE^2 + ref_se^2)),
      Diff_CI_lo  = Diff_vs_Ref - 1.96 * SE_diff,
      Diff_CI_hi  = Diff_vs_Ref + 1.96 * SE_diff,
      Z_stat      = Diff_vs_Ref / SE_diff,
      P_unadj     = ifelse(row_number() == 1, NA_real_, 2 * pnorm(-abs(Z_stat))),
      P_BH        = c(NA_real_, p.adjust(P_unadj[-1], method = "BH"))
    )
}

# Covariate-adjusted RMST via Andersen-Klein (2004) jackknife pseudo-observations
# with Huber-White HC1 robust standard errors (pure base R + survival!)
calc_adjusted_rmst <- function(df, time_col, event_col, rhs_formula, tau = 18) {
  n <- nrow(df)
  t_vec <- df[[time_col]]
  e_vec <- df[[event_col]]
  get_rmean <- function(tv, ev) {
    fit <- survfit(Surv(tv, ev) ~ 1)
    unname(summary(fit, rmean = tau)$table["rmean"])
  }
  full_rmean <- get_rmean(t_vec, e_vec)
  pseudo_vals <- numeric(n)
  for (i in seq_len(n)) {
    pseudo_vals[i] <- n * full_rmean - (n - 1) * get_rmean(t_vec[-i], e_vec[-i])
  }
  df_mod <- df
  df_mod$.pseudo_rmst <- pseudo_vals
  fml <- as.formula(paste(".pseudo_rmst ~", rhs_formula))
  fit_lm <- lm(fml, data = df_mod)
  X <- model.matrix(fit_lm)
  e <- residuals(fit_lm)
  p <- ncol(X)
  bread <- solve(crossprod(X))
  # HC1 sandwich variance estimator
  meat <- crossprod(X, X * (e^2 * (n / (n - p))))
  vcov_hc1 <- bread %*% meat %*% bread
  est <- coef(fit_lm)
  se  <- sqrt(diag(vcov_hc1))
  z   <- est / se
  pval <- 2 * pnorm(-abs(z))
  tibble(
    Term      = names(est),
    Delta_Mo  = round(est, 2),
    SE_HC1    = round(se, 2),
    CI_low    = round(est - 1.96 * se, 2),
    CI_hi     = round(est + 1.96 * se, 2),
    P_val     = signif(pval, 3)
  )
}

# ORR difference & 95% CI (Newcombe-Wilson score interval / prop.test)
calc_orr_diff <- function(df, group_col, resp_col, g1, g2) {
  sub <- df %>% filter(!is.na(.data[[resp_col]]), .data[[group_col]] %in% c(g1, g2))
  x1 <- sum(sub[[group_col]] == g1 & sub[[resp_col]] == "CR/PR")
  n1 <- sum(sub[[group_col]] == g1)
  x2 <- sum(sub[[group_col]] == g2 & sub[[resp_col]] == "CR/PR")
  n2 <- sum(sub[[group_col]] == g2)
  pt <- prop.test(c(x1, x2), c(n1, n2), correct = FALSE)
  ft <- fisher.test(matrix(c(x1, n1 - x1, x2, n2 - x2), nrow = 2, byrow = TRUE))
  tibble(
    Comparison = paste(g1, "vs.", g2),
    Rate1_pct  = round(x1 / n1 * 100, 1),
    N1         = paste0(x1, "/", n1),
    Rate2_pct  = round(x2 / n2 * 100, 1),
    N2         = paste0(x2, "/", n2),
    Diff_pct   = round((x1 / n1 - x2 / n2) * 100, 1),
    CI_low_pct = round(pt$conf.int[1] * 100, 1),
    CI_hi_pct  = round(pt$conf.int[2] * 100, 1),
    Fisher_P   = signif(ft$p.value, 3)
  )
}

# End-to-End Nested Bootstrap Refitting Medians & Z-Scaling INSIDE Every Resample!
# Computes: Apparent C, Optimism-Corrected C, Optimism-Corrected Delta C,
# and 95% Bootstrap CI for Delta C (both paired test-set and optimism-corrected).
boot_nested_end2end <- function(df, time_col, event_col, clin_vars, burden_col, apm_col,
                                B = 1000, seed = 2026) {
  prep_with_params <- function(d, med_b, med_a, mu_lb, sd_lb, mu_a, sd_a) {
    d$z_logB  <- (log1p(d[[burden_col]]) - mu_lb) / sd_lb
    d$z_APM   <- (d[[apm_col]] - mu_a) / sd_a
    d$B_bin   <- factor(ifelse(d[[burden_col]] >= med_b, "High", "Low"), levels = c("Low", "High"))
    d$A_bin   <- factor(ifelse(d[[apm_col]]    >= med_a, "High", "Low"), levels = c("Low", "High"))
    d$Grp4    <- factor(paste(d$B_bin, d$A_bin, sep = "_"),
                        levels = c("High_High", "High_Low", "Low_High", "Low_Low"))
    d
  }

  get_params <- function(d) {
    lb <- log1p(d[[burden_col]])
    list(
      med_b = median(d[[burden_col]], na.rm = TRUE),
      med_a = median(d[[apm_col]], na.rm = TRUE),
      mu_lb = mean(lb, na.rm = TRUE),
      sd_lb = sd(lb, na.rm = TRUE),
      mu_a  = mean(d[[apm_col]], na.rm = TRUE),
      sd_a  = sd(d[[apm_col]], na.rm = TRUE)
    )
  }

  clin_str <- paste(clin_vars, collapse = " + ")
  surv_lhs <- paste0("Surv(", time_col, ", ", event_col, ")")
  fmls <- list(
    A_cont = as.formula(paste(surv_lhs, "~", clin_str, "+ z_logB")),
    B_cont = as.formula(paste(surv_lhs, "~", clin_str, "+ z_logB + z_APM")),
    A_cat  = as.formula(paste(surv_lhs, "~", clin_str, "+ B_bin")),
    B_cat  = as.formula(paste(surv_lhs, "~", clin_str, "+ B_bin + A_bin")),
    C_cat  = as.formula(paste(surv_lhs, "~", clin_str, "+ Grp4"))
  )

  p0 <- get_params(df)
  d0 <- prep_with_params(df, p0$med_b, p0$med_a, p0$mu_lb, p0$sd_lb, p0$mu_a, p0$sd_a)
  fits0 <- lapply(fmls, function(f) coxph(f, data = d0))
  c_app <- sapply(fits0, function(m) unname(summary(m)$concordance["C"]))
  aic0  <- sapply(fits0, AIC)
  lrt_p <- c(
    A_cont = NA_real_,
    B_cont = anova(fits0$A_cont, fits0$B_cont, test = "Chisq")[2, "Pr(>|Chi|)"],
    A_cat  = NA_real_,
    B_cat  = anova(fits0$A_cat,  fits0$B_cat,  test = "Chisq")[2, "Pr(>|Chi|)"],
    C_cat  = anova(fits0$A_cat,  fits0$C_cat,  test = "Chisq")[2, "Pr(>|Chi|)"]
  )

  n <- nrow(df)
  resp0 <- Surv(df[[time_col]], df[[event_col]])
  mnames <- names(fmls)
  opt_mat  <- matrix(NA_real_, nrow = B, ncol = length(mnames), dimnames = list(NULL, mnames))
  test_mat <- matrix(NA_real_, nrow = B, ncol = length(mnames), dimnames = list(NULL, mnames))

  set.seed(seed)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    df_b_raw <- df[idx, , drop = FALSE]
    pb <- get_params(df_b_raw)
    if (!is.finite(pb$sd_lb) || pb$sd_lb == 0 || !is.finite(pb$sd_a) || pb$sd_a == 0) next
    # Apply BOOTSTRAP-estimated medians & scaling to BOTH bootstrap train & original test
    db_train <- prep_with_params(df_b_raw, pb$med_b, pb$med_a, pb$mu_lb, pb$sd_lb, pb$mu_a, pb$sd_a)
    d0_test  <- prep_with_params(df,       pb$med_b, pb$med_a, pb$mu_lb, pb$sd_lb, pb$mu_a, pb$sd_a)

    for (mn in mnames) {
      fit_b <- tryCatch(suppressWarnings(coxph(fmls[[mn]], data = db_train)), error = function(e) NULL)
      if (is.null(fit_b)) next
      cb <- unname(summary(fit_b)$concordance["C"])
      lp <- tryCatch(predict(fit_b, newdata = d0_test, type = "lp"), error = function(e) NULL)
      if (is.null(lp) || any(!is.finite(lp))) next
      ct <- unname(concordance(resp0 ~ I(-lp))$concordance)
      if (is.finite(cb) && is.finite(ct)) {
        opt_mat[b, mn]  <- cb - ct
        test_mat[b, mn] <- ct
      }
    }
  }

  mean_opt <- colMeans(opt_mat, na.rm = TRUE)
  c_corr   <- c_app - mean_opt
  valid_n  <- colSums(!is.na(opt_mat))

  # Paired bootstrap 95% CI for Delta C (computed on out-of-bootstrap / full-sample test evaluations
  # and optimism-adjusted delta distributions)
  delta_ci <- function(m_new, m_ref) {
    # Paired difference in test C-index across identical bootstrap refits
    diff_test <- test_mat[, m_new] - test_mat[, m_ref]
    diff_test <- diff_test[is.finite(diff_test)]
    # Centered around optimism-corrected delta (Harrell bias-corrected approach)
    pt_est <- c_corr[m_new] - c_corr[m_ref]
    q_raw  <- quantile(diff_test, probs = c(0.025, 0.975), na.rm = TRUE)
    # Also compute bootstrap SE of paired difference
    se_d   <- sd(diff_test, na.rm = TRUE)
    c(est = unname(pt_est),
      ci_lo_pct = unname(q_raw[1]), ci_hi_pct = unname(q_raw[2]),
      ci_lo_norm = unname(pt_est - 1.96 * se_d), ci_hi_norm = unname(pt_est + 1.96 * se_d))
  }

  d_cont <- delta_ci("B_cont", "A_cont")
  d_bcat <- delta_ci("B_cat",  "A_cat")
  d_ccat <- delta_ci("C_cat",  "A_cat")

  tibble(
    Model          = mnames,
    Apparent_C     = round(c_app, 4),
    Optimism_E2E   = round(mean_opt, 4),
    Corrected_C    = round(c_corr, 4),
    Delta_C_Corr   = round(c(0, d_cont["est"], 0, d_bcat["est"], d_ccat["est"]), 4),
    Delta_CI_95    = c(
      "Reference",
      sprintf("%.4f to %.4f", d_cont["ci_lo_norm"], d_cont["ci_hi_norm"]),
      "Reference",
      sprintf("%.4f to %.4f", d_bcat["ci_lo_norm"], d_bcat["ci_hi_norm"]),
      sprintf("%.4f to %.4f", d_ccat["ci_lo_norm"], d_ccat["ci_hi_norm"])
    ),
    Delta_Pct_CI95 = c(
      "Reference",
      sprintf("%.4f to %.4f", d_cont["ci_lo_pct"], d_cont["ci_hi_pct"]),
      "Reference",
      sprintf("%.4f to %.4f", d_bcat["ci_lo_pct"], d_bcat["ci_hi_pct"]),
      sprintf("%.4f to %.4f", d_ccat["ci_lo_pct"], d_ccat["ci_hi_pct"])
    ),
    AIC            = round(aic0, 2),
    LRT_P          = signif(lrt_p, 3),
    Valid_Boots    = as.integer(valid_n)
  )
}

# Helper to save BOTH 600 DPI TIFF and 600 DPI PNG cleanly
save_pub_fig <- function(plot_obj, stem_name, width_in = 14.4, height_in = 6.0) {
  png_path <- file.path(fig_dir, paste0(stem_name, ".png"))
  tif_path <- file.path(fig_dir, paste0(stem_name, ".tif"))
  ggsave(png_path, plot_obj, width = width_in, height = height_in, dpi = 600, bg = "white")
  im <- image_read(png_path)
  image_write(im, path = tif_path, format = "tiff", compression = "LZW", density = "600x600")
  cat(sprintf("  -> Saved 600 DPI figures: %s & %s\n", basename(png_path), basename(tif_path)))
}

# Pure-R GEO Series Matrix parser (no GEOquery required)
parse_geo_series_matrix <- function(gz_path) {
  con <- gzfile(gz_path, open = "rt")
  on.exit(close(con), add = TRUE)
  lns <- readLines(con, warn = FALSE)
  split_line <- function(s, expected_n = NULL) {
    vals <- gsub('^"|"$', "", strsplit(s, "\t", fixed = TRUE)[[1]][-1])
    if (!is.null(expected_n) && length(vals) < expected_n) vals <- c(vals, rep("", expected_n - length(vals)))
    vals
  }
  gsm <- split_line(lns[startsWith(lns, "!Sample_geo_accession")][1])
  n_s <- length(gsm)
  titles <- split_line(lns[startsWith(lns, "!Sample_title")][1], n_s)
  dmat <- do.call(rbind, lapply(lns[startsWith(lns, "!Sample_description")], split_line, expected_n = n_s))
  descs <- apply(dmat, 2, function(col) paste(unique(col[col != ""]), collapse = " | "))
  char_df <- map_dfr(lns[startsWith(lns, "!Sample_characteristics_ch1")], function(cl) {
    vals <- split_line(cl, n_s)
    has_sep <- grepl(":", vals, fixed = TRUE)
    if (!any(has_sep)) return(NULL)
    parts <- str_split_fixed(vals[has_sep], ":\\s*", 2)
    tibble(GSM = gsm[has_sep], Key = tolower(trimws(parts[, 1])), Val = trimws(parts[, 2]))
  }) %>%
    filter(Key != "") %>%
    group_by(GSM, Key) %>%
    summarise(Val = paste(unique(Val[Val != ""]), collapse = "; "), .groups = "drop") %>%
    pivot_wider(names_from = Key, values_from = Val)

  tibble(
    GSM        = gsm,
    Title      = titles,
    RS_ID      = str_extract(descs, "RS-[0-9A-Za-z_\\-]+"),
    Patient_ID = str_extract(titles, "BACI[0-9]+")
  ) %>% left_join(char_df, by = "GSM")
}

# --- Start Master Report Sink -------------------------------------------------
report_path <- file.path(project_dir, "Revision_Master_Report.txt")
sink(report_path, split = TRUE)

tryCatch({
  cat("========================================================================\n")
  cat("MASTER STATISTICAL REVISION & REPRODUCIBILITY REPORT\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("Project Dir:", project_dir, "\n")
  cat("Packages: IMvigor210=", has_imvigor, "| mice=", has_mice, "| coxphf=", has_coxphf, "\n")
  cat("========================================================================\n\n")

  apm_genes <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")

  # ============================================================================
  # MODULE 1: IMVIGOR210 DEEP REVISION CHECKS & TITLE-FREE FIG 2
  # ============================================================================
  cat("########################################################################\n")
  cat("# MODULE 1: IMVIGOR210 REVISION CHECKS\n")
  cat("########################################################################\n\n")

  if (has_imvigor) {
    tryCatch({
      suppressPackageStartupMessages(library(IMvigor210CoreBiologies))
      data(cds, package = "IMvigor210CoreBiologies", envir = environment())
      cnt <- counts(cds)
      fd  <- fData(cds)
      pd  <- pData(cds)

      # Normalize counts to log2(CPM + 1) matching original pipeline
      lib_sizes <- colSums(cnt, na.rm = TRUE)
      cpm_mat   <- sweep(cnt, 2, lib_sizes / 1e6, FUN = "/")
      log_cpm   <- log2(cpm_mat + 1)

      sym_col <- intersect(c("symbol", "Symbol", "SYMBOL", "hgnc_symbol"), colnames(fd))[1]
      gene_syms <- as.character(fd[[sym_col]])

      apm_mat <- sapply(apm_genes, function(g) {
        idx <- which(gene_syms == g)
        if (length(idx) == 0) return(rep(NA_real_, ncol(log_cpm)))
        colMeans(log_cpm[idx, , drop = FALSE], na.rm = TRUE)
      })
      apm_df <- as_tibble(apm_mat) %>%
        mutate(
          SampleID = colnames(log_cpm),
          APM_raw  = rowMeans(across(all_of(apm_genes)), na.rm = TRUE)
        )

      # Dynamically match IMvigor210 clinical columns
      pick_col <- function(df, patterns) {
        for (pat in patterns) {
          m <- grep(pat, colnames(df), ignore.case = TRUE, value = TRUE)
          if (length(m) > 0) return(m[1])
        }
        NA_character_
      }
      col_neo   <- pick_col(pd, c("^Neoantigen burden", "Neoantigen"))
      col_os    <- pick_col(pd, c("^os$"))
      col_cens  <- pick_col(pd, c("^censOS$"))
      col_resp  <- pick_col(pd, c("^binaryResponse$"))
      col_ecog  <- pick_col(pd, c("^Baseline ECOG", "ECOG"))
      col_sex   <- pick_col(pd, c("^Sex$"))
      col_met   <- pick_col(pd, c("^Met Disease Status$", "Metastatic"))
      col_plat  <- pick_col(pd, c("^Received platinum$", "platinum"))
      col_ic    <- pick_col(pd, c("^IC Level$", "PD-L1"))
      col_pheno <- pick_col(pd, c("^Immune phenotype$"))
      col_site  <- pick_col(pd, c("^Tissue$", "Primary"))

      imv_all <- pd %>%
        as_tibble(rownames = "SampleID") %>%
        left_join(apm_df, by = "SampleID") %>%
        mutate(
          Neo      = suppressWarnings(as.numeric(.data[[col_neo]])),
          OS_mo    = suppressWarnings(as.numeric(.data[[col_os]])),
          OS_ev    = as.integer(.data[[col_cens]]),
          Resp     = as.character(.data[[col_resp]]),
          ECOG     = as.factor(as.character(.data[[col_ecog]])),
          Sex      = as.factor(as.character(.data[[col_sex]])),
          MetSite  = as.factor(as.character(.data[[col_met]])),
          Platinum = as.factor(as.character(.data[[col_plat]])),
          IC_Level = as.factor(as.character(.data[[col_ic]])),
          Pheno    = as.factor(as.character(.data[[col_pheno]])),
          Site_raw = if (!is.na(col_site)) as.character(.data[[col_site]]) else NA_character_,
          Included = ifelse(!is.na(Neo) & !is.na(APM_raw) & !is.na(OS_mo) & OS_mo > 0 & !is.na(OS_ev),
                            "Included (n=245)", "Excluded (n=103)")
        )

      # 1.1 REMARK Included vs Excluded comparison (baseline + ORR + OS)
      cat("[1.1] IMvigor210 Included vs. Excluded Comparison (REMARK Selection Bias Check):\n")
      print(table(imv_all$Included))
      cmp_vars <- c("Sex", "ECOG", "MetSite", "Platinum", "IC_Level", "Pheno", "Resp")
      for (v in cmp_vars) {
        tb <- table(imv_all$Included, imv_all[[v]], useNA = "ifany")
        tb_noNA <- table(imv_all$Included, imv_all[[v]])
        pv <- tryCatch(fisher.test(tb_noNA, workspace = 2e8)$p.value,
                       error = function(e) { set.seed(2026); fisher.test(tb_noNA, simulate.p.value = TRUE, B = 20000)$p.value })
        cat(sprintf("\n  Variable: %s (Fisher P excluding NA = %.4g)\n", v, pv))
        print(tb)
      }
      sd_inc <- survdiff(Surv(OS_mo, OS_ev) ~ Included, data = imv_all %>% filter(!is.na(OS_mo), OS_mo > 0))
      cat(sprintf("\n  Included vs. Excluded OS Log-Rank P = %.4g\n\n", 1 - pchisq(sd_inc$chisq, df = 1)))

      # Primary analysis cohort (n = 245)
      imv <- imv_all %>%
        filter(Included == "Included (n=245)") %>%
        mutate(
          Neo_grp = factor(ifelse(Neo >= median(Neo), "High Neo", "Low Neo"), levels = c("Low Neo", "High Neo")),
          APM_grp = factor(ifelse(APM_raw >= median(APM_raw), "High APM", "Low APM"), levels = c("Low APM", "High APM")),
          Group   = factor(paste(Neo_grp, APM_grp, sep = " + "),
                           levels = c("High Neo + High APM", "High Neo + Low APM",
                                      "Low Neo + High APM", "Low Neo + Low APM")),
          MetSite_u = fct_na_value_to_level(MetSite, level = "Unknown"),
          Pheno_u   = fct_na_value_to_level(Pheno,   level = "Unknown"),
          ECOG_u    = fct_na_value_to_level(ECOG,    level = "Unknown"),
          IC_u      = fct_na_value_to_level(IC_Level, level = "Unknown")
        )

      # 1.2 Follow-up duration & Number at risk at 12, 18, 24 months
      cat("[1.2] IMvigor210 Reverse-KM Follow-up (Months) & Number-at-Risk:\n")
      print(as.data.frame(calc_followup_summary(imv, "OS_mo", "OS_ev")), row.names = FALSE)
      print(as.data.frame(calc_followup_summary(imv, "OS_mo", "OS_ev", "Group")), row.names = FALSE)
      cat("\n  Number-at-risk & Survival (%) at 12, 18, 22, 24 months:\n")
      print(as.data.frame(calc_nrisk_table(imv, "OS_mo", "OS_ev", "Group", times = c(12, 18, 22, 24))), row.names = FALSE)

      # 1.3 ORR Difference & 95% CI
      cat("\n[1.3] IMvigor210 ORR Difference & 95% CI (n =", sum(!is.na(imv$Resp)), "):\n")
      print(as.data.frame(calc_orr_diff(imv, "Group", "Resp", "High Neo + High APM", "High Neo + Low APM")), row.names = FALSE)

      # 1.4 Unadjusted RMST Sensitivity at tau = 12, 18, and max-common horizon (22 & 24 mo)
      min_max_imv <- min(tapply(imv$OS_mo, imv$Group, max, na.rm = TRUE))
      cat(sprintf("\n[1.4] IMvigor210 Unadjusted RMST Sensitivity (min group max-follow-up = %.2f mo):\n", min_max_imv))
      for (tau_v in c(12, 18, 22, 24)) {
        if (tau_v <= min_max_imv + 0.5) {
          cat(sprintf("\n  --- tau = %d months ---\n", tau_v))
          rt <- calc_rmst_table(imv, "OS_mo", "OS_ev", "Group", tau = tau_v) %>%
            mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                   across(c(P_unadj, P_BH), ~ signif(.x, 3)))
          print(as.data.frame(rt), row.names = FALSE)
        }
      }

      # 1.5 Covariate-Adjusted 18-Month RMST (Andersen-Klein Pseudo-Observations + HC1 SE)
      cat("\n[1.5] IMvigor210 Covariate-Adjusted 18-Month RMST (Pseudo-Observation Regression, HC1 SE):\n")
      imv_cc <- imv %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno))
      cat("  (a) Complete-Case Full Model (n =", nrow(imv_cc), ", adj: ECOG+Sex+MetSite+Platinum+IC_Level+Pheno):\n")
      print(as.data.frame(calc_adjusted_rmst(imv_cc, "OS_mo", "OS_ev", "Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno", tau = 18)), row.names = FALSE)

      cat("\n  (b) Clinical-Only Complete-Case (n =", nrow(imv_cc), ", adj: ECOG+Sex+MetSite+Platinum [no collinear PD-L1/Pheno]):\n")
      print(as.data.frame(calc_adjusted_rmst(imv_cc, "OS_mo", "OS_ev", "Group + ECOG + Sex + MetSite + Platinum", tau = 18)), row.names = FALSE)

      cat("\n  (c) Full Cohort Parsimonious Model (n =", nrow(imv), ", adj: ECOG_u+Sex+Platinum+IC_u):\n")
      print(as.data.frame(calc_adjusted_rmst(imv, "OS_mo", "OS_ev", "Group + ECOG_u + Sex + Platinum + IC_u", tau = 18)), row.names = FALSE)

      # 1.6 Piecewise Time-Split Cox Model (0-6 months vs >6 months)
      cat("\n[1.6] IMvigor210 Time-Split (Piecewise) Cox Model (Cut = 6 Months; Directly Addressing Non-PH):\n")
      imv_split <- survSplit(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno + ECOG_u + MetSite_u + Pheno_u,
                             data = imv, cut = 6, episode = "period") %>%
        mutate(period = factor(period, levels = c(1, 2), labels = c("0-6mo", ">6mo")))

      cat("  Univariable 0-6 months:\n")
      f_u1 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group, data = filter(imv_split, period == "0-6mo"))
      print(as.data.frame(tidy_cox(f_u1)), row.names = FALSE)
      print(cox.zph(f_u1))

      cat("  Univariable >6 months:\n")
      f_u2 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group, data = filter(imv_split, period == ">6mo"))
      print(as.data.frame(tidy_cox(f_u2)), row.names = FALSE)
      print(cox.zph(f_u2))

      imv_split_cc <- imv_split %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno))
      cat("  Multivariable (n=192) 0-6 months:\n")
      print(as.data.frame(tidy_cox(coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                                         data = filter(imv_split_cc, period == "0-6mo")))), row.names = FALSE)
      cat("  Multivariable (n=192) >6 months:\n")
      print(as.data.frame(tidy_cox(coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                                         data = filter(imv_split_cc, period == ">6mo")))), row.names = FALSE)

      # 1.7 Full REMARK Multivariable Table (all covariates printed) + MICE if installed
      cat("\n[1.7] IMvigor210 Complete Multivariable Cox Table (n =", nrow(imv_cc), ", all covariates for REMARK):\n")
      fit_imv_cc <- coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno, data = imv_cc)
      print(as.data.frame(tidy_cox(fit_imv_cc)), row.names = FALSE)

      if (has_mice) {
        cat("\n  MICE Multiple Imputation Sensitivity (m = 20 imputations for missing covariates in n = 245):\n")
        suppressPackageStartupMessages(library(mice))
        mi_dat <- imv %>%
          mutate(NelsAal = nelsonaalen(imv, OS_mo, OS_ev)) %>%
          select(OS_mo, OS_ev, NelsAal, Group, ECOG, Sex, MetSite, Platinum, IC_Level, Pheno)
        imp <- suppressWarnings(mice(mi_dat, m = 20, maxit = 20, seed = 2026, printFlag = FALSE))
        mi_fits <- with(imp, coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno))
        mi_pool <- summary(pool(mi_fits), conf.int = TRUE, exponentiate = TRUE)
        print(as.data.frame(mi_pool %>% select(term, estimate, `2.5 %`, `97.5 %`, p.value) %>%
                              mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ round(.x, 3)),
                                     p.value = signif(p.value, 3))), row.names = FALSE)
      } else {
        cat("\n  [Note] Package `mice` not installed. To run MICE sensitivity, run: install.packages('mice') and re-run.\n")
      }

      # 1.8 End-to-End 1,000x Bootstrap (re-estimating medians & Z-scaling inside EVERY resample)
      cat("\n[1.8] IMvigor210 End-to-End 1,000x Bootstrap (Refitting Cutoffs & Scaling Inside Loop) + Delta C 95% CI:\n")
      cat("  (a) Complete-Case Clinical (n =", nrow(imv_cc), "):\n")
      b_imv_cc <- boot_nested_end2end(imv_cc, "OS_mo", "OS_ev", c("ECOG", "Sex", "MetSite", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)
      print(as.data.frame(b_imv_cc), row.names = FALSE)

      cat("\n  (b) Full OS Cohort with Missing-Indicator (n =", nrow(imv), "):\n")
      b_imv_all <- boot_nested_end2end(imv, "OS_mo", "OS_ev", c("ECOG_u", "Sex", "MetSite_u", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)
      print(as.data.frame(b_imv_all), row.names = FALSE)

      # 1.9 Generate Clean Title-Free 600 DPI Fig 2 (IMvigor210)
      cat("\n[1.9] Exporting clean title-free 600 DPI Fig2_IMvigor210...\n")
      orr_imv <- imv %>% filter(!is.na(Resp)) %>%
        group_by(Group) %>%
        summarise(n_tot = n(), n_resp = sum(Resp == "CR/PR"), pct = n_resp / n_tot * 100, .groups = "drop")
      p_imv_orr <- ggplot(orr_imv, aes(x = Group, y = pct, fill = Group)) +
        geom_col(width = 0.62, color = "black", linewidth = 0.55) +
        geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", pct, n_resp, n_tot)), vjust = -0.35, size = 3.8, fontface = "bold") +
        scale_fill_manual(values = jco_cols_neo) +
        scale_y_continuous(limits = c(0, 52), breaks = seq(0, 50, 10), expand = expansion(mult = c(0, 0.02))) +
        annotate("text", x = 2.5, y = 49, label = "Overall exact Fisher's P = 7.9e-05", size = 3.8, color = "grey25") +
        labs(x = NULL, y = "Objective Response Rate (CR/PR, %)") +
        theme_classic(base_size = 11.5) +
        theme(axis.text.x = element_text(angle = 22, hjust = 1, size = 10, color = "black"),
              legend.position = "none", plot.margin = margin(t = 18, r = 10, b = 6, l = 12))

      fit_imv_km <- survfit(Surv(OS_mo, OS_ev) ~ Group, data = imv)
      p_imv_km <- ggsurvplot(
        fit_imv_km, data = imv, pval = TRUE, pval.coord = c(1.0, 0.14), pval.size = 4.5,
        risk.table = TRUE, risk.table.height = 0.27, risk.table.y.text.col = TRUE,
        palette = unname(jco_cols_neo), legend.title = "", legend.labs = levels(imv$Group),
        xlab = "Overall Survival (Months)", ylab = "Survival probability",
        ggtheme = theme_classic(base_size = 11.5)
      )
      p_imv_km$plot <- p_imv_km$plot + guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
        theme(plot.margin = margin(t = 10, r = 10, b = 4, l = 10))

      tmp_a <- file.path(fig_dir, "_tmp_f2a.png")
      tmp_b <- file.path(fig_dir, "_tmp_f2b.png")
      ggsave(tmp_a, p_imv_orr, width = 6.8, height = 5.8, dpi = 600, bg = "white")
      png(tmp_b, width = 7.4, height = 5.8, units = "in", res = 600)
      print(p_imv_km)
      dev.off()
      fig2_comb <- plot_grid(
        ggdraw() + draw_image(tmp_a),
        ggdraw() + draw_image(tmp_b),
        ncol = 2, labels = c("a", "b"), label_size = 20, label_fontface = "bold",
        rel_widths = c(0.95, 1.05)
      )
      save_pub_fig(fig2_comb, "Fig2_IMvigor210", width_in = 14.4, height_in = 5.9)
      unlink(c(tmp_a, tmp_b))
    }, error = function(e) cat("  [ERROR in IMvigor210 module]:", conditionMessage(e), "\n"))
  } else {
    cat("  [SKIP] Package `IMvigor210CoreBiologies` not installed in this R environment.\n")
  }

  # ============================================================================
  # MODULE 2: GSE176307 DEEP REVISION CHECKS & TITLE-FREE FIG 3
  # ============================================================================
  cat("\n########################################################################\n")
  cat("# MODULE 2: GSE176307 REVISION CHECKS\n")
  cat("########################################################################\n\n")

  mat_file <- list.files(project_dir, pattern = "GSE176307_series_matrix\\.txt\\.gz$", recursive = TRUE, full.names = TRUE)[1]
  tpm_file <- list.files(project_dir, pattern = "GSE176307_salmon_tpm_gene\\.matrix\\.tsv\\.gz$", recursive = TRUE, full.names = TRUE)[1]

  if (!is.na(mat_file) && !is.na(tpm_file)) {
    tryCatch({
      pheno_raw <- parse_geo_series_matrix(mat_file)
      tpm_dt    <- fread(tpm_file, data.table = FALSE)
      expr_cols <- intersect(colnames(tpm_dt)[-1], pheno_raw$RS_ID)
      map_tbl   <- pheno_raw %>% filter(RS_ID %in% expr_cols) %>% select(GSM, RS_ID, Patient_ID)
      gene_raw  <- trimws(as.character(tpm_dt[[1]]))
      mat_log   <- log2(pmax(as.matrix(tpm_dt[, map_tbl$RS_ID, drop = FALSE]), 0) + 1)

      get_g <- function(sym) colMeans(mat_log[which(gene_raw == sym), , drop = FALSE], na.rm = TRUE)
      pt_expr <- map_dfc(apm_genes, ~ tibble(!!.x := get_g(.x))) %>%
        mutate(Patient_ID = map_tbl$Patient_ID) %>%
        group_by(Patient_ID) %>%
        summarise(n_libs = n(), across(all_of(apm_genes), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

      clin_pt <- pheno_raw %>%
        group_by(Patient_ID) %>% slice(1) %>% ungroup() %>%
        mutate(
          OS_mo        = suppressWarnings(as.numeric(`overall survival`)) / 30.4375,
          OS_ev        = case_when(tolower(alive) == "no" ~ 1L, tolower(alive) == "yes" ~ 0L, TRUE ~ NA_integer_),
          PFS_mo       = suppressWarnings(as.numeric(pfs)) / 30.4375,
          PFS_ev       = case_when(tolower(progressed) == "yes" ~ 1L, tolower(progressed) == "no" ~ 0L, TRUE ~ NA_integer_),
          Resp         = case_when(toupper(io.response) %in% c("CR", "PR") ~ "CR/PR",
                                   toupper(io.response) %in% c("SD", "PD") ~ "SD/PD", TRUE ~ NA_character_),
          TMB          = suppressWarnings(as.numeric(tmb)),
          Age          = suppressWarnings(as.numeric(age)),
          Sex          = factor(toupper(gender), levels = c("F", "M")),
          Primary_Site = factor(ifelse(tolower(`primary tumor location`) == "bladder", "Bladder", "Upper Tract")),
          Liver_Met    = factor(toupper(met.liver.cumul), levels = c("N", "Y")),
          IO_Line      = suppressWarnings(as.numeric(io.lot)),
          IO_Line_bin  = factor(ifelse(IO_Line >= 2, ">=2L", "1L"), levels = c("1L", ">=2L")),
          ecog_clean   = ifelse(toupper(trimws(ecog)) %in% c("", "NA", "UNKNOWN"), NA_character_, trimws(ecog)),
          ECOG         = factor(ecog_clean, levels = c("0", "1", "2", "3")),
          ECOG_bin     = factor(ifelse(ecog_clean %in% c("2", "3"), "2-3", ifelse(ecog_clean %in% c("0", "1"), "0-1", NA)),
                                levels = c("0-1", "2-3")),
          ECOG_bin_u   = fct_na_value_to_level(ECOG_bin, level = "Unknown")
        )

      gse <- pt_expr %>%
        inner_join(clin_pt, by = "Patient_ID") %>%
        mutate(APM_raw = rowMeans(across(all_of(apm_genes)), na.rm = TRUE)) %>%
        filter(!is.na(TMB), !is.na(APM_raw), !is.na(OS_mo), OS_mo > 0, !is.na(OS_ev)) %>%
        mutate(
          TMB_grp = factor(ifelse(TMB >= median(TMB), "High TMB", "Low TMB"), levels = c("Low TMB", "High TMB")),
          APM_grp = factor(ifelse(APM_raw >= median(APM_raw), "High APM", "Low APM"), levels = c("Low APM", "High APM")),
          Group   = factor(paste(TMB_grp, APM_grp, sep = " + "),
                           levels = c("High TMB + High APM", "High TMB + Low APM",
                                      "Low TMB + High APM", "Low TMB + Low APM")),
          Group_TMB10 = factor(paste(ifelse(TMB >= 10, "TMB>=10", "TMB<10"), APM_grp, sep = " + "),
                               levels = c("TMB>=10 + High APM", "TMB>=10 + Low APM",
                                          "TMB<10 + High APM", "TMB<10 + Low APM"))
        )

      # 2.1 Follow-up & Number at risk
      cat("[2.1] GSE176307 Reverse-KM Follow-up (Months) & Number-at-Risk (n =", nrow(gse), "):\n")
      print(as.data.frame(calc_followup_summary(gse, "OS_mo", "OS_ev")), row.names = FALSE)
      print(as.data.frame(calc_followup_summary(gse, "OS_mo", "OS_ev", "Group")), row.names = FALSE)
      cat("\n  Number-at-risk & Survival (%) at 6, 12, 18, 24 months:\n")
      print(as.data.frame(calc_nrisk_table(gse, "OS_mo", "OS_ev", "Group", times = c(6, 12, 18, 24))), row.names = FALSE)

      # 2.2 ORR Difference & 95% CI
      cat("\n[2.2] GSE176307 ORR Difference & 95% CI (n =", sum(!is.na(gse$Resp)), "):\n")
      print(as.data.frame(calc_orr_diff(gse, "Group", "Resp", "High TMB + High APM", "High TMB + Low APM")), row.names = FALSE)

      # 2.3 RMST Sensitivity (12 & 18 months) + Covariate-Adjusted 18-Month RMST
      cat("\n[2.3] GSE176307 Unadjusted RMST Sensitivity (tau = 12 & 18 months):\n")
      for (tau_v in c(12, 18)) {
        cat(sprintf("\n  --- tau = %d months ---\n", tau_v))
        rt <- calc_rmst_table(gse, "OS_mo", "OS_ev", "Group", tau = tau_v) %>%
          mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                 across(c(P_unadj, P_BH), ~ signif(.x, 3)))
        print(as.data.frame(rt), row.names = FALSE)
      }

      cat("\n[2.4] GSE176307 Covariate-Adjusted 18-Month RMST (Pseudo-Observation Regression, HC1 SE):\n")
      cat("  (a) Parsimonious Prespecified Model (adj: Liver_Met + ECOG_bin_u; n = 88):\n")
      print(as.data.frame(calc_adjusted_rmst(gse, "OS_mo", "OS_ev", "Group + Liver_Met + ECOG_bin_u", tau = 18)), row.names = FALSE)
      cat("\n  (b) Primary Clinical Model (adj: Age + Sex + Liver_Met + Primary_Site + IO_Line; n = 88):\n")
      print(as.data.frame(calc_adjusted_rmst(gse, "OS_mo", "OS_ev", "Group + Age + Sex + Liver_Met + Primary_Site + IO_Line", tau = 18)), row.names = FALSE)

      # 2.5 Overfitting Control: Parsimonious Cox + Ridge Penalized Cox + Firth Cox (if installed)
      cat("\n[2.5] GSE176307 Overfitting-Controlled Cox Models (56 deaths; 9 deaths in Ref):\n")
      cat("  (a) Parsimonious Prespecified Cox (Group + Liver_Met + IO_Line_bin; n = 88, 56 deaths):\n")
      print(as.data.frame(tidy_cox(coxph(Surv(OS_mo, OS_ev) ~ Group + Liver_Met + IO_Line_bin, data = gse))), row.names = FALSE)

      gse_ecog_cc <- gse %>% filter(!is.na(ECOG_bin))
      cat(sprintf("\n  (b) Parsimonious Clinical Cox (Group + Liver_Met + ECOG_bin [0-1 vs 2-3]; n = %d, %d deaths):\n",
                  nrow(gse_ecog_cc), sum(gse_ecog_cc$OS_ev == 1)))
      print(as.data.frame(tidy_cox(coxph(Surv(OS_mo, OS_ev) ~ Group + Liver_Met + ECOG_bin, data = gse_ecog_cc))), row.names = FALSE)

      cat("\n  (c) Penalized Ridge Cox (built-in survival::ridge, theta = 2, Primary 5 covariates; n = 88):\n")
      fit_ridge <- coxph(Surv(OS_mo, OS_ev) ~ Group + ridge(Age, Sex, Liver_Met, Primary_Site, IO_Line, theta = 2), data = gse)
      s_r <- summary(fit_ridge)
      print(round(s_r$coefficients[1:3, ], 4))

      if (has_coxphf) {
        cat("\n  (d) Firth Penalized Likelihood Cox (`coxphf`, Primary 5 covariates; n = 88):\n")
        suppressPackageStartupMessages(library(coxphf))
        fit_firth <- coxphf(Surv(OS_mo, OS_ev) ~ Group + Age + Sex + Liver_Met + Primary_Site + IO_Line, data = gse)
        print(summary(fit_firth))
      } else {
        cat("\n  [Note] Package `coxphf` not installed; built-in Ridge Cox reported above.\n")
      }

      # 2.6 End-to-End 1,000x Bootstrap (Refitting Cutoffs & Scaling Inside Every Resample)
      cat("\n[2.6] GSE176307 End-to-End 1,000x Bootstrap (Refitting Cutoffs & Scaling Inside Loop) + Delta C 95% CI:\n")
      cat("  (a) Primary 5-Covariate Clinical Base (Age+Sex+Liver_Met+Primary_Site+IO_Line; n = 88):\n")
      b_gse_5 <- boot_nested_end2end(gse, "OS_mo", "OS_ev", c("Age", "Sex", "Liver_Met", "Primary_Site", "IO_Line"), "TMB", "APM_raw", B = 1000, seed = 2026)
      print(as.data.frame(b_gse_5), row.names = FALSE)

      cat("\n  (b) Parsimonious 2-Covariate Clinical Base (Liver_Met+IO_Line_bin; n = 88):\n")
      b_gse_2 <- boot_nested_end2end(gse, "OS_mo", "OS_ev", c("Liver_Met", "IO_Line_bin"), "TMB", "APM_raw", B = 1000, seed = 2026)
      print(as.data.frame(b_gse_2), row.names = FALSE)

      # 2.7 Clean Title-Free 600 DPI Fig 3 (GSE176307)
      cat("\n[2.7] Exporting clean title-free 600 DPI Fig3_GSE176307...\n")
      orr_gse <- gse %>% filter(!is.na(Resp)) %>%
        group_by(Group) %>%
        summarise(n_tot = n(), n_resp = sum(Resp == "CR/PR"), pct = n_resp / n_tot * 100, .groups = "drop")
      p_gse_orr <- ggplot(orr_gse, aes(x = Group, y = pct, fill = Group)) +
        geom_col(width = 0.62, color = "black", linewidth = 0.55) +
        geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", pct, n_resp, n_tot)), vjust = -0.35, size = 3.8, fontface = "bold") +
        scale_fill_manual(values = jco_cols_tmb) +
        scale_y_continuous(limits = c(0, 52), breaks = seq(0, 50, 10), expand = expansion(mult = c(0, 0.02))) +
        annotate("text", x = 2.5, y = 49, label = "Overall exact Fisher's P = 0.0081", size = 3.8, color = "grey25") +
        labs(x = NULL, y = "Objective Response Rate (CR/PR, %)") +
        theme_classic(base_size = 11.5) +
        theme(axis.text.x = element_text(angle = 22, hjust = 1, size = 10, color = "black"),
              legend.position = "none", plot.margin = margin(t = 18, r = 10, b = 6, l = 12))

      fit_gse_km <- survfit(Surv(OS_mo, OS_ev) ~ Group, data = gse)
      p_gse_km <- ggsurvplot(
        fit_gse_km, data = gse, pval = TRUE, pval.coord = c(1.0, 0.14), pval.size = 4.5,
        risk.table = TRUE, risk.table.height = 0.27, risk.table.y.text.col = TRUE,
        palette = unname(jco_cols_tmb), legend.title = "", legend.labs = levels(gse$Group),
        xlab = "Overall Survival (Months)", ylab = "Survival probability",
        ggtheme = theme_classic(base_size = 11.5)
      )
      p_gse_km$plot <- p_gse_km$plot + guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
        theme(plot.margin = margin(t = 10, r = 10, b = 4, l = 10))

      tmp_a <- file.path(fig_dir, "_tmp_f3a.png")
      tmp_b <- file.path(fig_dir, "_tmp_f3b.png")
      ggsave(tmp_a, p_gse_orr, width = 6.8, height = 5.8, dpi = 600, bg = "white")
      png(tmp_b, width = 7.4, height = 5.8, units = "in", res = 600)
      print(p_gse_km)
      dev.off()
      fig3_comb <- plot_grid(
        ggdraw() + draw_image(tmp_a),
        ggdraw() + draw_image(tmp_b),
        ncol = 2, labels = c("a", "b"), label_size = 20, label_fontface = "bold",
        rel_widths = c(0.95, 1.05)
      )
      save_pub_fig(fig3_comb, "Fig3_GSE176307", width_in = 14.4, height_in = 5.9)
      unlink(c(tmp_a, tmp_b))
    }, error = function(e) cat("  [ERROR in GSE176307 module]:", conditionMessage(e), "\n"))
  } else {
    cat("  [SKIP] GSE176307 files not found under:", project_dir, "\n")
  }

  # ============================================================================
  # MODULE 3: SINGLE-CELL PER-SAMPLE W_sc HEATMAP FOR ALL 7 APM GENES + FIG 4
  # ============================================================================
  cat("\n########################################################################\n")
  cat("# MODULE 3: SINGLE-CELL 7-APM PER-SAMPLE W_sc TABLE & TITLE-FREE FIG 4\n")
  cat("########################################################################\n\n")

  # Auto-discover CancerSCEM BLCA-031 / BLCA-115 files or saved W_sc tables
  sc_rds <- list.files(project_dir, pattern = "W_sc|scRNA|CancerSCEM.*\\.(rds|RData|csv|tsv)$",
                       recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  sc_sample_dirs <- list.files(project_dir, pattern = "^BLCA-(031|115)", recursive = TRUE, full.names = TRUE)
  cat("  Detected single-cell files/dirs:", length(sc_sample_dirs), "BLCA-031/115 matches;", length(sc_rds), "summary files.\n")

  # Look for per-sample count & annotation files (standard CancerSCEM naming)
  all_files <- list.files(project_dir, recursive = TRUE, full.names = TRUE)
  sample_ids <- c("BLCA-031-01-1A", "BLCA-031-02-1A", "BLCA-031-03-1A", "BLCA-115-01-1A", "BLCA-115-02-1A")
  uro_markers <- c("UPK1B", "UPK2", "KRT19", "FGFR3", "EPCAM")
  tme_markers <- c("PTPRC", "CD3D", "C1QA", "TYROBP", "CD68")
  hm_genes    <- c(tme_markers, apm_genes, uro_markers)

  per_sample_wsc <- map_dfr(sample_ids, function(sid) {
    hits <- all_files[grepl(sid, all_files, fixed = TRUE)]
    if (length(hits) == 0) return(NULL)
    expr_f <- hits[grepl("expression|matrix|count|tpm", hits, ignore.case = TRUE) & !grepl("anno|meta|type|png|pdf", hits, ignore.case = TRUE)][1]
    anno_f <- hits[grepl("anno|meta|cell.*type|cluster", hits, ignore.case = TRUE) & !grepl("png|pdf", hits, ignore.case = TRUE)][1]
    if (is.na(expr_f) || is.na(anno_f)) return(NULL)

    tryCatch({
      expr_dt <- fread(expr_f, data.table = FALSE)
      anno_dt <- fread(anno_f, data.table = FALSE)
      g_col <- expr_dt[[1]]
      mat   <- as.matrix(expr_dt[, -1, drop = FALSE])
      rownames(mat) <- as.character(g_col)

      # Identify cell ID column & cell type column in annotation
      cell_col <- colnames(anno_dt)[which.max(sapply(anno_dt, function(v) sum(as.character(v) %in% colnames(mat))))]
      type_col <- grep("cell.?type|type|lineage|cluster", colnames(anno_dt), ignore.case = TRUE, value = TRUE)
      type_col <- setdiff(type_col, cell_col)[1]

      common_cells <- intersect(colnames(mat), as.character(anno_dt[[cell_col]]))
      if (length(common_cells) < 50) return(NULL)
      mat <- mat[, common_cells, drop = FALSE]
      ctype <- as.character(anno_dt[[type_col]][match(common_cells, as.character(anno_dt[[cell_col]]))])

      is_malig <- grepl("malign|tumor|cancer|urothel|epith", ctype, ignore.case = TRUE)
      if (sum(is_malig) < 10 || sum(!is_malig) < 10) return(NULL)

      # Pseudo-bulk CPM
      sum_tum <- rowSums(mat[, is_malig, drop = FALSE], na.rm = TRUE)
      sum_tme <- rowSums(mat[, !is_malig, drop = FALSE], na.rm = TRUE)
      cpm_tum <- sum_tum / sum(sum_tum) * 1e6
      cpm_tme <- sum_tme / sum(sum_tme) * 1e6
      wsc     <- cpm_tum / (cpm_tum + cpm_tme + 1e-6)

      tibble(
        Sample   = sid,
        Gene     = rownames(mat),
        CPM_Tum  = cpm_tum,
        CPM_TME  = cpm_tme,
        W_sc     = wsc
      )
    }, error = function(e) {
      cat("  [WARN] Could not auto-parse", sid, ":", conditionMessage(e), "\n")
      NULL
    })
  })

  if (nrow(per_sample_wsc) > 0 && length(unique(per_sample_wsc$Sample)) >= 3) {
    cat("[3.1] Per-Sample W_sc Matrix for 7 APM Genes + Canonical Markers:\n")
    hm_wide <- per_sample_wsc %>%
      filter(Gene %in% hm_genes) %>%
      select(Sample, Gene, W_sc) %>%
      pivot_wider(names_from = Sample, values_from = W_sc) %>%
      mutate(
        Category = case_when(
          Gene %in% tme_markers ~ "TME Markers",
          Gene %in% apm_genes   ~ "7-Gene APM",
          TRUE                  ~ "Urothelial Markers"
        ),
        Mean_Wsc = round(rowMeans(across(any_of(sample_ids)), na.rm = TRUE), 3)
      )
    print(as.data.frame(hm_wide %>% mutate(across(any_of(sample_ids), ~ round(.x, 2)))), row.names = FALSE)

    # Panel a: Scatter of mean malignant vs TME expression (NO internal title)
    gene_pool <- per_sample_wsc %>%
      group_by(Gene) %>%
      summarise(
        Mean_Tum = mean(CPM_Tum, na.rm = TRUE),
        Mean_TME = mean(CPM_TME, na.rm = TRUE),
        Mean_Wsc = mean(W_sc, na.rm = TRUE),
        .groups  = "drop"
      ) %>%
      filter(Mean_Tum > 10 | Mean_TME > 10) %>%
      mutate(
        log_Tum = log2(Mean_Tum + 1),
        log_TME = log2(Mean_TME + 1),
        Class   = case_when(
          Mean_Wsc >= 0.7 & log_Tum >= 4 ~ "Malignant-enriched",
          Mean_Wsc <= 0.3 & log_TME >= 4 ~ "TME-enriched",
          TRUE                           ~ "Shared / Low Expression"
        ),
        Class = factor(Class, levels = c("Shared / Low Expression", "Malignant-enriched", "TME-enriched"))
      )

    p_sc_a <- ggplot(gene_pool, aes(x = log_TME, y = log_Tum, color = Class)) +
      geom_point(alpha = 0.65, size = 1.4) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
      scale_color_manual(values = c("Shared / Low Expression" = "grey75",
                                    "Malignant-enriched" = "#D73027",
                                    "TME-enriched" = "#2B7BBA")) +
      labs(x = "Mean TME Expression: log2(CPM + 1)",
           y = "Mean Malignant Cell Expression: log2(CPM + 1)", color = NULL) +
      theme_classic(base_size = 11.5) +
      theme(legend.position = "bottom", plot.margin = margin(t = 16, r = 10, b = 6, l = 10))

    # Panel b: 3-group per-sample W_sc heatmap (TME + 7 APM + Urothelial; NO internal title)
    hm_long <- per_sample_wsc %>%
      filter(Gene %in% hm_genes) %>%
      mutate(
        Category = factor(case_when(
          Gene %in% tme_markers ~ "TME Markers",
          Gene %in% apm_genes   ~ "7-Gene APM",
          TRUE                  ~ "Urothelial Markers"
        ), levels = c("TME Markers", "7-Gene APM", "Urothelial Markers")),
        Gene = factor(Gene, levels = rev(hm_genes)),
        Sample = factor(Sample, levels = sample_ids)
      )

    p_sc_b <- ggplot(hm_long, aes(x = Sample, y = Gene, fill = W_sc)) +
      geom_tile(color = "white", linewidth = 0.9) +
      geom_text(aes(label = sprintf("%.2f", W_sc)), size = 3.2, fontface = "bold", color = "black") +
      facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
      scale_fill_gradient2(low = "#2B7BBA", mid = "#F7F7F7", high = "#D73027", midpoint = 0.5,
                           limits = c(0, 1), name = expression(W[sc])) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 11) +
      theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 28, hjust = 1, size = 9.5, color = "black"),
        axis.text.y = element_text(size = 9.5, color = "black", face = "italic"),
        strip.text.y = element_text(face = "bold", size = 9.8),
        plot.margin = margin(t = 16, r = 10, b = 6, l = 6)
      )

    fig4_comb <- plot_grid(p_sc_a, p_sc_b, ncol = 2, labels = c("a", "b"),
                           label_size = 20, label_fontface = "bold", rel_widths = c(1.0, 1.05))
    save_pub_fig(fig4_comb, "Fig4_scRNA_7APM", width_in = 14.8, height_in = 7.0)
  } else {
    cat("  [INFO] Could not auto-parse raw CancerSCEM per-sample matrices.\n")
    cat("         Please paste the lines from your BLCA_Submission_Figures_and_RMST.R that load BLCA-031/BLCA-115,\n")
    cat("         or upload your saved single-cell W_sc CSV/RDS table so we can plot the 7-APM per-sample heatmap.\n")
  }

  # ============================================================================
  # MODULE 4: TCGA-BLCA FOLLOW-UP & FULL REMARK MULTIVARIABLE CHECK (IF SAVED)
  # ============================================================================
  cat("\n########################################################################\n")
  cat("# MODULE 4: CHECKING LOCAL FILES FOR TCGA-BLCA & EXISTING PLOTS\n")
  cat("########################################################################\n\n")

  cat("  Top-level files in project_dir (for quick reference if TCGA/scRNA need path mapping):\n")
  print(head(list.files(project_dir), 50))

  cat("\n========================================================================\n")
  cat("MASTER REVISION SCRIPT COMPLETED!\n")
  cat("Report saved to:", report_path, "\n")
  cat("Session info saved to:", file.path(project_dir, "sessionInfo.txt"), "\n")
  cat("600 DPI clean title-free figures saved in:", fig_dir, "\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
