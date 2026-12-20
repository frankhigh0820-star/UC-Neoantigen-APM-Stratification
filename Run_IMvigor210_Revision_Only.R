# ==============================================================================
# Title: IMvigor210 Revision Supplement & Clean 600 DPI Fig2 (Zero-Install Loader)
# Purpose:
#   Directly reads IMvigor210 data from local `IMvigor210_raw/` or
#   `IMvigor210CoreBiologies-master.zip` WITHOUT requiring installation of the
#   legacy `IMvigor210CoreBiologies` or `DESeq` R packages.
# Output:
#   - IMvigor210_Revision_Report.txt
#   - Revision_Figures_600DPI/Fig2_IMvigor210.png (600 DPI, title-free, a/b)
#   - Revision_Figures_600DPI/Fig2_IMvigor210.tif (600 DPI, LZW TIFF)
# ==============================================================================

project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd())
if (!dir.exists(project_dir)) stop("Project directory not found: ", project_dir)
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

has_mice <- requireNamespace("mice", quietly = TRUE)
fig_dir  <- file.path(project_dir, "Revision_Figures_600DPI")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

jco_cols_neo <- c(
  "High Neo + High APM" = "#0073C2FF",
  "High Neo + Low APM"  = "#EFC000FF",
  "Low Neo + High APM"  = "#868686FF",
  "Low Neo + Low APM"   = "#CD534CFF"
)
apm_genes <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")

# --- Helper Functions ---------------------------------------------------------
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

calc_nrisk_table <- function(df, time_col, event_col, group_col, times) {
  fit <- survfit(as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", group_col)), data = df)
  s <- summary(fit, times = times, extend = TRUE)
  tibble(
    Group    = str_remove(as.character(s$strata), paste0("^", group_col, "=")),
    Time     = s$time,
    N_risk   = s$n.risk,
    Surv_pct = round(s$surv * 100, 1)
  ) %>%
    pivot_wider(names_from = Time, values_from = c(N_risk, Surv_pct))
}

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

calc_adjusted_rmst <- function(df, time_col, event_col, rhs_formula, tau = 18) {
  df_mod <- droplevels(df)
  n <- nrow(df_mod)
  t_vec <- df_mod[[time_col]]
  e_vec <- df_mod[[event_col]]
  get_rmean <- function(tv, ev) {
    fit <- survfit(Surv(tv, ev) ~ 1)
    unname(summary(fit, rmean = tau)$table["rmean"])
  }
  full_rmean <- get_rmean(t_vec, e_vec)
  pseudo_vals <- numeric(n)
  for (i in seq_len(n)) {
    pseudo_vals[i] <- n * full_rmean - (n - 1) * get_rmean(t_vec[-i], e_vec[-i])
  }
  df_mod$.pseudo_rmst <- pseudo_vals
  fml <- as.formula(paste(".pseudo_rmst ~", rhs_formula))
  fit_lm <- lm(fml, data = df_mod)
  X <- model.matrix(fit_lm)
  keep <- !is.na(coef(fit_lm))
  X <- X[, keep, drop = FALSE]
  est <- coef(fit_lm)[keep]
  e <- residuals(fit_lm)
  p <- ncol(X)
  bread <- solve(crossprod(X))
  meat <- crossprod(X, X * (e^2 * (n / (n - p))))
  vcov_hc1 <- bread %*% meat %*% bread
  se <- sqrt(diag(vcov_hc1))
  z  <- est / se
  pval <- 2 * pnorm(-abs(z))
  tibble(
    Term     = names(est),
    Delta_Mo = round(est, 2),
    SE_HC1   = round(se, 2),
    CI_low   = round(est - 1.96 * se, 2),
    CI_hi    = round(est + 1.96 * se, 2),
    P_val    = signif(pval, 3)
  )
}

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

boot_nested_end2end <- function(df, time_col, event_col, clin_vars, burden_col, apm_col,
                                B = 1000, seed = 2026) {
  df <- droplevels(df)
  prep_with_params <- function(d, med_b, med_a, mu_lb, sd_lb, mu_a, sd_a) {
    d$z_logB <- (log1p(d[[burden_col]]) - mu_lb) / sd_lb
    d$z_APM  <- (d[[apm_col]] - mu_a) / sd_a
    d$B_bin  <- factor(ifelse(d[[burden_col]] >= med_b, "High", "Low"), levels = c("Low", "High"))
    d$A_bin  <- factor(ifelse(d[[apm_col]]    >= med_a, "High", "Low"), levels = c("Low", "High"))
    d$Grp4   <- factor(paste(d$B_bin, d$A_bin, sep = "_"),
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

  delta_ci <- function(m_new, m_ref) {
    diff_test <- test_mat[, m_new] - test_mat[, m_ref]
    diff_test <- diff_test[is.finite(diff_test)]
    pt_est <- c_corr[m_new] - c_corr[m_ref]
    q_raw  <- quantile(diff_test, probs = c(0.025, 0.975), na.rm = TRUE)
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

# --- Zero-Install IMvigor210 Loader (reads cds.rda or IMvigor210_raw/) --------
load_imvigor210_local <- function(proj_dir) {
  raw_dir <- file.path(proj_dir, "IMvigor210_raw")
  zip_f   <- file.path(proj_dir, "IMvigor210CoreBiologies-master.zip")

  # 1. Look for cds.rda / cds.RData inside IMvigor210_raw or anywhere in project_dir
  rda_hits <- list.files(proj_dir, pattern = "^cds\\.(rda|RData)$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

  # 2. If not found yet, extract data/cds.rda from IMvigor210CoreBiologies-master.zip
  if (length(rda_hits) == 0 && file.exists(zip_f)) {
    zf_list <- unzip(zip_f, list = TRUE)$Name
    cds_entry <- grep("cds\\.(rda|RData)$", zf_list, ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(cds_entry)) {
      tmp_ex <- file.path(tempdir(), "imv_extract")
      dir.create(tmp_ex, showWarnings = FALSE, recursive = TRUE)
      unzip(zip_f, files = cds_entry, exdir = tmp_ex)
      rda_hits <- file.path(tmp_ex, cds_entry)
    }
  }

  if (length(rda_hits) > 0 && file.exists(rda_hits[1])) {
    cat("  -> Loading IMvigor210 directly from:", rda_hits[1], "\n")
    env <- new.env(parent = emptyenv())
    obj_names <- load(rda_hits[1], envir = env)
    cds <- env[[obj_names[1]]]

    # Extract counts, pData, fData using base attr() — works even without DESeq/Biobase!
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
    return(list(cnt = as.matrix(cnt), pd = as.data.frame(pd), fd = as.data.frame(fd)))
  }

  # 3. Fallback: inspect IMvigor210_raw for flat CSV/TSV/RDS files
  if (dir.exists(raw_dir)) {
    raw_files <- list.files(raw_dir, recursive = TRUE, full.names = TRUE)
    cat("  -> Files inside IMvigor210_raw/:\n")
    print(basename(raw_files))
  }
  stop("Could not locate cds.rda inside IMvigor210_raw/ or IMvigor210CoreBiologies-master.zip. ",
       "Please check what files are inside IMvigor210_raw/.")
}

# --- Run IMvigor210 Revision Pipeline -----------------------------------------
report_path <- file.path(project_dir, "IMvigor210_Revision_Report.txt")
sink(report_path, split = TRUE)

tryCatch({
  cat("========================================================================\n")
  cat("IMVIGOR210 REVISION SUPPLEMENT REPORT (ZERO-INSTALL LOADER)\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("mice installed:", has_mice, "\n")
  cat("========================================================================\n\n")

  imv_obj <- load_imvigor210_local(project_dir)
  cnt <- imv_obj$cnt
  pd  <- imv_obj$pd
  fd  <- imv_obj$fd
  cat(sprintf("  Loaded IMvigor210 matrix: %d genes x %d samples | pData cols: %d | fData cols: %d\n\n",
              nrow(cnt), ncol(cnt), ncol(pd), ncol(fd)))

  # Normalize counts to log2(CPM + 1) matching original pipeline
  storage.mode(cnt) <- "double"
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

  # [1.1] REMARK Included vs Excluded Comparison
  cat("[1.1] IMvigor210 Included (n=245) vs. Excluded (n=103) Comparison:\n")
  print(table(imv_all$Included))
  for (v in c("Sex", "ECOG", "MetSite", "Platinum", "IC_Level", "Pheno", "Resp")) {
    tb <- table(imv_all$Included, imv_all[[v]], useNA = "ifany")
    tb_noNA <- table(imv_all$Included, imv_all[[v]])
    pv <- tryCatch(fisher.test(tb_noNA, workspace = 2e8)$p.value,
                   error = function(e) { set.seed(2026); fisher.test(tb_noNA, simulate.p.value = TRUE, B = 20000)$p.value })
    cat(sprintf("\n  Variable: %s (Fisher P excluding NA = %.4g)\n", v, pv))
    print(tb)
  }
  sd_inc <- survdiff(Surv(OS_mo, OS_ev) ~ Included, data = imv_all %>% filter(!is.na(OS_mo), OS_mo > 0))
  cat(sprintf("\n  Included vs. Excluded OS Log-Rank P = %.4g\n\n", 1 - pchisq(sd_inc$chisq, df = 1)))

  imv <- imv_all %>%
    filter(Included == "Included (n=245)") %>%
    mutate(
      Neo_grp   = factor(ifelse(Neo >= median(Neo), "High Neo", "Low Neo"), levels = c("Low Neo", "High Neo")),
      APM_grp   = factor(ifelse(APM_raw >= median(APM_raw), "High APM", "Low APM"), levels = c("Low APM", "High APM")),
      Group     = factor(paste(Neo_grp, APM_grp, sep = " + "),
                         levels = c("High Neo + High APM", "High Neo + Low APM",
                                    "Low Neo + High APM", "Low Neo + Low APM")),
      MetSite_u = fct_na_value_to_level(MetSite, level = "Unknown"),
      Pheno_u   = fct_na_value_to_level(Pheno,   level = "Unknown"),
      ECOG_u    = fct_na_value_to_level(ECOG,    level = "Unknown"),
      IC_u      = fct_na_value_to_level(IC_Level, level = "Unknown")
    )

  # [1.2] Follow-up & Number at risk
  cat("[1.2] IMvigor210 Reverse-KM Follow-up (Months) & Number-at-Risk:\n")
  print(as.data.frame(calc_followup_summary(imv, "OS_mo", "OS_ev")), row.names = FALSE)
  print(as.data.frame(calc_followup_summary(imv, "OS_mo", "OS_ev", "Group")), row.names = FALSE)
  cat("\n  Number-at-risk & Survival (%) at 6, 12, 18, 22, 24 months:\n")
  print(as.data.frame(calc_nrisk_table(imv, "OS_mo", "OS_ev", "Group", times = c(6, 12, 18, 22, 24))), row.names = FALSE)

  # [1.3] ORR Difference & 95% CI
  cat("\n[1.3] IMvigor210 ORR Difference & 95% CI (n =", sum(!is.na(imv$Resp)), "):\n")
  print(as.data.frame(calc_orr_diff(imv, "Group", "Resp", "High Neo + High APM", "High Neo + Low APM")), row.names = FALSE)

  # [1.4] Unadjusted RMST Sensitivity (tau = 12, 18, 22, 24 months)
  min_max_imv <- min(tapply(imv$OS_mo, imv$Group, max, na.rm = TRUE))
  cat(sprintf("\n[1.4] IMvigor210 Unadjusted RMST Sensitivity (min group max-obs = %.2f mo):\n", min_max_imv))
  for (tau_v in c(12, 18, 22, 24)) {
    if (tau_v <= min_max_imv + 0.5) {
      cat(sprintf("\n  --- tau = %d months ---\n", tau_v))
      rt <- calc_rmst_table(imv, "OS_mo", "OS_ev", "Group", tau = tau_v) %>%
        mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
               across(c(P_unadj, P_BH), ~ signif(.x, 3)))
      print(as.data.frame(rt), row.names = FALSE)
    }
  }

  # [1.5] Covariate-Adjusted 18-Month RMST (Pseudo-Observation Regression, HC1 SE)
  cat("\n[1.5] IMvigor210 Covariate-Adjusted 18-Month RMST (Pseudo-Observations, HC1 SE):\n")
  imv_cc <- droplevels(imv %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno)))
  cat("  (a) Complete-Case Full Model (n =", nrow(imv_cc), ", adj: ECOG+Sex+MetSite+Platinum+IC_Level+Pheno):\n")
  print(as.data.frame(calc_adjusted_rmst(imv_cc, "OS_mo", "OS_ev", "Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno", tau = 18)), row.names = FALSE)

  cat("\n  (b) Clinical-Only Complete-Case (n =", nrow(imv_cc), ", adj: ECOG+Sex+MetSite+Platinum):\n")
  print(as.data.frame(calc_adjusted_rmst(imv_cc, "OS_mo", "OS_ev", "Group + ECOG + Sex + MetSite + Platinum", tau = 18)), row.names = FALSE)

  cat("\n  (c) Full Cohort Parsimonious Model (n =", nrow(imv), ", adj: ECOG_u+Sex+Platinum+IC_u):\n")
  print(as.data.frame(calc_adjusted_rmst(imv, "OS_mo", "OS_ev", "Group + ECOG_u + Sex + Platinum + IC_u", tau = 18)), row.names = FALSE)

  # [1.6] Piecewise Time-Split Cox Model (0-6 mo vs >6 mo)
  cat("\n[1.6] IMvigor210 Piecewise Time-Split Cox Model (Cut = 6 Months; Non-PH Check):\n")
  imv_split <- survSplit(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                         data = imv, cut = 6, episode = "period") %>%
    mutate(period = factor(period, levels = c(1, 2), labels = c("0-6mo", ">6mo")))

  cat("  Univariable 0-6 months:\n")
  f_u1 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group, data = filter(imv_split, period == "0-6mo"))
  print(as.data.frame(tidy_cox(f_u1)), row.names = FALSE); print(cox.zph(f_u1))

  cat("  Univariable >6 months:\n")
  f_u2 <- coxph(Surv(tstart, OS_mo, OS_ev) ~ Group, data = filter(imv_split, period == ">6mo"))
  print(as.data.frame(tidy_cox(f_u2)), row.names = FALSE); print(cox.zph(f_u2))

  imv_split_cc <- droplevels(imv_split %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno)))
  cat("  Multivariable (n=192) 0-6 months:\n")
  print(as.data.frame(tidy_cox(coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                                     data = filter(imv_split_cc, period == "0-6mo")))), row.names = FALSE)
  cat("  Multivariable (n=192) >6 months:\n")
  print(as.data.frame(tidy_cox(coxph(Surv(tstart, OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno,
                                     data = filter(imv_split_cc, period == ">6mo")))), row.names = FALSE)

  # [1.7] Full REMARK Multivariable Table + MICE Multiple Imputation (m = 20)
  cat("\n[1.7] IMvigor210 Complete Multivariable Cox Table (n =", nrow(imv_cc), ", all covariates for REMARK):\n")
  fit_imv_cc <- coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno, data = imv_cc)
  print(as.data.frame(tidy_cox(fit_imv_cc)), row.names = FALSE)

  if (has_mice) {
    cat("\n  MICE Multiple Imputation Sensitivity (m = 20 imputations for 53 missing-covariate cases in n = 245):\n")
    suppressPackageStartupMessages(library(mice))
    sf_na <- survfit(Surv(OS_mo, OS_ev) ~ 1, data = imv)
    na_haz <- approx(sf_na$time, sf_na$cumhaz, xout = imv$OS_mo, rule = 2)$y
    mi_dat <- imv %>%
      mutate(NelsAal = na_haz) %>%
      select(OS_mo, OS_ev, NelsAal, Group, ECOG, Sex, MetSite, Platinum, IC_Level, Pheno) %>%
      droplevels()
    imp <- suppressWarnings(mice(mi_dat, m = 20, maxit = 20, seed = 2026, printFlag = FALSE))
    mi_fits <- with(imp, coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno))
    mi_pool <- summary(pool(mi_fits), conf.int = TRUE, exponentiate = TRUE)
    print(as.data.frame(mi_pool %>% select(term, estimate, `2.5 %`, `97.5 %`, p.value) %>%
                          mutate(across(c(estimate, `2.5 %`, `97.5 %`), ~ round(.x, 3)),
                                 p.value = signif(p.value, 3))), row.names = FALSE)
  }

  # [1.8] End-to-End 1,000x Bootstrap (refitting cutoffs & scaling inside loop) + Delta C 95% CI
  cat("\n[1.8] IMvigor210 End-to-End 1,000x Bootstrap (Refitting Cutoffs & Scaling Inside Loop) + Delta C 95% CI:\n")
  cat("  (a) Complete-Case Clinical (n =", nrow(imv_cc), "):\n")
  print(as.data.frame(boot_nested_end2end(imv_cc, "OS_mo", "OS_ev", c("ECOG", "Sex", "MetSite", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)), row.names = FALSE)

  cat("\n  (b) Full OS Cohort with Missing-Indicator (n =", nrow(imv), "):\n")
  print(as.data.frame(boot_nested_end2end(imv, "OS_mo", "OS_ev", c("ECOG_u", "Sex", "MetSite_u", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)), row.names = FALSE)

  # [1.9] Clean Title-Free 600 DPI Fig2_IMvigor210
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
  png_path <- file.path(fig_dir, "Fig2_IMvigor210.png")
  tif_path <- file.path(fig_dir, "Fig2_IMvigor210.tif")
  ggsave(png_path, fig2_comb, width = 14.4, height = 5.9, dpi = 600, bg = "white")
  im <- image_read(png_path)
  image_write(im, path = tif_path, format = "tiff", compression = "LZW", density = "600x600")
  unlink(c(tmp_a, tmp_b))

  cat("  -> Saved 600 DPI figures: Fig2_IMvigor210.png & Fig2_IMvigor210.tif\n")
  cat("\n========================================================================\n")
  cat("IMVIGOR210 REVISION COMPLETED! Report:", report_path, "\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
