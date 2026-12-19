# ==============================================================================
# Title: IMvigor210 Part 2 Patch — Clean 600 DPI Fig2 + Fixed MICE + E2E Bootstrap
# Fix:
#   1. Exports Fig2_IMvigor210.png/.tif FIRST so graphics are guaranteed saved.
#   2. Fixes mice 3.20.0 summary(pool()) CI column names (conf.low / conf.high
#      vs `2.5 %` / `97.5 %`) dynamically without hardcoding.
#   3. Wraps each module in independent tryCatch() blocks.
# Output:
#   - Revision_Figures_600DPI/Fig2_IMvigor210.png (600 DPI, title-free, a/b)
#   - Revision_Figures_600DPI/Fig2_IMvigor210.tif (600 DPI, LZW TIFF)
#   - IMvigor210_Part2_Report.txt
# ==============================================================================

project_dir <- Sys.getenv("UC_APM_DIR", unset = getwd())
if (!dir.exists(project_dir)) stop("Project directory not found: ", project_dir)
setwd(project_dir)
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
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

# --- Load IMvigor210 cds.RData directly (zero-install) ------------------------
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
  list(cnt = as.matrix(cnt), pd = as.data.frame(pd), fd = as.data.frame(fd), path = rda_hits[1])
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

# --- Main Execution -----------------------------------------------------------
report_path <- file.path(project_dir, "IMvigor210_Part2_Report.txt")
sink(report_path, split = TRUE)

tryCatch({
  cat("========================================================================\n")
  cat("IMVIGOR210 PART 2 PATCH: CLEAN FIG2 + FIXED MICE + E2E 1000x BOOTSTRAP\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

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

  imv <- pd %>%
    as_tibble(rownames = "SampleID") %>%
    left_join(apm_df, by = "SampleID") %>%
    mutate(
      Neo      = suppressWarnings(as.numeric(.data[[pick_col(pd, c("^Neoantigen burden", "Neoantigen"))]])),
      OS_mo    = suppressWarnings(as.numeric(.data[[pick_col(pd, c("^os$"))]])),
      OS_ev    = as.integer(.data[[pick_col(pd, c("^censOS$"))]]),
      Resp     = as.character(.data[[pick_col(pd, c("^binaryResponse$"))]]),
      ECOG     = as.factor(as.character(.data[[pick_col(pd, c("^Baseline ECOG", "ECOG"))]])),
      Sex      = as.factor(as.character(.data[[pick_col(pd, c("^Sex$"))]])),
      MetSite  = as.factor(as.character(.data[[pick_col(pd, c("^Met Disease Status$", "Metastatic"))]])),
      Platinum = as.factor(as.character(.data[[pick_col(pd, c("^Received platinum$", "platinum"))]])),
      IC_Level = as.factor(as.character(.data[[pick_col(pd, c("^IC Level$", "PD-L1"))]])),
      Pheno    = as.factor(as.character(.data[[pick_col(pd, c("^Immune phenotype$"))]]))
    ) %>%
    filter(!is.na(Neo), !is.na(APM_raw), !is.na(OS_mo), OS_mo > 0, !is.na(OS_ev)) %>%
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
  imv_cc <- droplevels(imv %>% filter(!is.na(ECOG), !is.na(Sex), !is.na(MetSite), !is.na(Platinum), !is.na(IC_Level), !is.na(Pheno)))

  # STEP 1 (FIRST!): Export Clean Title-Free 600 DPI Fig2_IMvigor210
  cat("[STEP 1] Exporting clean title-free 600 DPI Fig2_IMvigor210...\n")
  tryCatch({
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
    cat("  -> SUCCESS! Saved:", png_path, "and", tif_path, "\n\n")
  }, error = function(e) cat("  [ERROR in Fig2]:", conditionMessage(e), "\n\n"))

  # STEP 2: Fixed MICE Multiple Imputation (m = 20; compatible with mice 3.20.0)
  cat("[STEP 2] IMvigor210 MICE Multiple Imputation (m = 20, n = 245):\n")
  if (has_mice) {
    tryCatch({
      suppressPackageStartupMessages(library(mice))
      sf_na  <- survfit(Surv(OS_mo, OS_ev) ~ 1, data = imv)
      na_haz <- approx(sf_na$time, sf_na$cumhaz, xout = imv$OS_mo, rule = 2)$y
      mi_dat <- imv %>%
        mutate(NelsAal = na_haz) %>%
        select(OS_mo, OS_ev, NelsAal, Group, ECOG, Sex, MetSite, Platinum, IC_Level, Pheno) %>%
        droplevels()
      imp <- suppressWarnings(mice(mi_dat, m = 20, maxit = 10, seed = 2026, printFlag = FALSE))
      mi_fits <- with(imp, coxph(Surv(OS_mo, OS_ev) ~ Group + ECOG + Sex + MetSite + Platinum + IC_Level + Pheno))
      mi_pool <- as.data.frame(summary(pool(mi_fits), conf.int = TRUE, exponentiate = TRUE))
      ci_lo_col <- intersect(c("conf.low", "2.5 %"), colnames(mi_pool))[1]
      ci_hi_col <- intersect(c("conf.high", "97.5 %"), colnames(mi_pool))[1]
      out_mi <- tibble(
        Term   = as.character(mi_pool$term),
        HR     = round(as.numeric(mi_pool$estimate), 3),
        CI_low = round(as.numeric(mi_pool[[ci_lo_col]]), 3),
        CI_hi  = round(as.numeric(mi_pool[[ci_hi_col]]), 3),
        P_val  = signif(as.numeric(mi_pool$p.value), 3)
      )
      print(as.data.frame(out_mi), row.names = FALSE)
      cat("\n")
    }, error = function(e) cat("  [ERROR in MICE]:", conditionMessage(e), "\n\n"))
  }

  # STEP 3: End-to-End 1,000x Bootstrap + Delta C-index 95% CI
  cat("[STEP 3] IMvigor210 End-to-End 1,000x Bootstrap (Refitting Cutoffs & Scaling Inside Loop):\n")
  tryCatch({
    cat("  (a) Complete-Case Clinical (n =", nrow(imv_cc), "):\n")
    print(as.data.frame(boot_nested_end2end(imv_cc, "OS_mo", "OS_ev", c("ECOG", "Sex", "MetSite", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)), row.names = FALSE)
    cat("\n  (b) Full OS Cohort with Missing-Indicator (n =", nrow(imv), "):\n")
    print(as.data.frame(boot_nested_end2end(imv, "OS_mo", "OS_ev", c("ECOG_u", "Sex", "MetSite_u", "Platinum"), "Neo", "APM_raw", B = 1000, seed = 2026)), row.names = FALSE)
    cat("\n")
  }, error = function(e) cat("  [ERROR in Bootstrap]:", conditionMessage(e), "\n\n"))

  cat("========================================================================\n")
  cat("PART 2 COMPLETED! Report:", report_path, "\n")
  cat("========================================================================\n")
}, finally = {
  while (sink.number() > 0) sink()
})
