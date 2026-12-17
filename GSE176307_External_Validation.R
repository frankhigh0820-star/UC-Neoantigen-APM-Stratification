# ==============================================================================
# Title: External Validation in GSE176307 (Rose et al., Br J Cancer 2021) — Final
# Purpose:
#   1. Strictly deduplicate patient BACI165 (BACI165_1 + BACI165_2 averaged)
#      yielding n = 89 unique patients (n = 88 with complete TMB & OS)
#   2. Validate TMB x 7-gene bulk APM stratification (ORR, OS, PFS, 18-mo RMST)
#   3. Multivariable Cox (+ Age, Sex, Liver_Met, Primary_Site, IO_Line, ECOG)
#   4. 1,000-iteration Bootstrap optimism-corrected C-index nested comparisons
#   5. Export `GSE176307_Final_Report.txt` and `Submission_Figures/Figure_3_GSE176307.png`
# ==============================================================================

setwd("D:/bladder cancer")
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(survminer)
  library(cowplot)
  library(magick)
})

dir.create("Submission_Figures", showWarnings = FALSE)
gse_dir  <- "D:/bladder cancer/GSE176307"
mat_file <- file.path(gse_dir, "GSE176307_series_matrix.txt.gz")
tpm_file <- file.path(gse_dir, "GSE176307_salmon_tpm_gene.matrix.tsv.gz")

# --- Helper Functions ---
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

calc_rmst_table <- function(df, tau = 18) {
  fit <- survfit(Surv(OS_months, OS_event) ~ Group, data = df)
  tab <- summary(fit, rmean = tau)$table
  rmst_df <- tibble(
    Group  = str_remove(rownames(tab), "^Group="),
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

boot_cindex_cox <- function(fml, df, B = 1000, seed = 2026) {
  fit_orig <- coxph(fml, data = df)
  c_app <- unname(summary(fit_orig)$concordance["C"])
  n <- nrow(df)
  set.seed(seed)
  opt_vals <- numeric(B)
  valid <- 0
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    df_b <- df[idx, , drop = FALSE]
    fit_b <- tryCatch(suppressWarnings(coxph(fml, data = df_b)), error = function(e) NULL)
    if (is.null(fit_b)) next
    c_boot <- unname(summary(fit_b)$concordance["C"])
    lp_orig <- tryCatch(predict(fit_b, newdata = df, type = "lp"), error = function(e) NULL)
    if (is.null(lp_orig) || any(!is.finite(lp_orig))) next
    resp <- model.response(model.frame(fml, data = df))
    c_test <- unname(concordance(resp ~ I(-lp_orig))$concordance)
    if (is.finite(c_boot) && is.finite(c_test)) {
      valid <- valid + 1
      opt_vals[valid] <- c_boot - c_test
    }
  }
  mean_opt <- if (valid > 0) mean(opt_vals[seq_len(valid)]) else NA_real_
  tibble(
    Apparent_C  = round(c_app, 4),
    Optimism    = round(mean_opt, 4),
    Corrected_C = round(c_app - mean_opt, 4),
    Valid_Boots = valid
  )
}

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

report_file <- "GSE176307_Final_Report.txt"
sink(report_file, split = TRUE)

tryCatch({
  cat("========================================================================\n")
  cat("GSE176307 DEDUPLICATED FINAL VALIDATION REPORT (n = 89 UNIQUE PATIENTS)\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")
  
  pheno_raw <- parse_geo_series_matrix(mat_file)
  tpm_dt    <- fread(tpm_file, data.table = FALSE)
  
  # Match RS_ID columns and extract log2(TPM + 1)
  expr_cols <- intersect(colnames(tpm_dt)[-1], pheno_raw$RS_ID)
  map_tbl   <- pheno_raw %>% filter(RS_ID %in% expr_cols) %>% select(GSM, RS_ID, Patient_ID)
  
  gene_raw  <- trimws(as.character(tpm_dt[[1]]))
  mat_log   <- log2(pmax(as.matrix(tpm_dt[, map_tbl$RS_ID, drop = FALSE]), 0) + 1)
  
  apm_syms <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
  ifn_syms <- c("IFNG", "STAT1", "CXCL9", "CXCL10")
  all_syms <- c(apm_syms, ifn_syms, "PTPRC", "CD8A")
  
  get_g <- function(sym) colMeans(mat_log[which(gene_raw == sym), , drop = FALSE], na.rm = TRUE)
  
  # Average duplicate libraries for BACI165 (BACI165_1 + BACI165_2)
  pt_expr <- map_dfc(all_syms, ~ tibble(!!.x := get_g(.x))) %>%
    mutate(Patient_ID = map_tbl$Patient_ID) %>%
    group_by(Patient_ID) %>%
    summarise(n_libs = n(), across(all_of(all_syms), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  
  cat(sprintf("[1] Libraries matched: %d | Unique patients: %d | Patients averaged (>1 lib): %d (%s)\n\n",
              nrow(map_tbl), nrow(pt_expr), sum(pt_expr$n_libs > 1),
              paste(pt_expr$Patient_ID[pt_expr$n_libs > 1], collapse = ", ")))
  
  # Deduplicate clinical metadata per unique patient
  clin_pt <- pheno_raw %>%
    group_by(Patient_ID) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      OS_months     = suppressWarnings(as.numeric(`overall survival`)) / 30.4375,
      OS_event      = case_when(tolower(alive) == "no" ~ 1L, tolower(alive) == "yes" ~ 0L, TRUE ~ NA_integer_),
      PFS_months    = suppressWarnings(as.numeric(pfs)) / 30.4375,
      PFS_event     = case_when(tolower(progressed) == "yes" ~ 1L, tolower(progressed) == "no" ~ 0L, TRUE ~ NA_integer_),
      binaryResponse = case_when(
        toupper(io.response) %in% c("CR", "PR") ~ "CR/PR",
        toupper(io.response) %in% c("SD", "PD") ~ "SD/PD",
        TRUE ~ NA_character_
      ),
      TMB          = suppressWarnings(as.numeric(tmb)),
      Age          = suppressWarnings(as.numeric(age)),
      Sex          = factor(toupper(gender), levels = c("F", "M")),
      Primary_Site = ifelse(tolower(`primary tumor location`) == "bladder", "Bladder", "Upper Tract"),
      Liver_Met    = factor(toupper(met.liver.cumul), levels = c("N", "Y")),
      IO_Therapy   = trimws(io.therapy),
      IO_Line      = suppressWarnings(as.numeric(io.lot)),
      ecog_clean   = ifelse(toupper(trimws(ecog)) %in% c("", "NA", "UNKNOWN"), NA_character_, trimws(ecog)),
      ECOG         = factor(ecog_clean, levels = c("0", "1", "2", "3")),
      ECOG_u       = fct_na_value_to_level(ECOG, level = "Unknown")
    )
  
  gse_all <- pt_expr %>%
    inner_join(clin_pt, by = "Patient_ID") %>%
    mutate(
      APM_raw  = rowMeans(across(all_of(apm_syms)), na.rm = TRUE),
      APM_z    = rowMeans(across(all_of(apm_syms), ~ as.numeric(scale(.x))), na.rm = TRUE),
      IFNG_sig = rowMeans(across(all_of(ifn_syms), ~ as.numeric(scale(.x))), na.rm = TRUE)
    )
  
  cat("[2] Spearman Correlations (Unique Patients n =", nrow(gse_all), "):\n")
  print(round(cor(gse_all %>% select(APM_raw, APM_z, IFNG_sig, PTPRC, CD8A, TMB),
                  method = "spearman", use = "pairwise.complete.obs"), 3))
  
  # Main 4-group dataset (n = 88 unique patients with TMB & OS)
  gse_4g <- gse_all %>%
    filter(!is.na(TMB), !is.na(APM_raw), !is.na(OS_months), OS_months > 0, !is.na(OS_event)) %>%
    mutate(
      TMB_group = factor(ifelse(TMB >= median(TMB), "High TMB", "Low TMB"), levels = c("Low TMB", "High TMB")),
      APM_group = factor(ifelse(APM_raw >= median(APM_raw), "High APM", "Low APM"), levels = c("Low APM", "High APM")),
      Group = factor(
        paste(TMB_group, APM_group, sep = " + "),
        levels = c("High TMB + High APM", "High TMB + Low APM", "Low TMB + High APM", "Low TMB + Low APM")
      ),
      TMB10_group = factor(ifelse(TMB >= 10, "TMB>=10", "TMB<10"), levels = c("TMB<10", "TMB>=10")),
      Group_TMB10 = factor(
        paste(TMB10_group, APM_group, sep = " + "),
        levels = c("TMB>=10 + High APM", "TMB>=10 + Low APM", "TMB<10 + High APM", "TMB<10 + Low APM")
      ),
      z_logTMB  = as.numeric(scale(log1p(TMB))),
      z_APM_raw = as.numeric(scale(APM_raw))
    )
  
  cat(sprintf("\n[3] 4-Group Stratification (n = %d unique patients, deaths = %d | Median TMB = %.2f | Median APM = %.2f):\n",
              nrow(gse_4g), sum(gse_4g$OS_event == 1), median(gse_4g$TMB), median(gse_4g$APM_raw)))
  print(table(gse_4g$Group))
  cat("  IO Therapy breakdown (n = 88):\n"); print(table(gse_4g$IO_Therapy))
  cat("  Primary Site breakdown (n = 88):\n"); print(table(gse_4g$Primary_Site))
  
  # ORR
  orr_df <- gse_4g %>% filter(!is.na(binaryResponse))
  orr_sum <- orr_df %>%
    group_by(Group) %>%
    summarise(n_total = n(), n_resp = sum(binaryResponse == "CR/PR"), ORR_pct = round(n_resp / n_total * 100, 1), .groups = "drop")
  p_orr_all <- fisher.test(table(orr_df$Group, orr_df$binaryResponse), workspace = 2e8)$p.value
  orr_pair  <- orr_df %>% filter(Group %in% c("High TMB + High APM", "High TMB + Low APM"))
  p_orr_pair <- fisher.test(table(droplevels(orr_pair$Group), orr_pair$binaryResponse))$p.value
  cat(sprintf("\n[4] ORR (n = %d) | Overall Exact Fisher P = %.4g | High TMB High vs Low APM P = %.4g:\n",
              nrow(orr_df), p_orr_all, p_orr_pair))
  print(as.data.frame(orr_sum), row.names = FALSE)
  
  # OS: KM fixed timepoints, Log-rank, Univariable Cox, cox.zph, BH pairwise, 18-mo RMST
  fit_km <- survfit(Surv(OS_months, OS_event) ~ Group, data = gse_4g)
  sd_os  <- survdiff(Surv(OS_months, OS_event) ~ Group, data = gse_4g)
  cat("\n[5] Overall Survival (n =", nrow(gse_4g), ", events =", sum(gse_4g$OS_event == 1), "):\n")
  cat("  Overall Log-Rank P =", signif(1 - pchisq(sd_os$chisq, df = 3), 4), "\n")
  
  s_tp <- summary(fit_km, times = c(12, 18), extend = TRUE)
  tp_tbl <- tibble(
    Group = str_remove(as.character(s_tp$strata), "^Group="),
    Month = s_tp$time,
    Surv  = round(s_tp$surv * 100, 1),
    CI_95 = sprintf("%.1f–%.1f", s_tp$lower * 100, s_tp$upper * 100)
  )
  cat("  Fixed 12- & 18-Month OS (%):\n"); print(as.data.frame(tp_tbl), row.names = FALSE)
  
  fit_uni <- coxph(Surv(OS_months, OS_event) ~ Group, data = gse_4g)
  cat("\n  Univariable Cox:\n"); print(as.data.frame(tidy_cox(fit_uni)), row.names = FALSE)
  cat("  cox.zph:\n"); print(cox.zph(fit_uni))
  cat("\n  Pairwise Log-Rank (BH):\n"); print(pairwise_survdiff(Surv(OS_months, OS_event) ~ Group, data = gse_4g, p.adjust.method = "BH"))
  
  cat("\n  18-Month RMST (tau = 18 months):\n")
  rmst_88 <- calc_rmst_table(gse_4g, tau = 18)
  print(as.data.frame(rmst_88 %>% mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                                         across(c(P_unadj, P_BH), ~ signif(.x, 3)))), row.names = FALSE)
  
  # Multivariable Cox Models
  cat("\n[6] Multivariable Cox Models:\n")
  fit_mv_all <- coxph(Surv(OS_months, OS_event) ~ Group + Age + Sex + Liver_Met + Primary_Site + IO_Line, data = gse_4g)
  cat("  (a) Full Complete-Covariate Model (Age+Sex+Liver+Site+IO_Line; n =", nrow(gse_4g), ", events =", sum(gse_4g$OS_event == 1), "):\n")
  print(as.data.frame(tidy_cox(fit_mv_all)), row.names = FALSE)
  print(cox.zph(fit_mv_all))
  
  fit_mv_ecog_u <- coxph(Surv(OS_months, OS_event) ~ Group + Age + Sex + Liver_Met + Primary_Site + IO_Line + ECOG_u, data = gse_4g)
  cat("\n  (b) + ECOG Missing-Indicator Model (n =", nrow(gse_4g), "):\n")
  print(as.data.frame(tidy_cox(fit_mv_ecog_u)), row.names = FALSE)
  
  mv_cc <- gse_4g %>% filter(!is.na(ECOG))
  fit_mv_cc <- coxph(Surv(OS_months, OS_event) ~ Group + Age + Sex + Liver_Met + Primary_Site + IO_Line + ECOG, data = mv_cc)
  cat(sprintf("\n  (c) Complete-Case ECOG Model (n = %d, events = %d):\n", nrow(mv_cc), sum(mv_cc$OS_event == 1)))
  print(as.data.frame(tidy_cox(fit_mv_cc)), row.names = FALSE)
  
  # 1,000-Bootstrap Incremental Value Comparisons (matching IMvigor210 Table 2)
  cat("\n[7] Direct Nested Incremental Value (1,000x Bootstrap, n =", nrow(gse_4g), ", Clin = Age+Sex+Liver+Site+IO_Line):\n")
  clin_rhs <- "Age + Sex + Liver_Met + Primary_Site + IO_Line"
  models <- list(
    "Model A_cont: Clin + TMB (cont)"       = as.formula(paste("Surv(OS_months, OS_event) ~", clin_rhs, "+ z_logTMB")),
    "Model B_cont: Clin + TMB + APM (cont)" = as.formula(paste("Surv(OS_months, OS_event) ~", clin_rhs, "+ z_logTMB + z_APM_raw")),
    "Model A_cat : Clin + TMB (bin)"        = as.formula(paste("Surv(OS_months, OS_event) ~", clin_rhs, "+ TMB_group")),
    "Model B_cat : Clin + TMB + APM (bin)"  = as.formula(paste("Surv(OS_months, OS_event) ~", clin_rhs, "+ TMB_group + APM_group")),
    "Model C_cat : Clin + 4-Group"          = as.formula(paste("Surv(OS_months, OS_event) ~", clin_rhs, "+ Group"))
  )
  fits  <- lapply(models, function(f) coxph(f, data = gse_4g))
  boots <- lapply(models, function(f) boot_cindex_cox(f, gse_4g, B = 1000, seed = 2026))
  lrt_p <- c(
    NA,
    anova(fits[[1]], fits[[2]], test = "Chisq")[2, "Pr(>|Chi|)"],
    NA,
    anova(fits[[3]], fits[[4]], test = "Chisq")[2, "Pr(>|Chi|)"],
    anova(fits[[3]], fits[[5]], test = "Chisq")[2, "Pr(>|Chi|)"]
  )
  inc_out <- tibble(
    Model        = names(models),
    Apparent_C   = sapply(boots, `[[`, "Apparent_C"),
    Boot1000_C   = sapply(boots, `[[`, "Corrected_C"),
    Delta_C_Corr = round(c(0, boots[[2]]$Corrected_C - boots[[1]]$Corrected_C,
                           0, boots[[4]]$Corrected_C - boots[[3]]$Corrected_C,
                           boots[[5]]$Corrected_C - boots[[3]]$Corrected_C), 4),
    AIC          = round(sapply(fits, AIC), 2),
    LRT_vs_A_P   = signif(lrt_p, 3),
    Valid_Boots  = sapply(boots, `[[`, "Valid_Boots")
  )
  print(as.data.frame(inc_out), row.names = FALSE)
  
  # PFS & FDA TMB >= 10 Sensitivity
  pfs_df <- gse_4g %>% filter(!is.na(PFS_months), PFS_months > 0, !is.na(PFS_event))
  cat(sprintf("\n[8] PFS (n = %d, events = %d) | Log-Rank P = %.4g:\n",
              nrow(pfs_df), sum(pfs_df$PFS_event == 1),
              1 - pchisq(survdiff(Surv(PFS_months, PFS_event) ~ Group, data = pfs_df)$chisq, df = 3)))
  print(as.data.frame(tidy_cox(coxph(Surv(PFS_months, PFS_event) ~ Group, data = pfs_df))), row.names = FALSE)
  
  cat("\n[9] FDA Cutoff Sensitivity (TMB >= 10 mut/Mb x Median APM):\n")
  print(table(gse_4g$Group_TMB10))
  cat("  Log-Rank P =", signif(1 - pchisq(survdiff(Surv(OS_months, OS_event) ~ Group_TMB10, data = gse_4g)$chisq, df = 3), 4), "\n")
  print(as.data.frame(tidy_cox(coxph(Surv(OS_months, OS_event) ~ Group_TMB10, data = gse_4g))), row.names = FALSE)
  
  # Publication-Ready Figure (300 DPI)
  jco_cols <- c(
    "High TMB + High APM" = "#0073C2FF",
    "High TMB + Low APM"  = "#EFC000FF",
    "Low TMB + High APM"  = "#868686FF",
    "Low TMB + Low APM"   = "#CD534CFF"
  )
  
  p_orr <- ggplot(orr_sum, aes(x = Group, y = ORR_pct, fill = Group)) +
    geom_col(width = 0.62, color = "black", linewidth = 0.55) +
    geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", ORR_pct, n_resp, n_total)),
              vjust = -0.35, size = 3.8, fontface = "bold") +
    scale_fill_manual(values = jco_cols) +
    scale_y_continuous(limits = c(0, 52), breaks = seq(0, 50, by = 10), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Anti-PD-1/PD-L1 Response Rate by TMB & Bulk APM\n(GSE176307 Metastatic UC Cohort)",
      subtitle = sprintf("Overall exact Fisher's test: P = %.4f", p_orr_all),
      x = NULL, y = "Objective Response Rate (CR/PR, %)"
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, color = "grey35", hjust = 0.5),
      axis.text.x = element_text(angle = 22, hjust = 1, size = 10, color = "black"),
      legend.position = "none"
    )
  
  p_km <- ggsurvplot(
    fit_km, data = gse_4g,
    pval = TRUE, pval.coord = c(1.0, 0.14), pval.size = 4.6,
    risk.table = TRUE, risk.table.height = 0.27,
    risk.table.y.text.col = TRUE, risk.table.y.text = TRUE,
    palette = unname(jco_cols),
    legend.title = "", legend.labs = levels(gse_4g$Group),
    xlab = "Overall Survival (Months)", ylab = "Survival probability",
    title = "Overall Survival after Anti-PD-1/PD-L1 Therapy (GSE176307)",
    ggtheme = theme_classic(base_size = 11.5) +
      theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
  )
  p_km$plot <- p_km$plot + guides(colour = guide_legend(nrow = 2, byrow = TRUE))
  
  ggsave("GSE176307_ORR_Final.png", p_orr, width = 6.8, height = 5.9, dpi = 300, bg = "white")
  png("GSE176307_OS_Final.png", width = 7.2, height = 5.9, units = "in", res = 300)
  print(p_km)
  dev.off()
  
  im_a <- image_read("GSE176307_ORR_Final.png")
  im_b <- image_read("GSE176307_OS_Final.png")
  rel_w <- c(image_info(im_a)$width / image_info(im_a)$height,
             image_info(im_b)$width / image_info(im_b)$height)
  fig3_gse <- plot_grid(
    ggdraw() + draw_image(im_a),
    ggdraw() + draw_image(im_b),
    ncol = 2, labels = c("A", "B"), label_size = 20, label_fontface = "bold",
    align = "h", rel_widths = rel_w
  )
  ggsave("Submission_Figures/Figure_3_GSE176307.png", fig3_gse, width = 14.6, height = 6.0, dpi = 300, bg = "white")
  
  cat("\n========================================================================\n")
  cat("FINAL VALIDATION COMPLETED. Saved:", report_file, "and Submission_Figures/Figure_3_GSE176307.png\n")
  cat("========================================================================\n")
}, finally = {
  while (sink.number() > 0) sink()
})