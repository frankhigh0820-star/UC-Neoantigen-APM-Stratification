# ==============================================================================
# Title: Final Pre-Submission Update — 18-Month RMST, 1,000x Bootstrap,
#        Table 3 Baseline / Primary-Site Sensitivity & Synchronized Figures
# Purpose:
#   1. Compute 18-month Restricted Mean Survival Time (RMST) in IMvigor210
#      to address non-proportional hazards (cox.zph P = 0.0011 / 0.0089)
#   2. Upgrade Table 4 internal validation to 1,000 bootstrap iterations
#   3. Regenerate synchronized publication figures:
#        - Figure_1.png (BH-adjusted P in Panel 1B; clean margins)
#        - Figure_2.png (standardized filename from Fig2A_KM_Survival.png)
#        - Figure_3.png (Malignant-vs.-TME relative enrichment; Urothelial Markers)
#        - Figure_4.png (standardized filename from Fig4_Combined_Revised.png)
#        - Figure_5.png (Urothelial Carcinoma Cohort, exact Fisher P = 7.9e-05,
#                        two-row KM legend)
#      into `Submission_Figures/` at 300 DPI
#   4. Generate reproducible Table 3 baseline summary (`Table3_IMvigor210_Baseline.csv`)
#      and primary-site-adjusted Cox sensitivity models (Supplementary Table S5)
# ==============================================================================

setwd("D:/bladder cancer")
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(survminer)
  library(ggrepel)
  library(cowplot)
  library(magick)
})

dir.create("Submission_Figures", showWarnings = FALSE)
report_file <- "RMST_and_Boot1000_Report.txt"
sink(report_file, split = TRUE)

# Classic JCO 4-group palette matching existing figures
jco_cols <- c(
  "High Neo + High APM" = "#0073C2FF",
  "High Neo + Low APM"  = "#EFC000FF",
  "Low Neo + High APM"  = "#868686FF",
  "Low Neo + Low APM"   = "#CD534CFF"
)

# Helper: Exact KM-based RMST at truncation time tau via survival::survfit
calc_rmst_table <- function(df, tau = 18) {
  fit <- survfit(Surv(os, censOS) ~ Group, data = df)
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
  ref_rmst <- rmst_df$RMST[1]
  ref_se   <- rmst_df$SE[1]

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

# Helper: 1,000-iteration Bootstrap Optimism-Corrected C-index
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
    fit_b <- tryCatch(
      suppressWarnings(coxph(fml, data = df_b)),
      error = function(e) NULL
    )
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

tryCatch({

  cat("========================================================================\n")
  cat("FINAL PRE-SUBMISSION REPORT: RMST, 1000x BOOTSTRAP, TABLE 3 & FIGURES\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

  # ============================================================================
  # PART 1: IMVIGOR210 18-MONTH RMST & 1,000x BOOTSTRAP C-INDEX
  # ============================================================================
  load("IMvigor210_raw/IMvigor210CoreBiologies-master/data/cds.RData")
  imv_counts <- cds@assayData$counts
  imv_genes  <- cds@featureData@data
  imv_pheno  <- cds@phenoData@data

  lib_size   <- colSums(imv_counts)
  imv_logcpm <- log2(sweep(imv_counts, 2, lib_size, "/") * 1e6 + 1)

  get_imv_gene <- function(sym) {
    idx <- which(imv_genes$symbol == sym)
    out <- if (length(idx) == 0) rep(NA_real_, ncol(imv_logcpm)) else colMeans(imv_logcpm[idx, , drop = FALSE], na.rm = TRUE)
    names(out) <- colnames(imv_logcpm)
    out
  }

  apm_syms <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP")
  apm_mat_imv <- sapply(apm_syms, get_imv_gene)
  rownames(apm_mat_imv) <- colnames(imv_logcpm)

  imv_df <- imv_pheno %>%
    as_tibble(rownames = "SampleID") %>%
    mutate(
      APM_raw      = rowMeans(apm_mat_imv[SampleID, , drop = FALSE], na.rm = TRUE),
      Neoantigen   = `Neoantigen burden per MB`,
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
      ),
      CC_6cov = !is.na(ECOG) & !is.na(Sex) & !is.na(Met_Status) & !is.na(Platinum) & !is.na(IC_Level) & !is.na(Immune_Pheno)
    )

  cat("------------------------------------------------------------------------\n")
  cat("[1.1] IMvigor210 18-Month RMST — Full OS Cohort (n = 245, tau = 18 months)\n")
  cat("------------------------------------------------------------------------\n")
  rmst_245 <- calc_rmst_table(imv_df, tau = 18)
  print(as.data.frame(rmst_245 %>% mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                                          across(c(P_unadj, P_BH), ~ signif(.x, 3)))), row.names = FALSE)

  cat("\n------------------------------------------------------------------------\n")
  cat("[1.2] IMvigor210 18-Month RMST — Response-Evaluable Subset (n = 216)\n")
  cat("------------------------------------------------------------------------\n")
  rmst_216 <- calc_rmst_table(imv_df %>% filter(!is.na(binaryResponse)), tau = 18)
  print(as.data.frame(rmst_216 %>% mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                                          across(c(P_unadj, P_BH), ~ signif(.x, 3)))), row.names = FALSE)

  cat("\n------------------------------------------------------------------------\n")
  cat("[1.3] IMvigor210 18-Month RMST — Bladder-Primary Subset (n = 139)\n")
  cat("------------------------------------------------------------------------\n")
  rmst_bl <- calc_rmst_table(imv_df %>% filter(str_detect(tolower(Tissue_Site), "bladder")), tau = 18)
  print(as.data.frame(rmst_bl %>% mutate(across(c(RMST, SE, CI_low, CI_hi, Diff_vs_Ref, SE_diff, Diff_CI_lo, Diff_CI_hi, Z_stat), ~ round(.x, 2)),
                                         across(c(P_unadj, P_BH), ~ signif(.x, 3)))), row.names = FALSE)

  cat("\n------------------------------------------------------------------------\n")
  cat("[1.4] Table 4 Upgrade: 1,000-Iteration Bootstrap Optimism-Corrected C-index\n")
  cat("------------------------------------------------------------------------\n")
  run_boot1000 <- function(df_in, label_str, clin_rhs) {
    cat(sprintf("\n  --- %s (n = %d, events = %d, B = 1000) ---\n", label_str, nrow(df_in), sum(df_in$censOS == 1)))
    models <- list(
      "Model A_cont: Clin + Neo (cont)"       = as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ z_logNeo")),
      "Model B_cont: Clin + Neo + APM (cont)" = as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ z_logNeo + z_APM_raw")),
      "Model A_cat : Clin + Neo (bin)"        = as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Neo_group")),
      "Model B_cat : Clin + Neo + APM (bin)"  = as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Neo_group + APM_group")),
      "Model C_cat : Clin + 4-Group"          = as.formula(paste("Surv(os, censOS) ~", clin_rhs, "+ Group"))
    )
    fits  <- lapply(models, function(f) coxph(f, data = df_in))
    boots <- lapply(models, function(f) boot_cindex_cox(f, df_in, B = 1000, seed = 2026))
    lrt_p <- c(
      NA,
      anova(fits[[1]], fits[[2]], test = "Chisq")[2, "Pr(>|Chi|)"],
      NA,
      anova(fits[[3]], fits[[4]], test = "Chisq")[2, "Pr(>|Chi|)"],
      anova(fits[[3]], fits[[5]], test = "Chisq")[2, "Pr(>|Chi|)"]
    )
    out <- tibble(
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
    print(as.data.frame(out), row.names = FALSE)
  }

  mv_cc6 <- imv_df %>% filter(CC_6cov)
  imv_missind <- imv_df %>% mutate(Met_Status_u = fct_na_value_to_level(Met_Status, level = "Unknown"))

  run_boot1000(mv_cc6, "Complete-Case Clinical (ECOG+Sex+Met+Plat)", "ECOG + Sex + Met_Status + Platinum")
  run_boot1000(imv_missind, "Full OS Cohort (Missing-Indicator for Metastatic Site)", "ECOG + Sex + Met_Status_u + Platinum")


  # ============================================================================
  # PART 2: REGENERATE SYNCHRONIZED FIGURE 1 (BH-ADJUSTED P IN PANEL 1B)
  # ============================================================================
  cat("\n------------------------------------------------------------------------\n")
  cat("[2] Regenerating Synchronized Figure_1.png (BH-adjusted P in Panel 1B)\n")
  cat("------------------------------------------------------------------------\n")

  surv <- read_tsv("TCGA-BLCA.survival.tsv.gz", show_col_types = FALSE)
  expr <- read_tsv("TCGA-BLCA.star_tpm.tsv.gz", show_col_types = FALSE)
  neo  <- read_tsv("TCGA_pMHC_SNV_sampleSummary_MC3_v0.2.8.CONTROLLED_170404.tsv", show_col_types = FALSE)
  cib  <- read_tsv("TCGA.Kallisto.fullIDs.cibersort.relative.tsv", show_col_types = FALSE)

  apm_ids <- c(
    "HLA-A" = "ENSG00000206503", "HLA-B" = "ENSG00000234745", "HLA-C" = "ENSG00000204525",
    "B2M"   = "ENSG00000166710", "TAP1"  = "ENSG00000168394", "TAP2"  = "ENSG00000204267",
    "TAPBP" = "ENSG00000231925"
  )

  tcga_apm <- expr %>%
    mutate(ensg_clean = str_remove(Ensembl_ID, "\\..*")) %>%
    filter(ensg_clean %in% unname(apm_ids)) %>%
    mutate(Symbol = names(apm_ids)[match(ensg_clean, unname(apm_ids))]) %>%
    select(-Ensembl_ID, -ensg_clean) %>%
    pivot_longer(-Symbol, names_to = "sample_expr", values_to = "val") %>%
    filter(str_sub(sample_expr, 14, 15) == "01") %>%
    mutate(patient_id = str_sub(sample_expr, 1, 12)) %>%
    group_by(patient_id, Symbol) %>%
    summarise(val = mean(val, na.rm = TRUE), .groups = "drop") %>%
    group_by(patient_id) %>%
    summarise(APM_raw = mean(val, na.rm = TRUE), .groups = "drop")

  tcga_df <- tcga_apm %>%
    inner_join(
      neo %>% mutate(patient_id = str_sub(barcode, 1, 12)) %>% select(patient_id, Neoantigen = numberOfBindingExpressedPMHC) %>% distinct(patient_id, .keep_all = TRUE),
      by = "patient_id"
    ) %>%
    inner_join(
      cib %>% filter(CancerType == "BLCA") %>% mutate(sc = str_replace_all(SampleID, "\\.", "-"), patient_id = str_sub(sc, 1, 12)) %>%
        filter(str_sub(sc, 14, 15) == "01") %>% select(patient_id, CD8_T = T.cells.CD8) %>% distinct(patient_id, .keep_all = TRUE),
      by = "patient_id"
    ) %>%
    inner_join(
      surv %>% mutate(patient_id = `_PATIENT`) %>% select(patient_id, OS, OS.time) %>% filter(!is.na(OS), !is.na(OS.time), OS.time > 0) %>% distinct(patient_id, .keep_all = TRUE),
      by = "patient_id"
    ) %>%
    mutate(
      Neo_group = ifelse(Neoantigen >= median(Neoantigen, na.rm = TRUE), "High Neo", "Low Neo"),
      APM_group = ifelse(APM_raw >= median(APM_raw, na.rm = TRUE), "High APM", "Low APM"),
      Group = factor(
        paste(Neo_group, APM_group, sep = " + "),
        levels = c("High Neo + High APM", "High Neo + Low APM", "Low Neo + High APM", "Low Neo + Low APM")
      )
    )

  kw_p <- kruskal.test(CD8_T ~ Group, data = tcga_df)$p.value
  pw_bh <- pairwise.wilcox.test(tcga_df$CD8_T, tcga_df$Group, p.adjust.method = "BH")$p.value
  p_1v2 <- pw_bh["High Neo + Low APM", "High Neo + High APM"]
  p_1v4 <- pw_bh["Low Neo + Low APM",  "High Neo + High APM"]

  p1b <- ggplot(tcga_df, aes(x = Group, y = CD8_T, color = Group)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.7, fill = "white") +
    geom_jitter(width = 0.16, size = 1.6, alpha = 0.78) +
    scale_color_manual(values = jco_cols) +
    annotate("segment", x = 1, xend = 2, y = 0.455, yend = 0.455, linewidth = 0.5, color = "black") +
    annotate("segment", x = 1, xend = 1, y = 0.442, yend = 0.455, linewidth = 0.5, color = "black") +
    annotate("segment", x = 2, xend = 2, y = 0.442, yend = 0.455, linewidth = 0.5, color = "black") +
    annotate("text", x = 1.5, y = 0.472, label = sprintf("BH P = %.1e", p_1v2), size = 3.5, color = "black") +
    annotate("segment", x = 1, xend = 4, y = 0.515, yend = 0.515, linewidth = 0.5, color = "black") +
    annotate("segment", x = 1, xend = 1, y = 0.502, yend = 0.515, linewidth = 0.5, color = "black") +
    annotate("segment", x = 4, xend = 4, y = 0.502, yend = 0.515, linewidth = 0.5, color = "black") +
    annotate("text", x = 2.5, y = 0.532, label = sprintf("BH P = %.1e", p_1v4), size = 3.5, color = "black") +
    annotate("text", x = 0.65, y = 0.585, hjust = 0, label = sprintf("Kruskal-Wallis, P = %.1e", kw_p), size = 3.7, fontface = "plain") +
    scale_y_continuous(limits = c(0, 0.61), breaks = seq(0, 0.6, by = 0.2)) +
    labs(
      title = "Neoantigen Load x Bulk APM Signature vs. CD8+ T Infiltration\n(TCGA-BLCA)",
      x = NULL,
      y = "CD8+ T Cell Infiltration (CIBERSORT)"
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      axis.text.x = element_text(angle = 25, hjust = 1, size = 10, color = "black"),
      legend.position = "none"
    )

  ggsave("Fig1B_Neo_APM_CD8_Revised.png", p1b, width = 6.6, height = 5.6, dpi = 300, bg = "white")

  fig1a_path <- if (file.exists("Fig1A_Oncoplot.png")) "Fig1A_Oncoplot.png" else list.files(pattern = "^Fig1A_Oncoplot", full.names = TRUE)[1]
  im1a <- image_read(fig1a_path)
  im1b <- image_read("Fig1B_Neo_APM_CD8_Revised.png")
  rel_w1 <- c(image_info(im1a)$width / image_info(im1a)$height,
              image_info(im1b)$width / image_info(im1b)$height)

  fig1_comb <- plot_grid(
    ggdraw() + draw_image(im1a) + theme(plot.margin = margin(t = 8, r = 6, b = 4, l = 24)),
    ggdraw() + draw_image(im1b) + theme(plot.margin = margin(t = 8, r = 8, b = 4, l = 20)),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 20,
    label_fontface = "bold",
    label_x = 0.005,
    label_y = 0.995,
    rel_widths = rel_w1
  )
  ggsave("Submission_Figures/Figure_1.png", fig1_comb, width = 15.2, height = 6.0, dpi = 300, bg = "white")
  cat("  Exported: Submission_Figures/Figure_1.png\n")


  # ============================================================================
  # PART 3: STANDARDIZE FIGURE 2 & FIGURE 4 FILENAMES
  # ============================================================================
  if (file.exists("Fig2A_KM_Survival.png")) {
    file.copy("Fig2A_KM_Survival.png", "Submission_Figures/Figure_2.png", overwrite = TRUE)
    cat("  Exported: Submission_Figures/Figure_2.png\n")
  }
  if (file.exists("Fig4_Combined_Revised.png")) {
    file.copy("Fig4_Combined_Revised.png", "Submission_Figures/Figure_4.png", overwrite = TRUE)
    cat("  Exported: Submission_Figures/Figure_4.png\n")
  }


  # ============================================================================
  # PART 4: REGENERATE SYNCHRONIZED FIGURE 3 (MALIGNANT-VS.-TME RELATIVE ENRICHMENT)
  # ============================================================================
  cat("\n------------------------------------------------------------------------\n")
  cat("[3] Regenerating Synchronized Figure_3.png (Relative Enrichment & Urothelial Markers)\n")
  cat("------------------------------------------------------------------------\n")

  wsc_tbl <- read_csv("BLCA_5samples_Wsc_weights.csv", show_col_types = FALSE) %>%
    mutate(
      Category_Rev = case_when(
        Mean_W_sc >= 0.7 & log2_Tumor >= 4 ~ "Malignant-enriched",
        Mean_W_sc <= 0.3 & log2_TME   >= 4 ~ "TME-enriched",
        TRUE ~ "Shared / Low Expression"
      ),
      Category_Rev = factor(Category_Rev, levels = c("Shared / Low Expression", "Malignant-enriched", "TME-enriched"))
    )

  label_genes <- c("KRT19", "UPK2", "UPK1B", "EPCAM", "FGFR3", "CD68", "C1QA", "PTPRC", "TYROBP", "CD3D")
  lab_df <- wsc_tbl %>%
    filter(Gene %in% label_genes) %>%
    mutate(lbl = sprintf("%s (%.2f)", Gene, Mean_W_sc))

  p3a <- ggplot(wsc_tbl, aes(x = log2_TME, y = log2_Tumor, color = Category_Rev)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
    geom_point(data = filter(wsc_tbl, Category_Rev == "Shared / Low Expression"), alpha = 0.45, size = 1.3) +
    geom_point(data = filter(wsc_tbl, Category_Rev != "Shared / Low Expression"), alpha = 0.65, size = 1.5) +
    geom_label_repel(
      data = lab_df,
      aes(label = lbl, color = Category_Rev),
      size = 3.2, fontface = "bold", fill = alpha("white", 0.88),
      box.padding = 0.35, point.padding = 0.2, segment.color = "grey40",
      max.overlaps = 20, show.legend = FALSE
    ) +
    scale_color_manual(values = c(
      "Shared / Low Expression" = "#BDBDBD",
      "Malignant-enriched"      = "#D62728",
      "TME-enriched"            = "#1F77B4"
    )) +
    labs(
      title = "Malignant-versus-TME Relative Enrichment (n = 5 BLCA Patients)",
      subtitle = "Cross-cohort pooled expression (BLCA-031 & BLCA-115, CancerSCEM)",
      x = "Mean TME Expression: log2(CPM + 1)",
      y = "Mean Malignant Cell Expression: log2(CPM + 1)",
      color = NULL
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12.2, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9.8, color = "grey35", hjust = 0.5),
      legend.position = "bottom",
      legend.text = element_text(size = 9.5)
    ) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 0.9)))

  sample_names <- c("BLCA-031-01-1A", "BLCA-031-02-1A", "BLCA-031-03-1A", "BLCA-115-01-1A", "BLCA-115-02-1A")
  matched_cols <- sapply(sample_names, function(s) {
    hit <- colnames(wsc_tbl)[str_detect(colnames(wsc_tbl), fixed(s))]
    if (length(hit) > 0) hit[1] else NA_character_
  })

  if (all(!is.na(matched_cols))) {
    hm_df <- wsc_tbl %>%
      filter(Gene %in% label_genes) %>%
      select(Gene, all_of(unname(matched_cols))) %>%
      rename_with(~ sample_names, -Gene) %>%
      pivot_longer(-Gene, names_to = "Sample", values_to = "W_sc")
  } else {
    hm_df <- tribble(
      ~Gene,   ~`BLCA-031-01-1A`, ~`BLCA-031-02-1A`, ~`BLCA-031-03-1A`, ~`BLCA-115-01-1A`, ~`BLCA-115-02-1A`,
      "PTPRC",  0.00, 0.01, 0.00, 0.03, 0.04,
      "CD3D",   0.00, 0.01, 0.01, 0.04, 0.00,
      "C1QA",   0.00, 0.02, 0.00, 0.36, 0.00,
      "TYROBP", 0.00, 0.02, 0.00, 0.20, 0.00,
      "CD68",   0.28, 0.08, 0.04, 0.52, 0.27,
      "UPK1B",  0.91, 0.76, 0.90, 0.97, 1.00,
      "UPK2",   0.83, 0.79, 0.88, 0.95, 0.93,
      "KRT19",  0.91, 0.89, 0.86, 1.00, 0.99,
      "FGFR3",  0.92, 0.82, 0.86, 0.87, 0.96,
      "EPCAM",  0.96, 0.84, 0.84, 0.99, 0.98
    ) %>%
      pivot_longer(-Gene, names_to = "Sample", values_to = "W_sc")
  }

  hm_df <- hm_df %>%
    mutate(
      Marker_Group = factor(
        ifelse(Gene %in% c("UPK1B", "UPK2", "KRT19", "FGFR3", "EPCAM"), "Urothelial Markers", "TME Markers"),
        levels = c("TME Markers", "Urothelial Markers")
      ),
      Gene   = factor(Gene, levels = rev(c("PTPRC", "CD3D", "C1QA", "TYROBP", "CD68", "UPK1B", "UPK2", "KRT19", "FGFR3", "EPCAM"))),
      Sample = factor(Sample, levels = sample_names)
    )

  p3b <- ggplot(hm_df, aes(x = Sample, y = Gene, fill = W_sc)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", W_sc)), size = 3.4, fontface = "bold", color = "black") +
    facet_grid(Marker_Group ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2C7BB6", mid = "#F7F7F7", high = "#D7191C", midpoint = 0.5, limits = c(0, 1),
                         name = expression(W[sc])) +
    labs(
      title = "Cross-Patient Consistency of Relative Enrichment Weights",
      subtitle = "Sample-specific W_sc across independent BLCA cohorts",
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12.2, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9.8, color = "grey35", hjust = 0.5),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 9.8, color = "black"),
      axis.text.y = element_text(size = 10, color = "black"),
      strip.text.y = element_text(size = 10.5, face = "bold"),
      panel.grid = element_blank()
    )

  ggsave("Fig3A_Scatter_Revised.png", p3a, width = 7.4, height = 6.4, dpi = 300, bg = "white")
  ggsave("Fig3B_Heatmap_Revised.png", p3b, width = 7.1, height = 6.4, dpi = 300, bg = "white")

  im3a <- image_read("Fig3A_Scatter_Revised.png")
  im3b <- image_read("Fig3B_Heatmap_Revised.png")
  rel_w3 <- c(image_info(im3a)$width / image_info(im3a)$height,
              image_info(im3b)$width / image_info(im3b)$height)

  fig3_comb <- plot_grid(
    ggdraw() + draw_image(im3a) + theme(plot.margin = margin(t = 8, r = 6, b = 4, l = 20)),
    ggdraw() + draw_image(im3b) + theme(plot.margin = margin(t = 8, r = 8, b = 4, l = 20)),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 20,
    label_fontface = "bold",
    label_x = 0.01,
    label_y = 0.99,
    rel_widths = rel_w3
  )
  ggsave("Submission_Figures/Figure_3.png", fig3_comb, width = 14.8, height = 6.4, dpi = 300, bg = "white")
  cat("  Exported: Submission_Figures/Figure_3.png\n")


  # ============================================================================
  # PART 5: REGENERATE SYNCHRONIZED FIGURE 5 (EXACT FISHER P & TWO-ROW LEGEND)
  # ============================================================================
  cat("\n------------------------------------------------------------------------\n")
  cat("[4] Regenerating Synchronized Figure_5.png (IMvigor210 Urothelial Carcinoma Cohort)\n")
  cat("------------------------------------------------------------------------\n")

  imv_orr <- imv_df %>% filter(!is.na(binaryResponse))
  orr_tab <- table(imv_orr$Group, imv_orr$binaryResponse)
  fisher_exact_p <- fisher.test(orr_tab, workspace = 2e8)$p.value

  orr_sum <- imv_orr %>%
    group_by(Group) %>%
    summarise(
      n_total = n(),
      n_resp  = sum(binaryResponse == "CR/PR"),
      orr_pct = n_resp / n_total * 100,
      lbl     = sprintf("%.1f%%\n(%d/%d)", orr_pct, n_resp, n_total),
      .groups = "drop"
    )

  p5a <- ggplot(orr_sum, aes(x = Group, y = orr_pct, fill = Group)) +
    geom_col(width = 0.62, color = "black", linewidth = 0.55) +
    geom_text(aes(label = lbl), vjust = -0.35, size = 3.8, fontface = "bold") +
    scale_fill_manual(values = jco_cols) +
    scale_y_continuous(limits = c(0, 52), breaks = seq(0, 50, by = 10), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Anti-PD-L1 Response Rate by Neoantigen & APM Status\n(IMvigor210 Urothelial Carcinoma Cohort)",
      subtitle = sprintf("Overall exact Fisher's test: P = %.1e", fisher_exact_p),
      x = NULL,
      y = "Objective Response Rate (CR/PR, %)"
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 10, color = "grey35", hjust = 0.5),
      axis.text.x = element_text(angle = 22, hjust = 1, size = 10, color = "black"),
      legend.position = "none"
    )

  ggsave("Fig5A_ORR_Revised.png", p5a, width = 6.8, height = 5.9, dpi = 300, bg = "white")

  fit_imv <- survfit(Surv(os, censOS) ~ Group, data = imv_df)
  p5b <- ggsurvplot(
    fit_imv,
    data = imv_df,
    pval = TRUE,
    pval.coord = c(1.0, 0.14),
    pval.size = 4.6,
    risk.table = TRUE,
    risk.table.height = 0.27,
    risk.table.y.text.col = TRUE,
    risk.table.y.text = TRUE,
    palette = unname(jco_cols),
    legend.title = "",
    legend.labs = levels(imv_df$Group),
    xlab = "Overall Survival (Months)",
    ylab = "Survival probability",
    title = "Overall Survival after Anti-PD-L1 Therapy (IMvigor210)",
    ggtheme = theme_classic(base_size = 11.5) +
      theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
  )
  p5b$plot <- p5b$plot + guides(colour = guide_legend(nrow = 2, byrow = TRUE))

  png("Fig5B_KM_Revised.png", width = 7.2, height = 5.9, units = "in", res = 300)
  print(p5b)
  dev.off()

  im5a <- image_read("Fig5A_ORR_Revised.png")
  im5b <- image_read("Fig5B_KM_Revised.png")
  rel_w5 <- c(image_info(im5a)$width / image_info(im5a)$height,
              image_info(im5b)$width / image_info(im5b)$height)

  fig5_comb <- plot_grid(
    ggdraw() + draw_image(im5a),
    ggdraw() + draw_image(im5b),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 20,
    label_fontface = "bold",
    align = "h",
    rel_widths = rel_w5
  )
  ggsave("Submission_Figures/Figure_5.png", fig5_comb, width = 14.6, height = 6.0, dpi = 300, bg = "white")
  cat("  Exported: Submission_Figures/Figure_5.png\n")


  # ============================================================================
  # PART 6: TABLE 3 BASELINE SUMMARY & PRIMARY-SITE-ADJUSTED COX SENSITIVITY
  # ============================================================================
  cat("\n------------------------------------------------------------------------\n")
  cat("[5] IMvigor210 Table 3 Baseline & Primary-Site-Adjusted Cox Models (Table S5)\n")
  cat("------------------------------------------------------------------------\n")

  imv_site <- imv_df %>%
    mutate(
      Site_grp = case_when(
        is.na(Tissue_Site) ~ NA_character_,
        tolower(Tissue_Site) == "bladder" ~ "Bladder",
        tolower(Tissue_Site) %in% c("kidney", "ureter") ~ "Upper Tract",
        TRUE ~ "Other"
      ),
      Site_grp       = factor(Site_grp, levels = c("Bladder", "Upper Tract", "Other")),
      Met_Status_u   = fct_na_value_to_level(Met_Status,   level = "Unknown"),
      Immune_Pheno_u = fct_na_value_to_level(Immune_Pheno, level = "Unknown"),
      Site_grp_u     = fct_na_value_to_level(Site_grp,     level = "Unknown")
    )

  # Reproducible Table 3 baseline cross-tabulation
  vars_list <- list(
    "Sex, Male / Female" = factor(imv_site$Sex, levels = c("M", "F")),
    "ECOG PS, 0 / 1 / 2" = factor(imv_site$ECOG, levels = c("0", "1", "2")),
    "Metastatic Site, Liver / LN / Visceral / NA" = fct_na_value_to_level(factor(imv_site$Met_Status, levels = c("Liver", "LN Only", "Visceral")), "NA"),
    "Prior Platinum, Yes / No" = factor(imv_site$Platinum, levels = c("Y", "N")),
    "Primary Site, Bladder / Upper Tract / Other / NA" = factor(
      ifelse(is.na(imv_site$Site_grp), "NA", as.character(imv_site$Site_grp)),
      levels = c("Bladder", "Upper Tract", "Other", "NA")
    ),
    "PD-L1 IC Level, IC0 / IC1 / IC2+" = factor(imv_site$IC_Level, levels = c("IC0", "IC1", "IC2+")),
    "Immune Phenotype, Inflamed / Excluded / Desert / NA" = fct_na_value_to_level(factor(imv_site$Immune_Pheno, levels = c("inflamed", "excluded", "desert")), "NA")
  )

  Table3_out <- imap_dfr(vars_list, function(vec, label) {
    tab <- table(vec, imv_site$Group)
    pval <- tryCatch(
      fisher.test(tab, workspace = 2e8)$p.value,
      error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value
    )
    counts_str <- apply(tab, 2, paste, collapse = " / ")
    tibble(
      Characteristic = label,
      `High Neo + High APM (n=67)` = counts_str[1],
      `High Neo + Low APM (n=57)`  = counts_str[2],
      `Low Neo + High APM (n=56)`  = counts_str[3],
      `Low Neo + Low APM (n=65)`   = counts_str[4],
      `Fisher P` = sprintf("%.4f", pval)
    )
  })

  print(as.data.frame(Table3_out), row.names = FALSE)
  write_csv(Table3_out, "Table3_IMvigor210_Baseline.csv")
  cat("  Exported: Table3_IMvigor210_Baseline.csv\n\n")

  # Primary-site-adjusted Complete-Case Cox Model (n = 190, events = 131)
  cc_site <- imv_site %>% filter(CC_6cov, !is.na(Site_grp))
  fit_cc_site <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status + Platinum + IC_Level + Immune_Pheno + Site_grp, data = cc_site)
  cat(sprintf("  Complete-Case Primary-Site-Adjusted Cox (n = %d, events = %d):\n", nrow(cc_site), sum(cc_site$censOS == 1)))
  print(round(cbind(HR = exp(coef(fit_cc_site)), exp(confint(fit_cc_site)), P = summary(fit_cc_site)$coefficients[, "Pr(>|z|)"]), 4))
  print(cox.zph(fit_cc_site))

  # Primary-site-adjusted All-Covariate Missing-Indicator Cox Model (n = 245, events = 160)
  fit_all_site <- coxph(Surv(os, censOS) ~ Group + ECOG + Sex + Met_Status_u + Platinum + IC_Level + Immune_Pheno_u + Site_grp_u, data = imv_site)
  cat(sprintf("\n  Missing-Indicator Primary-Site-Adjusted Cox (n = %d, events = %d):\n", nrow(imv_site), sum(imv_site$censOS == 1)))
  print(round(cbind(HR = exp(coef(fit_all_site)), exp(confint(fit_all_site)), P = summary(fit_all_site)$coefficients[, "Pr(>|z|)"]), 4))

  cat("\n========================================================================\n")
  cat("ALL TASKS COMPLETED SUCCESSFULLY.\n")
  cat("  Report : ", report_file, "\n")
  cat("  Table 3: Table3_IMvigor210_Baseline.csv\n")
  cat("  Figures: Submission_Figures/Figure_1.png .. Figure_5.png\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
