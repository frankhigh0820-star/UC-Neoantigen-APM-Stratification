# ==============================================================================
# Title: TESLA Pan-Cancer Benchmark Rigorous Group-CV & DeLong Evaluation (Fig 4)
# Purpose: Address Peer-Review Critique 5:
#   1. Patient-grouped 5-fold CV (Group K-Fold by PATIENT_ID) to prevent leakage
#   2. Identical folds across models & strictly out-of-fold (OOF) predictions
#   3. Paired DeLong test + 95% CI for AUC difference
#   4. 10x repeated patient-grouped 5-fold CV (mean +/- SD)
#   5. Export clean `TESLA_CV_Report.txt` and upgraded `Fig4_Combined_Revised.png`
# ==============================================================================

setwd("D:/bladder cancer")
while (sink.number() > 0) sink()

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(xgboost)
  library(SHAPforxgboost)
  library(pROC)
  library(cowplot)
  library(magick)
})

report_file <- "TESLA_CV_Report.txt"
sink(report_file, split = TRUE)

tryCatch({

  cat("========================================================================\n")
  cat("TESLA PAN-CANCER BENCHMARK: PATIENT-GROUPED CROSS-VALIDATION REPORT\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("========================================================================\n\n")

  # 1. Load TESLA supplement-4 dataset
  raw_tesla <- read_excel("NIHMS1634895-supplement-4.xlsx", sheet = "master-bindings-selected")

  feature_cols <- c(
    "NETMHC_PAN_BINDING_AFFINITY",
    "TUMOR_ABUNDANCE",
    "BINDING_STABILITY",
    "FRAC_HYDROPHOBIC",
    "AGRETOPICITY",
    "FOREIGNNESS"
  )

  tesla_df <- raw_tesla %>%
    filter(!is.na(VALIDATED), !is.na(PATIENT_ID)) %>%
    mutate(
      y = as.integer(as.logical(VALIDATED)),
      PATIENT_ID = as.character(PATIENT_ID)
    ) %>%
    select(PMHC, PATIENT_ID, TISSUE_TYPE, y, all_of(feature_cols))

  cat("Total peptides with valid label:", nrow(tesla_df), "\n")
  cat("Unique patients:", n_distinct(tesla_df$PATIENT_ID), "\n")
  cat("Validated immunogenic peptides (y=1):", sum(tesla_df$y == 1),
      sprintf("(%.1f%%)\n", mean(tesla_df$y == 1) * 100))
  cat("Non-immunogenic peptides (y=0):", sum(tesla_df$y == 0),
      sprintf("(%.1f%%)\n\n", mean(tesla_df$y == 0) * 100))

  cat("Per-patient peptide & positive counts:\n")
  pt_summary <- tesla_df %>%
    group_by(PATIENT_ID, TISSUE_TYPE) %>%
    summarise(n_peptides = n(), n_pos = sum(y == 1), .groups = "drop")
  print(as.data.frame(pt_summary), row.names = FALSE)
  cat("\n")

  clean_names <- c(
    "NETMHC_PAN_BINDING_AFFINITY" = "Affinity_NetMHC",
    "TUMOR_ABUNDANCE"             = "Tumor_Abundance",
    "BINDING_STABILITY"           = "Binding_Stability",
    "FRAC_HYDROPHOBIC"            = "Hydrophobicity",
    "AGRETOPICITY"                = "Agretopicity",
    "FOREIGNNESS"                 = "Foreignness"
  )

  X_mat <- tesla_df %>%
    select(all_of(feature_cols)) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.matrix()
  colnames(X_mat) <- unname(clean_names[colnames(X_mat)])
  y_vec <- tesla_df$y
  pts   <- tesla_df$PATIENT_ID

  # Helper: Create patient-grouped K-fold assignment (stratified by patient-level positive presence)
  make_patient_folds <- function(patient_ids, y_bin, k = 5, seed = 2026) {
    set.seed(seed)
    pt_df <- tibble(pt = patient_ids, y = y_bin) %>%
      group_by(pt) %>%
      summarise(has_pos = as.integer(sum(y) > 0), n_pep = n(), .groups = "drop") %>%
      slice_sample(prop = 1) %>%
      arrange(desc(has_pos), desc(n_pep)) %>%
      mutate(fold = rep(1:k, length.out = n()))
    pt_df$fold[match(patient_ids, pt_df$pt)]
  }

  # Helper: Run one complete patient-grouped 5-fold CV returning OOF predictions
  run_group_cv <- function(X, y, patient_ids, k = 5, seed = 2026) {
    folds <- make_patient_folds(patient_ids, y, k = k, seed = seed)
    oof_xgb  <- rep(NA_real_, length(y))
    oof_aff  <- rep(NA_real_, length(y))
    oof_glm  <- rep(NA_real_, length(y))

    for (f in 1:k) {
      tr <- which(folds != f)
      va <- which(folds == f)

      # 1. Multi-feature XGBoost (trained strictly inside training fold)
      dtr <- xgb.DMatrix(data = X[tr, , drop = FALSE], label = y[tr])
      dva <- xgb.DMatrix(data = X[va, , drop = FALSE])
      set.seed(seed + f)
      mod_xgb <- xgb.train(
        params = list(
          objective = "binary:logistic",
          max_depth = 3,
          eta = 0.05,
          subsample = 0.8,
          colsample_bytree = 0.8
        ),
        data = dtr,
        nrounds = 80,
        verbose = 0
      )
      oof_xgb[va] <- predict(mod_xgb, dva)

      # 2. Affinity-only baseline (log10-transformed NetMHC affinity logistic model on identical folds)
      tr_df <- tibble(y = y[tr], log_aff = log10(pmax(X[tr, "Affinity_NetMHC"], 1e-3)))
      va_df <- tibble(log_aff = log10(pmax(X[va, "Affinity_NetMHC"], 1e-3)))
      mod_aff <- glm(y ~ log_aff, data = tr_df, family = binomial())
      oof_aff[va] <- predict(mod_aff, newdata = va_df, type = "response")

      # 3. Multivariable Logistic Regression comparator on identical folds (median-imputed inside fold)
      X_tr_imp <- X[tr, , drop = FALSE]
      X_va_imp <- X[va, , drop = FALSE]
      for (j in seq_len(ncol(X_tr_imp))) {
        med_j <- median(X_tr_imp[, j], na.rm = TRUE)
        X_tr_imp[is.na(X_tr_imp[, j]), j] <- med_j
        X_va_imp[is.na(X_va_imp[, j]), j] <- med_j
      }
      mod_glm <- glm(y[tr] ~ ., data = as.data.frame(X_tr_imp), family = binomial())
      oof_glm[va] <- predict(mod_glm, newdata = as.data.frame(X_va_imp), type = "response")
    }

    list(folds = folds, oof_xgb = oof_xgb, oof_aff = oof_aff, oof_glm = oof_glm)
  }

  # 2. Primary Patient-Grouped 5-Fold CV (seed = 2026)
  primary_cv <- run_group_cv(X_mat, y_vec, pts, k = 5, seed = 2026)

  roc_xgb <- roc(y_vec, primary_cv$oof_xgb, quiet = TRUE)
  roc_aff <- roc(y_vec, primary_cv$oof_aff, quiet = TRUE)
  roc_glm <- roc(y_vec, primary_cv$oof_glm, quiet = TRUE)

  ci_xgb <- as.numeric(ci.auc(roc_xgb, method = "delong"))
  ci_aff <- as.numeric(ci.auc(roc_aff, method = "delong"))
  ci_glm <- as.numeric(ci.auc(roc_glm, method = "delong"))

  delong_xgb_vs_aff <- roc.test(roc_xgb, roc_aff, method = "delong", paired = TRUE)
  delong_glm_vs_aff <- roc.test(roc_glm, roc_aff, method = "delong", paired = TRUE)

  cat("------------------------------------------------------------------------\n")
  cat("[1] Primary Patient-Grouped 5-Fold OOF Performance (Seed = 2026)\n")
  cat("------------------------------------------------------------------------\n")
  cat(sprintf("  Multi-Feature XGBoost : AUC = %.3f (95%% CI: %.3f - %.3f)\n", ci_xgb[2], ci_xgb[1], ci_xgb[3]))
  cat(sprintf("  Multi-Feature Logistic: AUC = %.3f (95%% CI: %.3f - %.3f)\n", ci_glm[2], ci_glm[1], ci_glm[3]))
  cat(sprintf("  Affinity-Only Baseline: AUC = %.3f (95%% CI: %.3f - %.3f)\n", ci_aff[2], ci_aff[1], ci_aff[3]))
  cat(sprintf("  Paired DeLong Test (XGBoost vs. Affinity): delta_AUC = %+.3f, Z = %.3f, P = %.4g\n",
              ci_xgb[2] - ci_aff[2], unname(delong_xgb_vs_aff$statistic), delong_xgb_vs_aff$p.value))
  cat(sprintf("  Paired DeLong Test (Logistic vs. Affinity): delta_AUC = %+.3f, Z = %.3f, P = %.4g\n\n",
              ci_glm[2] - ci_aff[2], unname(delong_glm_vs_aff$statistic), delong_glm_vs_aff$p.value))

  # 3. 10x Repeated Patient-Grouped 5-Fold CV Stability Check
  cat("------------------------------------------------------------------------\n")
  cat("[2] 10x Repeated Patient-Grouped 5-Fold CV Stability (Seeds 2021..2030)\n")
  cat("------------------------------------------------------------------------\n")
  rep_res <- map_dfr(2021:2030, function(sd) {
    cv_i <- run_group_cv(X_mat, y_vec, pts, k = 5, seed = sd)
    r_x  <- roc(y_vec, cv_i$oof_xgb, quiet = TRUE)
    r_a  <- roc(y_vec, cv_i$oof_aff, quiet = TRUE)
    r_g  <- roc(y_vec, cv_i$oof_glm, quiet = TRUE)
    dt   <- roc.test(r_x, r_a, method = "delong", paired = TRUE)
    tibble(
      Seed      = sd,
      AUC_XGB   = as.numeric(auc(r_x)),
      AUC_GLM   = as.numeric(auc(r_g)),
      AUC_Aff   = as.numeric(auc(r_a)),
      Delta_XGB = AUC_XGB - AUC_Aff,
      DeLong_P  = dt$p.value
    )
  })
  print(as.data.frame(rep_res %>% mutate(across(where(is.numeric) & !Seed, ~ round(.x, 4)))), row.names = FALSE)
  cat(sprintf("\n  10-Repeat Summary -> XGBoost AUC: %.3f +/- %.3f | Logistic AUC: %.3f +/- %.3f | Affinity AUC: %.3f +/- %.3f\n",
              mean(rep_res$AUC_XGB), sd(rep_res$AUC_XGB),
              mean(rep_res$AUC_GLM), sd(rep_res$AUC_GLM),
              mean(rep_res$AUC_Aff), sd(rep_res$AUC_Aff)))
  cat(sprintf("  Mean Delta AUC (XGBoost - Affinity): %+.3f +/- %.3f (Median DeLong P = %.4g)\n\n",
              mean(rep_res$Delta_XGB), sd(rep_res$Delta_XGB), median(rep_res$DeLong_P)))

  # 4. Generate Upgraded Fig 4A (Out-of-Fold ROC with non-overlapping annotation)
  roc_df <- bind_rows(
    tibble(
      FPR   = 1 - roc_xgb$specificities,
      TPR   = roc_xgb$sensitivities,
      Model = sprintf("Multi-Feature XGBoost (AUC = %.3f, 95%% CI %.3f–%.3f)", ci_xgb[2], ci_xgb[1], ci_xgb[3])
    ),
    tibble(
      FPR   = 1 - roc_glm$specificities,
      TPR   = roc_glm$sensitivities,
      Model = sprintf("Multi-Feature Logistic (AUC = %.3f, 95%% CI %.3f–%.3f)", ci_glm[2], ci_glm[1], ci_glm[3])
    ),
    tibble(
      FPR   = 1 - roc_aff$specificities,
      TPR   = roc_aff$sensitivities,
      Model = sprintf("Affinity-Only Baseline (AUC = %.3f, 95%% CI %.3f–%.3f)", ci_aff[2], ci_aff[1], ci_aff[3])
    )
  ) %>%
    mutate(Model = factor(Model, levels = unique(Model)))

  p4a_rev <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Model, linetype = Model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey55") +
    geom_line(linewidth = 1.05) +
    scale_color_manual(values = c("#D62728", "#2CA02C", "#1F77B4")) +
    scale_linetype_manual(values = c("solid", "dashed", "solid")) +
    annotate(
      "text", x = 0.50, y = 0.36, hjust = 0, size = 3.4, fontface = "bold",
      label = sprintf("Patient-Grouped 5-Fold OOF\nPaired DeLong P = %.3f\n(n = %d peptides, %d patients)",
                      delong_xgb_vs_aff$p.value, nrow(tesla_df), n_distinct(pts))
    ) +
    labs(
      title = "Out-of-Fold Neoantigen Immunogenicity Prediction\n(TESLA Pan-Cancer Benchmark)",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)",
      color = "", linetype = ""
    ) +
    theme_classic(base_size = 11.5) +
    theme(
      plot.title = element_text(size = 12.5, face = "bold", hjust = 0.5),
      legend.position = c(0.52, 0.11),
      legend.background = element_rect(fill = alpha("white", 0.85), color = "grey80", linewidth = 0.3),
      legend.text = element_text(size = 8.5)
    )

  ggsave("Fig4A_ROC_Revised.png", p4a_rev, width = 7.2, height = 5.8, dpi = 300)

  # 5. SHAP Feature Attribution on Full TESLA Matrix
  dfull <- xgb.DMatrix(data = X_mat, label = y_vec)
  set.seed(2026)
  full_model <- xgb.train(
    params = list(
      objective = "binary:logistic",
      max_depth = 3,
      eta = 0.05,
      subsample = 0.8,
      colsample_bytree = 0.8
    ),
    data = dfull,
    nrounds = 80,
    verbose = 0
  )

  shap_long <- shap.prep(xgb_model = full_model, X_train = X_mat)
  shap_rank <- shap_long %>%
    group_by(variable) %>%
    summarise(Mean_Abs_SHAP = round(mean(abs(value)), 4), .groups = "drop") %>%
    arrange(desc(Mean_Abs_SHAP))

  cat("------------------------------------------------------------------------\n")
  cat("[3] Global SHAP Feature Attribution Ranking (Mean |SHAP|)\n")
  cat("------------------------------------------------------------------------\n")
  print(as.data.frame(shap_rank), row.names = FALSE)

  p4b_rev <- shap.plot.summary(shap_long) +
    ggtitle("SHAP Feature Attribution in XGBoost Model") +
    theme(plot.title = element_text(size = 12.5, face = "bold", hjust = 0.5))

  ggsave("Fig4B_SHAP_Revised.png", p4b_rev, width = 7.8, height = 5.8, dpi = 300)

  # Combine Fig 4A + Fig 4B
  fig4_rev <- plot_grid(
    ggdraw() + draw_image("Fig4A_ROC_Revised.png"),
    ggdraw() + draw_image("Fig4B_SHAP_Revised.png"),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 18,
    label_fontface = "bold",
    rel_widths = c(1, 1.15)
  )
  ggsave("Fig4_Combined_Revised.png", fig4_rev, width = 14.5, height = 5.8, dpi = 300, bg = "white")

  cat("\n========================================================================\n")
  cat("TESLA GROUP-CV COMPLETED. Saved to:", report_file, "and Fig4_Combined_Revised.png\n")
  cat("========================================================================\n")

}, finally = {
  while (sink.number() > 0) sink()
})
